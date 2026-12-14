"""D8, part 2 (docs/D8.md): the zero-information control in the replicator model of Pinero et al. 2026
(arXiv:2501.00396 v3). Closed forms of the paper, no simulation.

The cross-entropy cost of a strategy q (Eq. 27) is C = -sum pi_{r,y} ln q_{r|y}. The productivity is
<P> = <P*> - gamma - Omega C (Eq. 23). Three strategies:
  uniform   q = 1/2 for each replicator, whatever y        C = ln 2
  blind     the best q that does not use y: q_r = pi_r      C = H_pi(R)                (Eq. 34, the bound P_0)
  informed  the best q that uses y: q_{r|y} = pi_{r|y}      C = H_pi(R) - I_pi(R;Y)    (Eq. 32)
F_free = (P_blind - P_uniform) / (P_informed - P_uniform) = (ln 2 - H) / (ln 2 - H + I). Omega, <P*> and gamma cancel.

    python experiments/e67_d8_pinero.py
"""
import json
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
P_W = 0.65
C_VALUES = {"correlated": 0.175, "uncorrelated": 0.0, "anticorrelated": -0.1225}
ETA_6W, ETA_3S = 2.88, 11.2            # Table 2: the growth rate of the winner in each light (w: 1_6, s: 1_3)
PHI, MU = 5.0, 2.0                      # Fig. 3


def pi_joint(c):
    """pi_{r, e-} of Eq. (43), r in (6, 3) (the winner of the present light), e- in (w, s) (the previous light)."""
    p_s = 1 - P_W
    p = {("w", "w"): P_W * P_W + c, ("w", "s"): P_W * p_s - c, ("s", "w"): P_W * p_s - c, ("s", "s"): p_s * p_s + c}
    m = np.array([[p[("w", "w")] / ETA_6W, p[("w", "s")] / ETA_6W],      # r = 6 wins in w
                  [p[("s", "w")] / ETA_3S, p[("s", "s")] / ETA_3S]])     # r = 3 wins in s
    m = np.where(np.abs(m) < 1e-15, 0.0, m)            # p_ss = 0 at c = -0.1225 (rounding gives -1e-17)
    return m / m.sum(), p


def quantities(c):
    pi, p = pi_joint(c)
    pr = pi.sum(axis=1)                                 # pi_r
    py = pi.sum(axis=0)                                 # pi_y
    H = float(-(pr * np.log(pr)).sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        I = float(np.where(pi > 0, pi * np.log(pi / (pr[:, None] * py[None, :])), 0.0).sum())   # 0 ln 0 = 0
    pi_r_given_y = pi / py[None, :]
    F = (np.log(2) - H) / (np.log(2) - H + I)
    theta = PHI / (MU * ETA_3S)
    p6s, p3w = pi_r_given_y[0, 1], pi_r_given_y[1, 0]
    b_hat = (p6s - theta * (1 - p3w)) / (p6s + p3w - theta)          # Eq. (45), the optimal b at large lambda
    return dict(c=c, joint_env={f"{a}{b}": v for (a, b), v in p.items()}, pi=pi.tolist(), pi_6=float(pr[0]),
                H_nats=H, I_nats=I, ln2_minus_H=float(np.log(2) - H), F_free=float(F),
                info_share_of_gain=float(I / (np.log(2) - H + I)), b_hat_eq45=float(b_hat), theta=theta)


def main():
    res = {k: quantities(c) for k, c in C_VALUES.items()}
    checks = dict(b_blind_paper=0.88, b_blind_ours=res["uncorrelated"]["pi_6"],
                  b_opt_paper_correlated=0.92, b_opt_ours_correlated=res["correlated"]["b_hat_eq45"])
    ok = abs(checks["b_blind_ours"] - 0.88) <= 0.005 and abs(checks["b_opt_ours_correlated"] - 0.92) <= 0.005
    out = dict(D8_2s=dict(checks, verdict="agrees" if ok else "disagrees"), sets=res)
    (ROOT / "results" / "e67_d8_pinero.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
