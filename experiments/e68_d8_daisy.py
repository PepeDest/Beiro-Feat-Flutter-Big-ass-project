"""D8, part 4 (docs/D8.md): a rebuild of Exo-Daisy World (Sowinski et al. 2025, PSJ 6, 176, Eqs. 1-9, Table 1) in
dimensionless units, and two blind controls.

Units: time 1/gamma_G, temperature T_opt, luminosity L_opt (the luminosity that gives T_opt for albedo A_G).
  full    the model of the paper: the daisy cover sets the albedo A (Eq. 2)
  frozen  A is fixed at the time and instance mean of A in the full run of the same cell: the right mean, but no
          response to the luminosity noise
  bare    A = A_G: the daisies do not change the climate (no knowledge of the luminosity at all)
V = the mean of (f_B + f_W)/f over the second half of the run and over the instances (Eq. 9).

    python experiments/e68_d8_daisy.py
"""
import json
import pathlib
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
F, A_G, A_B, A_W, Q = 0.88, 0.3, 0.1, 0.6, 0.1
G_D, TAU_E, TAU_S, DELTA = 0.2, 5.0, 3.0, 0.05
DT, N_STEPS, N_INST = 0.1, 2000, 500
LAMBDAS = np.linspace(-0.7, 1.4, 43)
WIDTHS = np.array([0.02, 0.0833, 0.1667, 0.267])
SEED = 20261214
F0 = 0.01


def beta(theta, w):
    return np.exp(-8.0 * ((theta - 1.0) / w) ** 4)


def run(lmb, w, mode, a_fix=None, seed=0):
    """lmb, w: arrays of the same shape (the cells). Returns V, the mean A, the mean |theta - 1| (second half)."""
    rng = np.random.default_rng(seed)
    shape = (N_INST,) + lmb.shape
    lm = np.broadcast_to(1.0 + lmb, shape)
    ell = lm.copy()
    theta = ell ** 0.25
    fb = np.full(shape, F0); fw = np.full(shape, F0)
    acc_v = np.zeros(lmb.shape); acc_a = np.zeros(lmb.shape); acc_t = np.zeros(lmb.shape); n = 0
    for k in range(N_STEPS):
        if mode == "full":
            A = A_G + (A_B - A_G) * fb + (A_W - A_G) * fw
        elif mode == "frozen":
            A = np.broadcast_to(a_fix, shape)
        else:
            A = np.full(shape, A_G)
        t4 = theta ** 4
        tb = np.maximum(t4 + Q * (A - A_B), 0.0) ** 0.25
        tw = np.maximum(t4 + Q * (A - A_W), 0.0) ** 0.25
        free = F - fb - fw
        dfb = beta(tb, w) * free * fb - G_D * fb
        dfw = beta(tw, w) * free * fw - G_D * fw
        dth = ((1.0 - A) / (1.0 - A_G) * ell - t4) / TAU_E
        dW = rng.standard_normal(shape) * np.sqrt(DT)
        ell = ell + (lm - ell) / TAU_S * DT + np.sqrt(2.0 / TAU_S) * DELTA * lm * dW
        ell = np.maximum(ell, 0.0)
        fb = np.clip(fb + dfb * DT, 0.0, F); fw = np.clip(fw + dfw * DT, 0.0, F)
        theta = np.maximum(theta + dth * DT, 0.0)
        if k >= N_STEPS // 2:
            acc_v += ((fb + fw) / F).mean(axis=0)
            Af = A_G + (A_B - A_G) * fb + (A_W - A_G) * fw if mode == "full" else A
            acc_a += np.asarray(Af).mean(axis=0)
            acc_t += np.abs(theta - 1.0).mean(axis=0)
            n += 1
    return acc_v / n, acc_a / n, acc_t / n


def width_of(lmb, v, thr):
    ok = v >= thr
    return float(ok.sum() * (lmb[1] - lmb[0])) if ok.any() else 0.0


def main():
    t0 = time.time()
    L, W = np.meshgrid(LAMBDAS, WIDTHS, indexing="ij")
    Vf, Af, Tf = run(L, W, "full", seed=SEED)
    Vz, _, Tz = run(L, W, "frozen", a_fix=Af, seed=SEED)          # the same noise as the full run
    Vb, _, Tb = run(L, W, "bare", seed=SEED)
    # D8-4s: the cell of Fig. 2 (left): <L> = 1.1895 L_opt, width 0.0833
    Vs, _, Ts = run(np.array([0.1895]), np.array([0.0833]), "full", seed=SEED + 1)
    s_ok = bool(Ts[0] < 0.05 and Vs[0] > 0.3)
    mask = Vf >= 0.1
    ffz = Vz[mask] / Vf[mask]; ffb = Vb[mask] / Vf[mask]
    per_w = {}
    for j, w in enumerate(WIDTHS):
        vmax = Vf[:, j].max()
        per_w[f"{w:.4f}"] = dict(V_full_max=float(vmax),
                                 width_lambda_full=width_of(LAMBDAS, Vf[:, j], 0.5 * vmax),
                                 width_lambda_frozen=width_of(LAMBDAS, Vz[:, j], 0.5 * vmax),
                                 width_lambda_bare=width_of(LAMBDAS, Vb[:, j], 0.5 * vmax),
                                 F_free_frozen_median=float(np.median(Vz[:, j][Vf[:, j] >= 0.1] / Vf[:, j][Vf[:, j] >= 0.1]))
                                 if (Vf[:, j] >= 0.1).any() else None,
                                 F_free_bare_median=float(np.median(Vb[:, j][Vf[:, j] >= 0.1] / Vf[:, j][Vf[:, j] >= 0.1]))
                                 if (Vf[:, j] >= 0.1).any() else None)
    out = dict(D8_4s=dict(V=float(Vs[0]), mean_abs_theta_minus_1=float(Ts[0]), verdict="agrees" if s_ok else "disagrees"),
               D8_4=dict(n_cells=int(mask.sum()),
                         F_free_frozen=dict(median=float(np.median(ffz)), q10=float(np.quantile(ffz, 0.1)), q90=float(np.quantile(ffz, 0.9))),
                         F_free_bare=dict(median=float(np.median(ffb)), q10=float(np.quantile(ffb, 0.1)), q90=float(np.quantile(ffb, 0.9))),
                         per_width=per_w),
               grid=dict(lambdas=LAMBDAS.tolist(), widths=WIDTHS.tolist(), V_full=Vf.tolist(), V_frozen=Vz.tolist(),
                         V_bare=Vb.tolist(), A_full=Af.tolist(), dev_full=Tf.tolist(), dev_frozen=Tz.tolist(), dev_bare=Tb.tolist()),
               seconds=time.time() - t0)
    (ROOT / "results" / "e68_d8_daisy.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("D8_4s", "D8_4", "seconds")}, indent=1))


if __name__ == "__main__":
    main()
