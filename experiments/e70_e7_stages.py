"""E7 (docs/E7.md, phase 6, step 2): where the information is lost, stage by stage (kinase, CheY-P, motor), in the
linear model of MattinglyKaminoMachtaEmonet21 with two downstream stages. Shallow gradient, closed forms and
integrals, no simulation.

    python experiments/e70_e7_stages.py
"""
import json
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SEED = 20261214
N_MC = 10000
W = np.concatenate([[0.0], np.logspace(-5, 4, 20001)])       # rad/s
W_FINE = np.concatenate([[0.0], np.logspace(-5, 5, 400001)])


def trapz(y, x):
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2)


def stages(p, n_motors, w=None):
    """Return for each stage: the information rate per g^2 (bits/s/mm^-2), the correlation per g (per mm^-1), the
    efficiency rho / rho_max."""
    a_v, lam, G, tau2, tau1 = p["a_v"], p["lam"], p["G"], p["tau2"], p["tau1"]
    Dn, taun = p["Dn"], p["taun"]
    w = W if w is None else w
    Sv = 2 * a_v * lam / (lam ** 2 + w ** 2)
    K = (G / tau1) / ((1 / tau2 + 1j * w) * (1 / tau1 + 1 / tau2 + 1j * w))           # Eq. (97)
    Khat = (G / tau1) / ((1 / tau2 + lam) * (1 / tau1 + 1 / tau2 + lam))
    NK = 2 * Dn / (1 / taun ** 2 + w ** 2)                                               # Eq. (100)
    # CheY-P: a first-order lag and binomial noise of the phosphorylated fraction (in kinase-activity units)
    tY, a0 = p["tauY"], p["a0"]
    L = 1 / (1 + 1j * w * tY); Lhat = 1 / (1 + lam * tY)
    varY = a0 ** 2 * (1 - p["fY"]) / (p["fY"] * p["NY"])
    NY = 2 * varY * tY / (1 + (w * tY) ** 2)
    # motor: CW bias B = 1/(1 + (Kd/Y)^H), gain h = H B0 (1 - B0) per relative change of Y, a lag tau_sw and the
    # telegraph noise of n_motors independent motors
    h, tsw, B0 = p["H"] * p["B0"] * (1 - p["B0"]), p["tsw"], p["B0"]
    M = 1 / (1 + 1j * w * tsw); Mhat = 1 / (1 + lam * tsw)
    Nm = 2 * B0 * (1 - B0) * tsw / (1 + (w * tsw) ** 2) / n_motors
    chain = {"kinase": (K, Khat, NK),
             "CheY-P": (K * L, Khat * Lhat, np.abs(L) ** 2 * NK + NY),
             "motor": (K * L * M * h / a0, Khat * Lhat * Mhat * h / a0,
                       np.abs(M * h / a0) ** 2 * (np.abs(L) ** 2 * NK + NY) + Nm)}
    out = {}
    g = 1e-3                                                         # 1 mm^-1 in um^-1
    for name, (Kc, Kch, N) in chain.items():
        I_bits = trapz(g ** 2 * Sv * np.abs(Kc) ** 2 / N, w) / (2 * np.pi) / np.log(2)  # (1/4pi) int over all w
        var_noise = trapz(N, w) / np.pi                                                 # (1/2pi) int over all w
        rho = g * a_v * Kch / (np.sqrt(var_noise) * np.sqrt(a_v))
        rho_max = np.sqrt(2 * I_bits * np.log(2) / lam)              # causal rate distortion of an OU process
        out[name] = dict(I=I_bits, rho=float(rho), eff=float(rho / rho_max))
    return out


def draw(rng):
    return dict(a_v=rng.normal(157.1, 0.5), lam=rng.normal(0.862, 0.005), G=rng.normal(1.73, 0.03),
                tau2=rng.normal(9.9, 0.3), tau1=0.05, Dn=rng.normal(7.2e-4, 0.3e-4), taun=rng.normal(11.75, 0.04),
                a0=1 / 3, tauY=rng.uniform(0.05, 0.3), fY=rng.uniform(0.1, 0.3), NY=8200.0,
                H=rng.normal(10.3, 1.1), B0=rng.uniform(0.1, 0.3), tsw=rng.uniform(0.2, 0.5))


CENTRAL = dict(a_v=157.1, lam=0.862, G=1.73, tau2=9.9, tau1=0.05, Dn=7.2e-4, taun=11.75, a0=1 / 3, tauY=0.1,
               fY=0.2, NY=8200.0, H=10.3, B0=0.2, tsw=0.28)


def main():
    rng = np.random.default_rng(SEED)
    res = {}
    for nm in (1, 4):
        c = stages(CENTRAL, nm)
        mc = [stages(draw(rng), nm) for _ in range(N_MC)]
        row = {}
        for st in ("kinase", "CheY-P", "motor"):
            I = np.array([m[st]["I"] for m in mc]); e = np.array([m[st]["eff"] for m in mc])
            fr = np.array([m[st]["I"] / m["kinase"]["I"] for m in mc])
            rr = np.array([m[st]["rho"] / m["kinase"]["rho"] for m in mc])
            row[st] = dict(central=c[st], I_ci=np.percentile(I, [2.5, 97.5]).tolist(),
                           I_frac_of_kinase=[c[st]["I"] / c["kinase"]["I"]] + np.percentile(fr, [2.5, 97.5]).tolist(),
                           rho_frac_of_kinase=[c[st]["rho"] / c["kinase"]["rho"]] + np.percentile(rr, [2.5, 97.5]).tolist(),
                           eff=[c[st]["eff"]] + np.percentile(e, [2.5, 97.5]).tolist(),
                           V1_positive=bool(c[st]["rho"] > 0 and all(m[st]["rho"] > 0 for m in mc)))
        res[f"motors_{nm}"] = row
    fine = stages(CENTRAL, 1, W_FINE)
    coarse = stages(CENTRAL, 1)
    grid_dev = max(abs(coarse[st][q] / fine[st][q] - 1) for st in coarse for q in ("I", "rho"))
    k = res["motors_1"]["kinase"]
    out = dict(E7_s=dict(beta=k["central"]["I"], beta_ci=k["I_ci"],
                         verdict="agrees" if 0.19 <= k["central"]["I"] <= 0.25 else "disagrees"),
               E7_grid=dict(max_rel_dev=grid_dev, verdict="pass" if grid_dev < 1e-3 else "fail"), stages=res)
    (ROOT / "results" / "e70_e7_stages.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
