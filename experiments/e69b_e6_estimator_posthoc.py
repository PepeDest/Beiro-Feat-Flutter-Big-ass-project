"""POST HOC check of E6 (docs/E6.md): the run again with two estimators of the covariance. Copy of, phase 6, step 1): every bit counts beyond the linear case. A nonlinear MWC receptor with
methylation adaptation, driven by the signal s = g v of MattinglyKaminoMachtaEmonet21, and garblings of the signal.

    python experiments/e69_e6_nonlinear.py --smoke   # code only
    python experiments/e69_e6_nonlinear.py
"""
import argparse
import json
import os
import pathlib
import time

os.environ.setdefault("NUMBA_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
from numba import njit

ROOT = pathlib.Path(__file__).resolve().parents[1]
A_V, LAM = 157.1, 0.862                  # um^2/s^2, 1/s (Table S1)
G, TAU2, A0 = 1.73, 9.9, 1.0 / 3.0
NCL = G / (A0 * (1 - A0))                # the MWC cluster size that gives the gain G at a0
LAM2, MU2 = 0.05, 0.2                    # the slow part of the two-rate signal (E6-2)
G_GRID = [0.1, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]     # 1/mm
DT, T_BURN, T_RUN, N_INST = 0.01, 100.0, 2000.0, 400
WORKERS = 3
SEED = 20261214
# garblings: (name, kind, p1, p2). kind 0: none, 1: mixing c, 2: first-order all-pass tau, 3: second-order all-pass
GARB = [("H1", 0, 0.0, 0.0), ("mix0.9", 1, 0.9, 0.0), ("ap1_0.5", 2, 0.5, 0.0), ("ap1_2", 2, 2.0, 0.0),
        ("ap2_0.5", 3, 0.5, 0.5), ("ap2_2", 3, 0.5, 2.0)]


def h_hat(kind, p1, p2, lam):
    """The Laplace transform of the garbling at the real rate lam."""
    if kind == 0:
        return 1.0
    if kind == 1:
        return p1
    if kind == 2:
        return (1 - lam * p1) / (1 + lam * p1)
    eps, t0 = p1, p2
    return (lam ** 2 - eps * lam + t0 ** 2) / (lam ** 2 + eps * lam + t0 ** 2)


@njit(cache=True)
def a_of(u):
    return 1.0 / (1.0 + ((1.0 - A0) / A0) * np.exp(NCL * u))


@njit(cache=True)
def simulate(seed, g_um, two_rate, kind, p1, p2, n_inst, t_burn, t_run, DT):
    """Returns for each instance: mean(Y v), mean(Y), mean(v), mean(Y v1), mean(Y v2), mean(Y_lin v), mean(Y^2)."""
    np.random.seed(seed)
    n_burn = int(t_burn / DT); n_run = int(t_run / DT)
    out = np.zeros((n_inst, 7))
    l1, l2 = LAM, LAM2
    m1 = A_V * (1.0 - MU2) if two_rate else A_V
    m2 = A_V * MU2 if two_rate else 0.0
    e1, e2 = np.exp(-l1 * DT), np.exp(-l2 * DT)
    s1, s2 = np.sqrt(m1 * (1 - e1 * e1)), np.sqrt(m2 * (1 - e2 * e2))
    for i in range(n_inst):
        v1 = np.sqrt(m1) * np.random.randn(); v2 = np.sqrt(m2) * np.random.randn()
        w1 = np.sqrt(m1) * np.random.randn(); w2 = np.sqrt(m2) * np.random.randn()
        z = 0.0; x1 = 0.0; x2 = 0.0
        u = 0.0; ul = 0.0
        acc = np.zeros(7)
        for k in range(n_burn + n_run):
            v = v1 + v2
            w = w1 + w2
            if kind == 0:
                vh = v
            elif kind == 1:
                vh = p1 * v + np.sqrt(1 - p1 * p1) * w
            elif kind == 2:
                vh = -v + 2.0 * z
            else:
                vh = v - 2.0 * p1 * x2
            if k >= n_burn:
                y = A0 - a_of(u)
                yl = G * ul
                acc[0] += y * v; acc[1] += y; acc[2] += v
                acc[3] += y * v1; acc[4] += y * v2; acc[5] += yl * v; acc[6] += y * y
            # receptor (nonlinear) and its linearization, both driven by the garbled signal
            u += DT * (g_um * vh - (A0 - a_of(u)) / (G * TAU2))
            ul += DT * (g_um * vh - ul / TAU2)
            # garbling states
            if kind == 2:
                ez = np.exp(-DT / p1)
                z = z * ez + (1 - ez) * v
            elif kind == 3:
                x2 += DT * (-p2 * p2 * x1 - p1 * x2 + v)
                x1 += DT * x2
            # signals
            v1 = v1 * e1 + s1 * np.random.randn(); w1 = w1 * e1 + s1 * np.random.randn()
            if two_rate:
                v2 = v2 * e2 + s2 * np.random.randn(); w2 = w2 * e2 + s2 * np.random.randn()
        out[i] = acc / n_run
    return out



def one(args):
    gi, two, gname = args
    _, kind, p1, p2 = [x for x in GARB if x[0] == gname][0]
    seed = int(np.random.SeedSequence([SEED, gi, two]).generate_state(1)[0] % (2 ** 31))   # the seeds of the run
    r = simulate(seed, G_GRID[gi] / 1000.0, two, kind, p1, p2, 400, 100.0, 2000.0, 0.01)
    return args, r


if __name__ == "__main__":
    # POST HOC: the run of E6 again (same seeds, same dt), with two estimators of Cov(Y, v):
    #   "centred": mean(Y v) - mean(Y) mean(v) in each instance (the estimator of the pre-registered analysis)
    #   "raw": mean(Y v), unbiased because E v = 0
    rng = np.random.default_rng(SEED)
    jobs = [(gi, two, gn[0]) for two in (0, 1) for gi in range(len(G_GRID)) for gn in GARB]
    res = {}
    with Pool(3) as p:
        for a, r in p.imap_unordered(one, jobs):
            res[a] = r
    out = {}
    worst = {"centred": 0.0, "raw": 0.0}
    for two in (0, 1):
        for gi, g in enumerate(G_GRID):
            r1 = res[(gi, two, "H1")]
            k = np.array([r1[:, 3].mean(), r1[:, 4].mean()])
            for gn, kind, p1, p2 in GARB[1:]:
                rh = res[(gi, two, gn)]
                pred = (k[0] * h_hat(kind, p1, p2, LAM) + k[1] * h_hat(kind, p1, p2, LAM2)) / k.sum() if two else h_hat(kind, p1, p2, LAM)
                row = {"pred": pred}
                for est, f in (("centred", lambda r: r[:, 0] - r[:, 1] * r[:, 2]), ("raw", lambda r: r[:, 0])):
                    a, b = f(rh), f(r1)
                    idx = rng.integers(0, a.size, (2000, a.size))
                    q = a[idx].mean(1) / b[idx].mean(1)
                    se = q.std()
                    obs = a.mean() / b.mean()
                    row[est] = dict(obs=float(obs), se=float(se), z=float((obs - pred) / se),
                                    ok=bool(abs(obs - pred) <= max(3 * se, 0.01)))
                    worst[est] = max(worst[est], abs(obs - pred) / max(3 * se, 0.01))
                out[f"{'two' if two else 'one'}_g{g}_{gn}"] = row
                print(f"{'two' if two else 'one'} g {g} {gn}: pred {pred:.3f} centred {row['centred']['obs']:.3f} "
                      f"raw {row['raw']['obs']:.3f} (se {row['raw']['se']:.3f}) ok {row['raw']['ok']}", flush=True)
    out["n_fail"] = {e: int(sum(not v[e]["ok"] for k, v in out.items() if isinstance(v, dict) and e in v)) for e in ("centred", "raw")}
    out["worst_ratio_to_tolerance"] = worst
    print(out["n_fail"], worst)
    (ROOT / "results" / "e69b_e6_estimator_posthoc.json").write_text(json.dumps(out, indent=1))
