"""E6 (docs/E6.md, phase 6, step 1): every bit counts beyond the linear case. A nonlinear MWC receptor with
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
def simulate(seed, g_um, two_rate, kind, p1, p2, n_inst, t_burn, t_run):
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


def task(job):
    gi, two, gname, n_inst = job
    _, kind, p1, p2 = [x for x in GARB if x[0] == gname][0]
    g_um = G_GRID[gi] / 1000.0
    seed = int(np.random.SeedSequence([SEED, gi, two]).generate_state(1)[0] % (2 ** 31))   # the same seed for all H
    r = simulate(seed, g_um, two, kind, p1, p2, n_inst, T_BURN, T_RUN)
    return job[:3], r


def cov(r, col):
    return r[:, col] - r[:, 1] * r[:, 2]


def boot_ratio(a, b, rng, n=2000):
    idx = rng.integers(0, a.size, (n, a.size))
    q = a[idx].mean(axis=1) / b[idx].mean(axis=1)
    return [float(a.mean() / b.mean())] + np.percentile(q, [2.5, 97.5]).tolist()


def analyze(res):
    rng = np.random.default_rng(SEED)
    out = {"E6_s": {}, "E6_1": {}, "E6_2": {}}
    s_ok = True
    for two in (0, 1):
        for gi, g in enumerate(G_GRID):
            r1 = res[(gi, two, "H1")]
            V1 = cov(r1, 0)
            vlin_theory = (g / 1000.0) * G * (A_V * (1 - MU2 * two) / (LAM + 1 / TAU2) + A_V * MU2 * two / (LAM2 + 1 / TAU2))
            row = {"V1": float(V1.mean()), "V1_over_Vlin": boot_ratio(V1, cov(r1, 5), rng),
                   "Vlin_sim_over_theory": float(cov(r1, 5).mean() / vlin_theory),
                   "sd_Y": float(np.sqrt(r1[:, 6].mean() - r1[:, 1].mean() ** 2))}
            if two:
                k1 = r1[:, 3] - r1[:, 1] * 0.0          # the means of v1, v2 are 0 in law
                k2 = r1[:, 4]
                row.update(k1=float(k1.mean()), k2=float(k2.mean()),
                           k1_ci=np.percentile([k1[i].mean() for i in rng.integers(0, k1.size, (2000, k1.size))], [2.5, 97.5]).tolist(),
                           k2_ci=np.percentile([k2[i].mean() for i in rng.integers(0, k2.size, (2000, k2.size))], [2.5, 97.5]).tolist())
                lo1, lo2 = row["k1_ci"][0], row["k2_ci"][0]
                row["verdict"] = "every bit counts" if (lo1 > 0 and lo2 > 0) else (
                    "wasted bits" if (row["k1_ci"][1] < 0 or row["k2_ci"][1] < 0) else "not decided")
            checks = {}
            for gname, kind, p1, p2 in GARB[1:]:
                rh = res[(gi, two, gname)]
                VH = cov(rh, 0)
                if two:
                    pred_ratio = (row["k1"] * h_hat(kind, p1, p2, LAM) + row["k2"] * h_hat(kind, p1, p2, LAM2)) / (row["k1"] + row["k2"])
                else:
                    pred_ratio = h_hat(kind, p1, p2, LAM)
                obs = boot_ratio(VH, V1, rng)
                ok = abs(obs[0] - pred_ratio) <= max(3 * (obs[2] - obs[1]) / 3.92, 0.01)
                s_ok &= ok
                checks[gname] = dict(pred=float(pred_ratio), obs=obs, ok=bool(ok))
            row["garblings"] = checks
            (out["E6_2"] if two else out["E6_1"])[f"g{g}"] = row
    out["E6_s"] = dict(verdict="pass" if s_ok else "fail")
    out["E6_1"]["verdict"] = ("every bit counts (Proposition 5, V(1) > 0 in all cells)"
                              if all(out["E6_1"][f"g{g}"]["V1"] > 0 for g in G_GRID) else "V(1) <= 0 in a cell")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    global T_RUN, T_BURN
    n_inst = N_INST
    if a.smoke:
        T_RUN, T_BURN, n_inst = 20.0, 5.0, 4
    jobs = [(gi, two, gn[0], n_inst) for two in (0, 1) for gi in range(len(G_GRID)) for gn in GARB]
    t0 = time.time()
    res = {}
    with Pool(WORKERS, initializer=_init, initargs=(T_RUN, T_BURN)) as p:
        for key, r in p.imap_unordered(task, jobs):
            res[key] = r
            print(key, f"{time.time() - t0:.0f}s", flush=True)
    out = analyze(res)
    out["seconds"] = time.time() - t0
    if a.smoke:
        print("smoke ok", out["seconds"])
        return
    (ROOT / "results" / "e69_e6_nonlinear.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def _init(t_run, t_burn):
    global T_RUN, T_BURN
    T_RUN, T_BURN = t_run, t_burn


if __name__ == "__main__":
    main()
