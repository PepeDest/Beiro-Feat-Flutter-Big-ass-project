"""E6b (docs/E6.md, part E6b): the exact information rate of the nonlinear receptor of E6 with path weight sampling
(PWS, Reinhardt et al. 2023). The output is y = (a0 - a(u)) + n, n the Ornstein-Uhlenbeck kinase noise of
MattinglyKaminoMachtaEmonet21. log P(y|s) is exact (n is known given s). log P(y) comes from a particle filter over the
hidden (v, u) with the prior dynamics (RR-PWS). The rate is the slope between T1 and T2.

    python experiments/e72_e6b_pws.py --smoke
    python experiments/e72_e6b_pws.py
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
A_V, LAM = 157.1, 0.862
G, TAU2, A0 = 1.73, 9.9, 1.0 / 3.0
NCL = G / (A0 * (1 - A0))
DN, TAUN = 7.2e-4, 11.75
DT = 0.01
T_BURN, T1, T2 = 100.0, 100.0, 500.0
G_GRID = [0.5, 1.0, 2.0, 4.0, 8.0]          # 1/mm
N_TRAJ, N_PART = 100, 2000
N_PART_CHECK, N_TRAJ_CHECK = 8000, 50
SEED = 20261214
WORKERS = 3


@njit(cache=True)
def resp(u, linear):
    if linear:
        return G * u
    return A0 - 1.0 / (1.0 + ((1.0 - A0) / A0) * np.exp(NCL * u))


@njit(cache=True)
def relax(u, linear):
    # the adaptation term (a0 - a(u)) / (G tau2), and its linear form u / tau2
    return resp(u, linear) / (G * TAU2)


@njit(cache=True)
def pws_one(seed, g_um, n_part, linear, t_burn, t1, t2):
    np.random.seed(seed)
    ev = np.exp(-LAM * DT); sv = np.sqrt(A_V * (1 - ev * ev))
    en = np.exp(-DT / TAUN); var_n = DN * TAUN; qn = var_n * (1 - en * en)
    nb = int(t_burn / DT); n1 = int(t1 / DT); n2 = int(t2 / DT)
    # the true system
    v = np.sqrt(A_V) * np.random.randn(); u = 0.0
    for k in range(nb):
        u += DT * (g_um * v - relax(u, linear)); v = v * ev + sv * np.random.randn()
    n = np.sqrt(var_n) * np.random.randn()
    y = np.empty(n2 + 1)
    lpys = np.zeros(n2 + 1)
    y[0] = resp(u, linear) + n
    lpys[0] = -0.5 * np.log(2 * np.pi * var_n) - 0.5 * n * n / var_n
    for k in range(n2):
        u += DT * (g_um * v - relax(u, linear)); v = v * ev + sv * np.random.randn()
        n_new = n * en + np.sqrt(qn) * np.random.randn()
        y[k + 1] = resp(u, linear) + n_new
        lpys[k + 1] = lpys[k] - 0.5 * np.log(2 * np.pi * qn) - 0.5 * (n_new - n * en) ** 2 / qn
        n = n_new
    # the particle filter for log P(y)
    pv = np.sqrt(A_V) * np.random.randn(n_part); pu = np.zeros(n_part)
    for k in range(nb):
        for i in range(n_part):
            pu[i] += DT * (g_um * pv[i] - relax(pu[i], linear)); pv[i] = pv[i] * ev + sv * np.random.randn()
    pn = np.empty(n_part); lw = np.empty(n_part)
    for i in range(n_part):
        pn[i] = y[0] - resp(pu[i], linear)
        lw[i] = -0.5 * np.log(2 * np.pi * var_n) - 0.5 * pn[i] ** 2 / var_n
    lpy = np.zeros(n2 + 1)
    m = lw.max(); W = np.exp(lw - m); s = W.sum()
    lpy[0] = m + np.log(s / n_part); W /= s
    nv = np.empty(n_part); nu = np.empty(n_part); nn = np.empty(n_part)
    for k in range(n2):
        for i in range(n_part):
            pu[i] += DT * (g_um * pv[i] - relax(pu[i], linear)); pv[i] = pv[i] * ev + sv * np.random.randn()
            nnew = y[k + 1] - resp(pu[i], linear)
            lw[i] = -0.5 * np.log(2 * np.pi * qn) - 0.5 * (nnew - pn[i] * en) ** 2 / qn
            pn[i] = nnew
        m = lw.max()
        inc = 0.0
        for i in range(n_part):
            inc += W[i] * np.exp(lw[i] - m)
        lpy[k + 1] = lpy[k] + m + np.log(inc)
        ess_den = 0.0
        for i in range(n_part):
            W[i] = W[i] * np.exp(lw[i] - m) / inc
            ess_den += W[i] * W[i]
        if 1.0 / ess_den < 0.5 * n_part:            # systematic resampling
            c = np.cumsum(W); u0 = np.random.random() / n_part; j = 0
            for i in range(n_part):
                t = u0 + i / n_part
                while j < n_part - 1 and c[j] < t:
                    j += 1
                nv[i] = pv[j]; nu[i] = pu[j]; nn[i] = pn[j]
            for i in range(n_part):
                pv[i] = nv[i]; pu[i] = nu[i]; pn[i] = nn[i]; W[i] = 1.0 / n_part
    d1 = lpys[n1] - lpy[n1]; d2 = lpys[n2] - lpy[n2]
    return (d2 - d1) / (t2 - t1) / np.log(2.0), d2 / t2 / np.log(2.0)


def lin_rate(g_mm):
    w = np.concatenate([[0.0], np.logspace(-6, 4, 200001)])
    Sv = 2 * A_V * LAM / (LAM ** 2 + w ** 2)
    K2 = G ** 2 / (1 / TAU2 ** 2 + w ** 2)
    N = 2 * DN / (1 / TAUN ** 2 + w ** 2)
    f = np.log1p((g_mm / 1000) ** 2 * Sv * K2 / N)
    return float(np.sum((f[1:] + f[:-1]) * np.diff(w)) / 2 / (2 * np.pi) / np.log(2))   # (1/4pi) int over all w


def task(job):
    tag, gi, linear, n_part, j = job
    seed = int(np.random.SeedSequence([SEED, gi, j]).generate_state(1)[0] % (2 ** 31))
    r, r0 = pws_one(seed, G_GRID[gi] / 1000.0, n_part, linear, T_BURN, T1, T2)
    return job, r, r0


def summary(x, rng):
    x = np.asarray(x)
    b = x[rng.integers(0, x.size, (2000, x.size))].mean(axis=1)
    return [float(x.mean())] + np.percentile(b, [2.5, 97.5]).tolist() + [float(x.std(ddof=1) / np.sqrt(x.size))]


def main():
    global T_BURN, T1, T2
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    n_traj, n_part, n_check, nt_check = N_TRAJ, N_PART, N_PART_CHECK, N_TRAJ_CHECK
    if a.smoke:
        n_traj, n_part, n_check, nt_check = 2, 50, 100, 2
    jobs = [("main", gi, False, n_part, j) for gi in range(len(G_GRID)) for j in range(n_traj)]
    jobs += [("linear", 3, True, n_part, j) for j in range(n_traj)]                   # g = 4, linear model
    jobs += [("check", len(G_GRID) - 1, False, n_check, j) for j in range(nt_check)]   # g = 8, more particles
    t0 = time.time()
    res = {}
    with Pool(WORKERS, initializer=_init, initargs=(T_BURN, T1, T2) if not a.smoke else (5.0, 5.0, 15.0)) as p:
        for k, (job, r, r0) in enumerate(p.imap_unordered(task, jobs, chunksize=1)):
            res[job] = r
            if k % 25 == 0:
                print(k, len(jobs), f"{time.time() - t0:.0f}s", flush=True)
    if a.smoke:
        print("smoke ok", time.time() - t0)
        return
    rng = np.random.default_rng(SEED)
    out = {"rates": {}}
    for gi, g in enumerate(G_GRID):
        x = [res[("main", gi, False, n_part, j)] for j in range(n_traj)]
        s = summary(x, rng)
        out["rates"][f"g{g}"] = dict(pws=s, linear_formula=lin_rate(g), ratio=s[0] / lin_rate(g))
    xs = out["rates"]["g0.5"]
    out["E6b_s"] = dict(ratio=xs["ratio"], verdict="pass" if 0.9 <= xs["ratio"] <= 1.1 else "fail")
    xl = summary([res[("linear", 3, True, n_part, j)] for j in range(n_traj)], rng)
    out["E6b_s2"] = dict(pws_linear_g4=xl, formula=lin_rate(4.0), ratio=xl[0] / lin_rate(4.0),
                         verdict="pass" if 0.9 <= xl[0] / lin_rate(4.0) <= 1.1 else "fail")
    xc = summary([res[("check", len(G_GRID) - 1, False, n_check, j)] for j in range(nt_check)], rng)
    xm = out["rates"][f"g{G_GRID[-1]}"]["pws"]
    same = [res[("main", len(G_GRID) - 1, False, n_part, j)] for j in range(nt_check)]
    diff = np.array([res[("check", len(G_GRID) - 1, False, n_check, j)] for j in range(nt_check)]) - np.array(same)
    dm, dse = float(diff.mean()), float(diff.std(ddof=1) / np.sqrt(diff.size))
    out["E6b_c"] = dict(more_particles=xc, paired_diff=[dm, dse], rel=dm / xm[0],
                        verdict="pass" if abs(dm) <= max(0.05 * xm[0], 2 * dse) else "fail")
    out["seconds"] = time.time() - t0
    (ROOT / "results" / "e72_e6b_pws.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def _init(tb, t1, t2):
    global T_BURN, T1, T2
    T_BURN, T1, T2 = tb, t1, t2


if __name__ == "__main__":
    main()
