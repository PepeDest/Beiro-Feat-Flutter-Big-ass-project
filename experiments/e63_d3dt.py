"""D3 of the roadmap (docs/D3dt.md): the foraging agent of Sowinski23 at v = 30 with the time step 0.005 in place of
0.02. Does the time step cause the fall of the threshold with the speed (D1c)?

    python experiments/e63_d3dt.py --check     # the new batch at dt = 0.02 against forager_batch
    python experiments/e63_d3dt.py             # the run (resumable), then the verdict
    python experiments/e63_d3dt.py --analyze
"""
import argparse
import json
import pathlib
import sys
import time
from multiprocessing import Pool

import numpy as np
from numba import njit

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
from vlife.rochester import forager_run, forager_batch, forager_eta_grid, seeds_for  # noqa: E402

OUT = ROOT / "cluster_out_k" / "d3dt"
V, R, DT, N_RUNS, N_BOOT = 30.0, 4.0, 0.005, 2000, 1000
WORKERS = 2


@njit(cache=True)
def batch_dt(v, R, eta, seeds, dt):
    n = seeds.size
    T = np.empty(n); C = np.zeros(n, np.bool_)
    for i in range(n):
        T[i], C[i], _, _ = forager_run(v, R, eta, 0, seeds[i], 1.0e4, 1.0, 1.0, 1.0, 0.1, 0.1, 0.001, 100.0, dt)
    return T, C


def task(k):
    f = OUT / f"d3dt_e{k:03d}.json"
    if f.exists():
        return k, 0.0
    t0 = time.time()
    eta = float(forager_eta_grid()[k])
    T, C = batch_dt(V, R, eta, seeds_for((27, 4, k), N_RUNS), DT)
    rng = np.random.default_rng([27, 5, k])
    boot = np.array([T[rng.integers(0, T.size, T.size)].mean() for _ in range(N_BOOT)])
    f.write_text(json.dumps(dict(k=k, eta=eta, mean=float(T.mean()), se=float(T.std(ddof=1) / np.sqrt(T.size)),
                                 n=int(T.size), censored=int(C.sum()), boot=boot.tolist())))
    return k, time.time() - t0


def check():
    seeds = seeds_for((27, 9, 0), 30)
    a = forager_batch(20.0, 4.0, 0.05, 0, seeds)[0]
    b = batch_dt(20.0, 4.0, 0.05, seeds, 0.02)[0]
    return dict(equal=bool(np.array_equal(a, b)), n=len(a), verdict="pass" if np.array_equal(a, b) else "fail")


def analyze():
    import e27_d_rochester as e27
    rows = [json.loads(p.read_text()) for p in sorted(OUT.glob("d3dt_e*.json"))]
    rows.sort(key=lambda r: r["k"])
    eta = np.array([r["eta"] for r in rows])
    Vm = np.array([r["mean"] for r in rows])
    B = np.array([r["boot"] for r in rows])
    bc, _, _ = e27.two_segment(eta, Vm)
    bb = [e27.two_segment(eta, B[:, b], 300)[0] for b in range(B.shape[1])]
    ci = np.percentile(bb, [2.5, 97.5]).tolist()
    old = json.loads((ROOT / "results" / "e27_d_rochester.json").read_text())["d1"]
    o5, o1 = old["5"], old["1"]
    if ci[0] > o5["ci"][1]:
        verdict = "dt is a cause"
    elif ci[1] < o5["ci"][0]:
        verdict = "lower"
    else:
        verdict = "dt is not the cause"
    res = dict(D3dt_s=json.loads((OUT / "check.json").read_text())["verdict"],
               D3dt_1=dict(eta_c_hat=bc, ci=ci, n_eta=len(rows), runs=N_RUNS, V_eta0=float(Vm[0]),
                           censored=int(sum(r["censored"] for r in rows)),
                           old_dt002=dict(eta_c_hat=o5["eta_c_hat"], ci=o5["ci"], V_eta0=o5["V_actual"]),
                           v5_dt002=dict(eta_c_hat=o1["eta_c_hat"], ci=o1["ci"]),
                           eq4=float(np.arcsin(1 / R) / np.pi), contains_eq4=bool(ci[0] <= 0.0804 <= ci[1]),
                           verdict=verdict),
               curve=dict(eta=eta.tolist(), V=Vm.tolist()))
    if res["D3dt_s"] != "pass":
        res["note"] = "D3dt-s failed: D3dt-1 is invalid"
    (ROOT / "results" / "e63_d3dt.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != "curve"}, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--analyze", action="store_true")
    a = ap.parse_args()
    if a.analyze:
        return analyze()
    OUT.mkdir(parents=True, exist_ok=True)
    c = check()
    (OUT / "check.json").write_text(json.dumps(c))
    print("check", c, flush=True)
    if a.check:
        return
    ks = list(range(100))                                     # the 100 values of eta in [0, 0.15)
    ks.sort(key=lambda k: -1 if k < 67 else k)               # the slow ones first
    t0 = time.time()
    with Pool(WORKERS) as p:
        for k, sec in p.imap_unordered(task, ks):
            print(k, f"{sec:.0f}s", f"total {time.time() - t0:.0f}s", flush=True)
    analyze()


if __name__ == "__main__":
    main()
