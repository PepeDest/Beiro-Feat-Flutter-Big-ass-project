"""T4: a tighter price for U_C, the linear case of the Matsumoto-Sasa-Dechant bound (docs/T4.md).

l_MSD = (K/2)(sqrt(1 + 4 q_X / K) - 1), with K = tr(D_XX (S^-1)_XX). U_C <= l(1) - l(0) <= l_MSD < q_X.
Run from the repository root: .venv/Scripts/python.exe experiments/e56_t4.py
"""
import json
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e31_h_energy as e31  # noqa: E402
import e35_j3_crn as e35  # noqa: E402

SEED = 20261214
N_J3 = 40000
TINY = 1e-9


def msd(B, D, S, X):
    """Return l_X, sigma_X, q_X, K_X and l_MSD for the agent block X (block noise allowed)."""
    Sinv = np.linalg.inv(S)
    M = B - D @ Sinv
    ix = np.ix_(X, X)
    Dx = D[ix]
    l = float(np.trace(M[ix]))
    sig = float(np.trace(np.linalg.solve(Dx, (M @ S @ M.T)[ix])))
    K = float(np.trace(Dx @ Sinv[ix]))
    q = sig + l
    lm = 0.5 * K * (np.sqrt(1.0 + 4.0 * q / K) - 1.0)
    return dict(l=l, sigma=sig, q=q, K=K, l_msd=float(lm))


def j1_row(args):
    fam, i = args
    sy = e31.family_h()[i] if fam == "H" else e31.draw_r(i)
    return msd(sy["B"], sy["D"], sy["S"], sy["X"])


def j3_row(k):
    net = e35.draw(k)
    x = e35.steady(net)
    if x is None:
        return None
    s, _, _ = e35.lna(net, x)
    return msd(s.B, s.D, s.S, s.agent)


def load_j3():
    rows = {}
    for p in sorted((ROOT / "cluster_out_j" / "j3n_tolfix").glob("j3n_*.json")):
        for r in json.load(open(p))["result"]:
            if r.get("ok"):
                rows[r["k"]] = r
    return rows


def q(a):
    a = np.asarray(a, float)
    if a.size == 0:
        return None
    return [float(np.median(a)), float(np.quantile(a, 0.1)), float(np.quantile(a, 0.9))]


def family_stats(st):
    """st: list of dicts with U, l1, l0, q, l_msd (stored q_X used as q)."""
    q_ = np.array([r["q"] for r in st]); lm = np.array([r["l_msd"] for r in st])
    U = np.array([r["U"] for r in st]); l1 = np.array([r["l1"] for r in st]); l0 = np.array([r["l0"] for r in st])
    pos = U > TINY
    gap = (q_ - lm) / (q_ - l1 + l0)
    ratio = q_ / lm
    med = float(np.median(ratio))
    verdict = "large gain" if med >= 10 else ("useful gain" if med >= 2 else "small gain")
    return dict(n=len(st), n_pos=int(pos.sum()), lmsd_over_qX=q(lm / q_), qX_over_lmsd=q(ratio),
                U_over_qX=q(U[pos] / q_[pos]), U_over_lmsd=q(U[pos] / lm[pos]), gap_closed=q(gap[pos]),
                K=q([r["K"] for r in st]), verdict_T4_3=verdict)


def checks(st, tag):
    bad1 = [r for r in st if abs(r["l"] - r["l_M"]) > 1e-6 * abs(r["l_M"]) + 1e-12]
    bad2 = [r for r in st if r["sigma"] < r["l"] ** 2 / r["K"] - TINY * (1 + abs(r["sigma"]))
            or r["l_msd"] < r["l1"] - TINY * (1 + abs(r["l1"]))]
    return dict(tag=tag, n=len(st), s1_fail=len(bad1), s2_fail=len(bad2),
                s1_max_rel=max(abs(r["l"] - r["l_M"]) / max(abs(r["l_M"]), 1e-300) for r in st))


def main():
    t0 = time.time()
    j1 = json.load(open(ROOT / "results" / "e33_j1_used_flow_tolfix.json"))["rows"]
    with ProcessPoolExecutor(3) as ex:
        new = list(ex.map(j1_row, [(r["fam"], r["i"]) for r in j1], chunksize=20))
    fam = {"J1-H": [], "J1-R": []}
    for r, n in zip(j1, new):
        d = dict(n, U=r["U_C"], l1=r["l1"], l0=r["l0"], l_M=r["l_M"], q_stored=r["q_X"])
        fam["J1-" + r["fam"]].append(d)
    print("J1 done", time.time() - t0, flush=True)

    j3 = load_j3()
    ids = np.array(sorted(j3))
    pick = np.random.default_rng(SEED).choice(ids, size=N_J3, replace=False)
    print("J3 rows", len(ids), time.time() - t0, flush=True)
    with ProcessPoolExecutor(3) as ex:
        new = list(ex.map(j3_row, [int(k) for k in pick], chunksize=50))
    fam["J3"] = []
    n_none = 0
    for k, n in zip(pick, new):
        if n is None:
            n_none += 1
            continue
        r = j3[int(k)]
        fam["J3"].append(dict(n, U=r["U"], l1=r["l1"], l0=r["l0"], l_M=r["l_M"], q_stored=r["q_X"], k=int(k)))
    print("J3 done", time.time() - t0, flush=True)

    res = dict(seed=SEED, n_j3_ok=len(ids), n_j3_sample=N_J3, n_j3_steady_none=n_none)
    ck = [checks(fam[f], f) for f in fam]
    res["checks"] = ck
    res["T4_s1"] = "pass" if all(c["s1_fail"] == 0 for c in ck) and n_none == 0 else "fail"
    res["T4_s2"] = "pass" if all(c["s2_fail"] == 0 for c in ck) else "fail"
    # the stored q_X is the price of docs/J.md; the rules use it for q_X
    for f in fam:
        for r in fam[f]:
            r["q_new"] = r["q"]
            r["q"] = r["q_stored"]
            r["l_msd"] = 0.5 * r["K"] * (np.sqrt(1.0 + 4.0 * r["q"] / r["K"]) - 1.0)
        res["q_rel_dev_max_" + f] = float(max(abs(r["q_new"] - r["q"]) / abs(r["q"]) for r in fam[f]))
        res[f] = family_stats(fam[f])
    valid = res["T4_s1"] == "pass" and res["T4_s2"] == "pass"
    res["T4"] = ("tighter price" if res["J3"]["verdict_T4_3"] in ("large gain", "useful gain") else "no useful gain") \
        if valid else "invalid"
    res["seconds"] = time.time() - t0
    out = ROOT / "results" / "e56_t4.json"
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items()}, indent=1))


if __name__ == "__main__":
    main()
