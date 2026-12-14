"""Post hoc for T4 (docs/T4.md): why does the rebuilt l_X differ from the stored l_M in some J3 networks?

Not a rule. It rebuilds the same sample of 40000 networks and keeps, for the networks where T4-s1 fails, the stored and
the new steady state of the target, the condition number of S and the smallest eigenvalue of -J. It then gives the T4
statistics with and without these networks.
"""
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e35_j3_crn as e35  # noqa: E402
import e56_t4 as t4  # noqa: E402


def row(k):
    net = e35.draw(k)
    x = e35.steady(net)
    s, _, _ = e35.lna(net, x)
    m = t4.msd(s.B, s.D, s.S, s.agent)
    ev = np.linalg.eigvals(-e35.jac(net, x)[0])
    return dict(m, k=k, xT=float(x[-1]), condS=float(np.linalg.cond(s.S)), min_relax=float(np.min(ev.real)),
                max_relax=float(np.max(ev.real)))


def main():
    j3 = t4.load_j3()
    ids = np.array(sorted(j3))
    pick = np.random.default_rng(t4.SEED).choice(ids, size=t4.N_J3, replace=False)
    with ProcessPoolExecutor(3) as ex:
        new = list(ex.map(row, [int(k) for k in pick], chunksize=50))
    st, bad = [], []
    for n in new:
        r = j3[n["k"]]
        d = dict(n, U=r["U"], l1=r["l1"], l0=r["l0"], l_M=r["l_M"], q=r["q_X"], xT_stored=r["xT"])
        d["l_msd"] = 0.5 * d["K"] * (np.sqrt(1.0 + 4.0 * d["q"] / d["K"]) - 1.0)
        rel = abs(d["l"] - d["l_M"]) / max(abs(d["l_M"]), 1e-300)
        d["rel"] = rel
        (bad if abs(d["l"] - d["l_M"]) > 1e-6 * abs(d["l_M"]) + 1e-12 else st).append(d)
    cond_all = np.array([d["condS"] for d in st + bad])
    out = dict(n_bad=len(bad),
               bad=[{a: d[a] for a in ("k", "rel", "l", "l_M", "xT", "xT_stored", "condS", "min_relax", "max_relax",
                                       "U")} for d in bad],
               condS_all_quantiles=[float(np.quantile(cond_all, p)) for p in (0.5, 0.9, 0.99, 0.999)],
               J3_without_bad=t4.family_stats(st), J3_all=t4.family_stats(st + bad))
    json.dump(out, open(ROOT / "results" / "e56_t4_posthoc.json", "w"), indent=1, default=float)
    print(json.dumps({a: out[a] for a in ("n_bad", "bad", "condS_all_quantiles")}, indent=1, default=float))
    print(json.dumps({a: out["J3_without_bad"][a] for a in ("qX_over_lmsd", "U_over_lmsd", "gap_closed",
                                                             "verdict_T4_3")}, default=float))


if __name__ == "__main__":
    main()
