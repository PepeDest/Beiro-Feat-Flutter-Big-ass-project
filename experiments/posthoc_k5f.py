"""Post-hoc look at the K5f failures (docs/K.md). NOT a pre-registered rule.

K5f failed: 104 J3 networks have label (a) of Theorem 4, but the j3n optimum of semcontrols.used_flow is not H = 1.
For each of these networks, this script takes the (p, theta) of the j3n optimum and computes the change of Var(target)
in three ways: (1) the exact residue formula of Corollary 4.3, (2) the frequency grid of used_flow (28 000 points over
[1e-6, 1e9]), (3) a grid 10 times finer (280 000 points over [1e-8, 1e10]). If (1) and (3) say that Var(target) goes
up, the filter is not feasible, and the grid of used_flow made the j3n optimum.

    python experiments/posthoc_k5f.py --out cluster_out_k --j3n cluster_out_j/j3n
"""
import argparse, glob, json, os, pathlib, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
for p in (HERE, ROOT / "src", ROOT / "semcontrols" / "src"):
    sys.path.insert(0, str(p))
import e41_k5_criterion as e41

FINE = dict(n=280_000, lo=1e-8, hi=1e10)


def look(k, p, th):
    import e35_j3_crn as e35
    from semcontrols.usedflow import _Spec, GRID
    net = e35.draw(k)
    x = e35.steady(net)
    s_, _, _ = e35.lna(net, x)
    X, h, T = list(s_.agent), s_.env[0], s_.target[0]
    B, D, S = (np.asarray(a, float) for a in (s_.B, s_.D, s_.S))
    chan = np.array([a not in s_.target for a in X])
    s, r, deg = e41.residues(B, D, X, h, T, chan)
    lab, fmin, tmin, psi = e41.label(s, r)
    H = e41.H_first(p, th)
    vt1 = float(S[T, T])
    out = dict(k=k, p=p, theta=th, label=lab, phi_min_rel=fmin / float(np.sum(np.abs(r))), vt1=vt1,
               dVar_exact=-e41.dV_res(s, r, H))
    for name, grid in (("grid", GRID), ("fine", FINE)):
        sp = _Spec(B, D, S, X, h, T, chan, grid)
        z = 1j * sp.w
        out[f"dVar_{name}"] = float(sp.var_T(sp.functionals(H(z) - 1.0)[0])) - vt1
        # the grid error of the H = 0 point, as a scale of the grid error
        out[f"err0_{name}"] = float(sp.var_T(sp.functionals(-np.ones_like(sp.w))[0]) - vt1
                                     - (-e41.dV_res(s, r, lambda zz: 0.0 * zz)))
    out["tol_used_flow"] = 1e-12 * (1 + abs(vt1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="cluster_out_k")
    ap.add_argument("--j3n", default="cluster_out_j/j3n")
    a = ap.parse_args()
    net = {}
    for f in glob.glob(str(pathlib.Path(a.j3n) / "*.json")):
        for r in json.load(open(f))["result"]:
            net[r["k"]] = r
    k3 = [r for f in sorted((pathlib.Path(a.out) / "k5j3").glob("*.json")) for r in json.loads(f.read_text())["result"]]
    use = [r for r in k3 if r.get("ok") and not r.get("zero_channel") and net.get(r["k"], {}).get("helpful")]
    bad = [r["k"] for r in use if r["label"] == "a" and not (net[r["k"]]["p"] is not None and net[r["k"]]["p"] >= 1 - 1e-9
                                                            and net[r["k"]]["theta"] <= 1e-9)]
    rows = []
    for i, k in enumerate(bad):
        n = net[k]
        row = look(k, n["p"], n["theta"])
        row["gain"] = (n["l1"] - n["U"] - n["l0"]) / n["l1"]
        rows.append(row)
        print(i + 1, len(bad), {q: (f"{v:.3g}" if isinstance(v, float) else v) for q, v in row.items()}, flush=True)
    up_exact = sum(r["dVar_exact"] > 0 for r in rows)
    up_fine = sum(r["dVar_fine"] > 0 for r in rows)
    feas_grid = sum(r["dVar_grid"] <= r["tol_used_flow"] for r in rows)
    summ = dict(n=len(rows), feasible_on_grid=feas_grid, var_up_exact=up_exact, var_up_fine=up_fine,
                label_changed=[r["k"] for r in rows if r["label"] != "a"],
                not_explained=[r["k"] for r in rows if not r["dVar_exact"] > 0])
    res = dict(summary=summ, rows=rows)
    (ROOT / "results" / "e41_k5f_posthoc.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
