"""Step T2 of docs/ROADMAP_NEXT.md, a check after the data (NOT a pre-registered rule): the labels of Theorem 4 without
the t-grid.

Phi(t) = Re sum_j r_j s_j / (s_j^2 + u), u = t^2, is A(u) / Q(u) with Q(u) = prod_j (s_j^2 + u) > 0 for u >= 0 (the set
is closed under conjugation). So the sign of Phi on [0, inf) is the sign of the polynomial A(u) on [0, inf). This
script finds the roots of A with 60 digits (mpmath) and labels each system:
  a   A > 0 on [0, inf)
  a'  A >= 0 with a real root of even order in [0, inf) (Theorem 4 (a') of docs/proofs_k/PROOFS.md: every bit counts)
  b   A < 0 somewhere on [0, inf)
  zero  all r_j are below 1e-12 of the scale (Phi = 0 up to rounding: case (c))
A zero of Phi at t = inf (Psi = 0) shows as a leading coefficient of A at the rounding level. It keeps the label a.
The input (s_j, r_j) is in double precision, so a label near a double root can still depend on rounding. The script
reports the size of the smallest |A| margin for this reason.

    python experiments/posthoc_k5_exact.py --out cluster_out_k --j3n cluster_out_j/j3n
"""
import argparse, glob, json, os, pathlib, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
for p in (HERE, ROOT / "src", ROOT / "semcontrols" / "src"):
    sys.path.insert(0, str(p))
import e41_k5_criterion as e41

mp.mp.dps = 60
IMAG_TOL = mp.mpf("1e-25")


def exact_label(s, r, ref=None):
    """ref: the size of the viability (Var(target)). All |r_j| below 1e-12 ref is rounding noise: label zero."""
    if ref is not None and float(np.max(np.abs(r))) < 1e-12 * ref:
        return "zero", None
    s = [mp.mpc(complex(x)) for x in s]
    r = [mp.mpc(complex(x)) for x in r]
    scale = max(abs(x) for x in r) if r else mp.mpf(0)
    if scale == 0:
        return "zero", None
    # A(u) = sum_j r_j s_j prod_{m != j} (s_m^2 + u), coefficients from the highest power down
    A = [mp.mpc(0)] * len(s)
    for j in range(len(s)):
        poly = [mp.mpc(1)]
        for m in range(len(s)):
            if m != j:
                poly = [a + b for a, b in zip(poly + [mp.mpc(0)], [mp.mpc(0)] + [c * s[m] ** 2 for c in poly])]
        A = [a + r[j] * s[j] * c for a, c in zip(A, poly)]
    coef = [mp.re(c) for c in A]
    while coef and abs(coef[0]) <= mp.mpf("1e-40") * max(abs(c) for c in coef):
        coef = coef[1:]
    if not coef or max(abs(c) for c in coef) == 0:
        return "zero", None
    f = lambda u: mp.polyval(coef, u)
    if len(coef) == 1:
        return ("a" if coef[0] > 0 else "b"), float(coef[0])
    roots = mp.polyroots(coef, maxsteps=400, extraprec=400)
    pos = sorted(mp.re(x) for x in roots if abs(mp.im(x)) <= IMAG_TOL * (1 + abs(x)) and mp.re(x) >= 0)
    pts = [mp.mpf(0)] + [(pos[i] + pos[i + 1]) / 2 for i in range(len(pos) - 1)] + ([2 * pos[-1] + 1] if pos else [mp.mpf(1)])
    pts += [mp.mpf(10) ** 30]
    vals = [f(u) for u in pts]
    if min(vals) < 0:
        return "b", float(min(vals) / max(abs(c) for c in coef))
    return ("a'" if pos else "a"), float(min(vals) / max(abs(c) for c in coef))


def j1_rows(out_dir):
    rows = [r for f in sorted((pathlib.Path(out_dir) / "k5j1").glob("*.json")) for r in json.loads(f.read_text())["result"]]
    e33 = {(r["fam"], r["i"]): r for r in json.loads((ROOT / "results" / "e33_j1_used_flow.json").read_text())["rows"]}
    out = []
    for row in rows:
        if row.get("label") == "degenerate" or not e33[(row["fam"], row["i"])]["helpful"]:
            continue
        sy, chan = e41.j1_system(row["fam"], row["i"])
        s, r, _ = e41.residues(sy["B"], sy["D"], sy["X"], sy["h"], sy["T"], chan)
        lab, margin = exact_label(s, r, ref=float(np.asarray(sy["S"])[sy["T"], sy["T"]]))
        out.append(dict(sys=f"{row['fam']}{row['i']}", grid=row["label"], exact=lab, margin=margin))
    return out


def j3_rows(out_dir, j3n_dir, n_sample, seed=11):
    import e35_j3_crn as e35
    net = {}
    for f in glob.glob(str(pathlib.Path(j3n_dir) / "*.json")):
        for r in json.load(open(f))["result"]:
            net[r["k"]] = r
    k3 = [r for f in sorted((pathlib.Path(out_dir) / "k5j3").glob("*.json")) for r in json.loads(f.read_text())["result"]]
    use = [r for r in k3 if r.get("ok") and not r.get("zero_channel") and net.get(r["k"], {}).get("helpful")]
    is_one = lambda n: n["p"] is not None and n["p"] >= 1 - 1e-9 and n["theta"] <= 1e-9
    pick = [r for r in use if r["label"] == "boundary" or (r["label"] == "a" and not is_one(net[r["k"]]))]
    rng = np.random.default_rng(seed)
    for lab in ("a", "b"):
        cand = [r for r in use if r["label"] == lab]
        pick += [cand[i] for i in rng.choice(len(cand), size=min(n_sample, len(cand)), replace=False)]
    out = []
    for row in pick:
        n_ = e35.draw(row["k"])
        x = e35.steady(n_)
        s_, _, _ = e35.lna(n_, x)
        X, h, T = list(s_.agent), s_.env[0], s_.target[0]
        chan = np.array([a not in s_.target for a in X])
        s, r, _ = e41.residues(np.asarray(s_.B, float), np.asarray(s_.D, float), X, h, T, chan)
        lab, margin = exact_label(s, r, ref=float(np.asarray(s_.S, float)[T, T]))
        out.append(dict(k=row["k"], grid=row["label"], exact=lab, margin=margin, j3n_one=bool(is_one(net[row["k"]]))))
    return out


def table(rows):
    t = {}
    for r in rows:
        t.setdefault(r["grid"], {}).setdefault(r["exact"], 0)
        t[r["grid"]][r["exact"]] += 1
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="cluster_out_k")
    ap.add_argument("--j3n", default="cluster_out_j/j3n")
    ap.add_argument("--n_sample", type=int, default=2000)
    a = ap.parse_args()
    J1 = j1_rows(a.out)
    J3 = j3_rows(a.out, a.j3n, a.n_sample)
    res = dict(note="check after the data, not a rule (step T2 of docs/ROADMAP_NEXT.md)",
               J1=dict(n=len(J1), grid_vs_exact=table(J1), disagree=[r for r in J1 if r["grid"] != r["exact"].rstrip("'")]),
               J3=dict(n=len(J3), grid_vs_exact=table(J3),
                       boundary=[r for r in J3 if r["grid"] == "boundary"],
                       k5f_fails=[r for r in J3 if r["grid"] == "a" and not r["j3n_one"]],
                       disagree_in_sample=[r for r in J3 if r["grid"] in ("a", "b") and r["j3n_one"] is not None
                                           and r["grid"] != r["exact"].rstrip("'")]))
    path = ROOT / "results" / "e41_k5_exact_labels.json"
    path.write_text(json.dumps(res, indent=1))
    print("J1", res["J1"]["n"], res["J1"]["grid_vs_exact"])
    print("J3", res["J3"]["n"], res["J3"]["grid_vs_exact"])
    print("wrote", path)


if __name__ == "__main__":
    main()
