"""Post-hoc checks of K1-r (docs/K1r.md), written after the run. NOT pre-registered rules.

1. K1r-b, the 24 covered models with max |J - J_ref| > 1e-4 max |J_ref|: where is the largest difference, does the
   central-difference J change with the step (1e-5, 1e-7 against 1e-6), what does a central difference of the
   independent evaluator give (real arithmetic, step 1e-6), and does the model math use non-smooth functions?
2. K1r-c, the 16 "bad" points: their error, noise ratio, cancellation ratio and spread.

    python experiments/posthoc_k1r.py cluster_out_k/k1r
"""
import json, pathlib, sys, warnings
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
warnings.filterwarnings("ignore")
import e53_k1r as r1  # noqa: E402
import sbml_eval  # noqa: E402
k1 = r1.k1
NONSMOOTH = ("piecewise", "abs(", "floor(", "ceil", "max(", "min(", "gt(", "lt(", "geq(", "leq(", ">", "<")


def fd_eval(path, res, h_rel=1e-6):
    """Central differences of the independent evaluator, real arithmetic."""
    rr, sidx, Nc = res["rr"], res["sidx"], res["Nc"]
    m = rr.model
    ev = sbml_eval.Evaluator(path, rr)
    fl, bl = list(m.getFloatingSpeciesIds()), list(m.getBoundarySpeciesIds())
    allx = np.array(m.getFloatingSpeciesConcentrations())
    xb = np.array(m.getBoundarySpeciesConcentrations())
    x0 = allx[sidx]

    def f(xs):
        c = dict(zip(fl, allx.astype(complex)))
        for k, i in enumerate(sidx):
            c[fl[i]] = complex(xs[k])
        c.update(zip(bl, xb.astype(complex)))
        return Nc @ ev.rates(c).real
    n = len(x0)
    J = np.zeros((n, n))
    for j in range(n):
        h = h_rel * max(abs(x0[j]), 1e-9)
        xp, xm = x0.copy(), x0.copy()
        xp[j] += h
        xm[j] -= h
        J[:, j] = (f(xp) - f(xm)) / (2 * h)
    return J


def fd_rr(res, h_rel):
    rr, sidx = res["rr"], res["sidx"]
    m = rr.model
    x0 = np.array(m.getFloatingSpeciesConcentrations())[sidx]

    def f(xs):
        m.setFloatingSpeciesConcentrations(sidx, np.asarray(xs, float))
        return np.array(m.getFloatingSpeciesConcentrationRates())[sidx]
    n = len(x0)
    J = np.zeros((n, n))
    for j in range(n):
        h = h_rel * max(abs(x0[j]), 1e-9)
        xp, xm = x0.copy(), x0.copy()
        xp[j] += h
        xm[j] -= h
        J[:, j] = (f(xp) - f(xm)) / (2 * h)
    m.setFloatingSpeciesConcentrations(sidx, np.asarray(x0, float))
    return J


def main(out_dir):
    out_dir = pathlib.Path(out_dir)
    recs = {p.stem: json.loads(p.read_text()) for p in sorted(out_dir.glob("BIOMD*.json"))}
    over = [k for k, m in recs.items() if m.get("check", {}).get("covered") and m["jac_dev"] > r1.JAC_TOL]
    res1 = []
    for mid in over:
        path = k1.DATA / f"{mid}.xml"
        res, _ = k1.load_model(path)
        J = res["J"]
        Jref, _, _ = r1.exact_jacobian(path, res)
        sc = max(np.max(np.abs(Jref)), 1e-300)
        D = np.abs(J - Jref)
        i, j = np.unravel_index(np.argmax(D), D.shape)
        Jev = fd_eval(path, res)
        steps = {}
        for h in (1e-5, 1e-7):
            steps[str(h)] = float(np.max(np.abs(fd_rr(res, h) - J)) / sc)
        txt = path.read_text(encoding="utf-8", errors="ignore")
        kl = txt[txt.find("<listOfReactions"):] if "<listOfReactions" in txt else ""
        ns = sorted({w for w in ("piecewise", "<abs/>", "<floor/>", "<ceiling/>", "<max/>", "<min/>", "<gt/>", "<lt/>",
                                 "<geq/>", "<leq/>") if w in txt})
        res1.append(dict(model=mid, dev=recs[mid]["jac_dev"], entry=[res["ids"][i], res["ids"][j]],
                         J=float(J[i, j]), Jref=float(Jref[i, j]), scale=float(sc),
                         dev_eval_fd_vs_ref=float(np.max(np.abs(Jev - Jref)) / sc),
                         dev_eval_fd_vs_rr_fd=float(np.max(np.abs(Jev - J)) / sc),
                         rr_step_change=steps, nonsmooth_math=ns))
        print(res1[-1], flush=True)
    # 2
    P = []
    for mid, m in recs.items():
        for fam, pts in m.get("points", {}).items():
            if isinstance(pts, list):
                for p in pts:
                    lim = p["noise_ratio"] > r1.NOISE_LIM or p["cancel"] > r1.CANCEL_LIM
                    if not lim and p["err"] > max(1e-6, 10 * p["spread"]):
                        P.append(dict(model=mid, fam=fam, err=p["err"], noise_ratio=p["noise_ratio"],
                                      cancel=p["cancel"], spread=p["spread"], label=p["label"]))
    out = dict(k1r_b_over=res1, k1r_c_bad=sorted(P, key=lambda d: -d["err"]))
    (HERE.parent / "results" / "e53_k1r_posthoc.json").write_text(json.dumps(out, indent=1))
    for p in out["k1r_c_bad"]:
        print(p)


if __name__ == "__main__":
    main(sys.argv[1])
