"""K1-r (docs/K1r.md): the three failed checks of K1 again, as rules written before the run, with better methods.

For each of the 284 models that enter K1 (the code of K1, experiments/e42_k1_biomodels.py):
- K1r-b: the Jacobian of K1 (central differences) against an exact Jacobian: the complex-step derivative of an
  independent evaluator of the SBML rate laws (experiments/sbml_eval.py). A model is "covered" if the evaluator gives
  the roadrunner reaction rates and concentration rates at the steady state and at 3 perturbed states.
- K1r-a: the family I calm labels again (as K1), and with the exact Jacobian (descriptive).
- K1r-c and K1r-d: 4 new random points on coupled pathways for each model and family (seed [4202, model index]):
  the identity V(H) = Re[K(z) H(z)] with the integral on a log scale of omega, and the theorem with 1000 random
  filters (label A) or the fine witness search (label B).

    python experiments/e53_k1r.py --smoke 3        # 3 models, for the code only
    python experiments/e53_k1r.py --run OUT --procs 3
    python experiments/e53_k1r.py --analyze OUT    # the verdicts, into results/e53_k1r.json
"""
import argparse, json, pathlib, sys, time
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e42_k1_biomodels as k1  # noqa: E402

K1_OUT = ROOT / "cluster_out_k" / "k1"
N_PERTURB, PERTURB = 3, 0.01
RATE_TOL = 1e-9                 # the evaluator check: max |v - v_rr| <= RATE_TOL x max(|v_rr|, tiny)
JAC_TOL = 1e-4                  # K1r-b: max |J - J_ref| <= JAC_TOL x max |J_ref|
NOISE_LIM, CANCEL_LIM = 1e4, 1e6
EPS_FINE = np.geomspace(1e-4, 1e4, 4001)
ETA_FINE = np.geomspace(1e-1, 1e-14, 40)
CS_H = 1e-30


def model_list():
    man = ROOT / "cluster" / "data" / "biomodels_curated_manifest.tsv"
    ids = sorted(line.split("\t")[0] for line in man.read_text().splitlines()[1:] if line.strip())
    seed = {i: j for j, i in enumerate(ids)}
    out = []
    for p in sorted(K1_OUT.glob("k1_BIOMD*.json")):
        r = json.loads(p.read_text())["result"]
        if r.get("status") == "ok":
            out.append(dict(id=r["id"], seed=seed[r["id"]], famI=r.get("famI")))
    return out


# ---------------------------------------------------------------- the exact Jacobian
def exact_jacobian(path, res):
    """Returns (J_ref, BI_ref, check) or raises sbml_eval.Unsupported."""
    import sbml_eval
    rr, sidx, Nc, ids = res["rr"], res["sidx"], res["Nc"], res["ids"]
    m = rr.model
    ev = sbml_eval.Evaluator(path, rr)
    fl_ids = list(m.getFloatingSpeciesIds())
    b_ids = list(m.getBoundarySpeciesIds())
    x0 = np.array(m.getFloatingSpeciesConcentrations())[sidx]
    xb = np.array(m.getBoundarySpeciesConcentrations())

    def conc_of(xs, xbs):
        allc = dict(zip(fl_ids, np.array(m.getFloatingSpeciesConcentrations(), dtype=complex)))
        for k, i in enumerate(sidx):
            allc[fl_ids[i]] = xs[k]
        allc.update(zip(b_ids, xbs))
        return allc
    # the check against roadrunner at the steady state and at perturbed states
    rng = np.random.default_rng(0)
    worst_v, worst_f = 0.0, 0.0
    for k in range(N_PERTURB + 1):
        xs = x0 if k == 0 else x0 * (1 + PERTURB * rng.uniform(-1, 1, len(x0)))
        m.setFloatingSpeciesConcentrations(sidx, np.asarray(xs, float))
        v_rr = np.array(m.getReactionRates())
        f_rr = np.array(m.getFloatingSpeciesConcentrationRates())[sidx]
        v = ev.rates(conc_of(xs.astype(complex), xb.astype(complex))).real
        f = Nc @ v
        sv = max(np.max(np.abs(v_rr)) if len(v_rr) else 0.0, 1e-300)
        sf = max(np.max(np.abs(Nc) @ np.abs(v_rr)) if len(v_rr) else 0.0, 1e-300)
        worst_v = max(worst_v, float(np.max(np.abs(v - v_rr)) / sv) if len(v) else 0.0)
        worst_f = max(worst_f, float(np.max(np.abs(f - f_rr)) / sf) if len(f) else 0.0)
    m.setFloatingSpeciesConcentrations(sidx, np.asarray(x0, float))
    check = dict(rate_dev=worst_v, flux_dev=worst_f, covered=bool(worst_v <= RATE_TOL and worst_f <= RATE_TOL))
    n = len(sidx)
    J = np.zeros((n, n))
    for j in range(n):
        h = CS_H * max(abs(x0[j]), 1e-9)
        xs = x0.astype(complex)
        xs[j] += 1j * h
        J[:, j] = Nc @ (ev.rates(conc_of(xs, xb.astype(complex))).imag / h)
    bidx = res["bidx"]
    BI = np.zeros((n, len(bidx)))
    for k, jb in enumerate(bidx):
        h = CS_H * max(abs(xb[jb]), 1e-9)
        xbs = xb.astype(complex)
        xbs[jb] += 1j * h
        BI[:, k] = Nc @ (ev.rates(conc_of(x0.astype(complex), xbs)).imag / h)
    return J, BI, check


# ---------------------------------------------------------------- K1r-c and K1r-d
def seg_integral(g, bps, rel=1e-12):
    from posthoc_k1_checks import seg_integral as si
    return si(g, bps, rel)


def coupled_one(A, c, b, r):
    lam = r * 10.0 ** k1.REAL_X
    n = A.shape[0]
    K = np.array([np.real(c @ np.linalg.solve(l * np.eye(n) - A, b)) for l in lam[::4]])
    return np.max(np.abs(K)) > k1.COUPLE_TOL * np.linalg.norm(c) * np.linalg.norm(b) / r


def check_points(A, Q, Bz, r, rng):
    from scipy.linalg import matrix_balance, schur, solve_triangular
    out = []
    n = A.shape[0]
    n_out, n_in = Q.shape[0], Bz.shape[1]
    ev = np.linalg.eigvals(A)
    ev_bps = list(np.abs(ev)) + list(np.abs(ev.imag)) + list(np.abs(ev.real))
    Abal, T = matrix_balance(A, permute=False)
    Tinv, cbal = np.linalg.inv(T), Q @ T
    Ts, Zs = schur(A.astype(complex), output="complex")
    cZ = Q @ Zs
    I = np.eye(n)
    for _ in range(k1.N_CHECK_V):
        for _try in range(100):                                # a coupled pathway
            yo, ii = int(rng.integers(n_out)), int(rng.integers(n_in))
            if coupled_one(A, Q[yo], Bz[:, ii], r):
                break
        else:
            continue
        lam = float(k1.KAPPA[rng.integers(len(k1.KAPPA))] * r)
        Om = float(k1.RATIO[rng.integers(len(k1.RATIO))] * lam)
        z = lam + 1j * Om
        c, b = Q[yo], Bz[:, ii]
        zb = Zs.conj().T @ b
        Kf = lambda s: cZ[yo] @ solve_triangular(s * I - Ts, zb)
        Kz = c @ np.linalg.solve(z * I - A, b)
        if abs(Kz) == 0:
            continue
        xz = np.linalg.solve(z * I - A, b)
        noise_ratio = float(np.sum(np.abs(c * xz)) / max(abs(np.real(Kz)), 1e-300))
        Kz_bal = cbal[yo] @ np.linalg.solve(z * I - Abal, Tinv @ b)
        spread = float(abs(np.real(Kz_bal) - np.real(Kz)) / max(abs(np.real(Kz)), 1e-300))
        t0, eps = abs(z) * rng.uniform(0.1, 10), abs(z) * rng.uniform(0.05, 1)
        Hs = [lambda s: 1.0 + 0 * s, lambda s: (s * s - eps * s + t0 * t0) / (s * s + eps * s + t0 * t0)]
        S = lambda w: lam / (lam ** 2 + (w - Om) ** 2) + lam / (lam ** 2 + (w + Om) ** 2)
        errs, cancel = [], []
        for H in Hs:
            ref = float(np.real(Kz * H(z)))
            den = max(abs(ref), abs(np.real(Kz)) * 1e-3, 1e-300)
            gf = lambda w: np.real(Kf(1j * w) * H(1j * w)) * S(w) / np.pi
            bps = ev_bps + [Om, t0, abs(z), lam, eps]
            errs.append(abs(seg_integral(gf, bps) - ref) / den)
            cancel.append(seg_integral(lambda w: abs(gf(w)), bps, rel=1e-4) / den)
        lab = int(k1.osc_label(np.array([Kz]), np.array([z]))[0])
        sgn = -1.0 if np.real(Kz) < 0 else 1.0
        V1, Kn = sgn * np.real(Kz), sgn * Kz
        item = dict(err=float(max(errs)), noise_ratio=noise_ratio, cancel=float(max(cancel)), spread=spread,
                    label=lab, point=[yo, ii, lam, Om])
        if lab == 0:
            worst = -np.inf
            for _r in range(k1.N_RANDOM_H):
                Hz = rng.uniform(0, 1) / (1 + z * abs(z) ** -1 * np.exp(rng.uniform(-3, 3)))
                for _k in range(int(rng.integers(1, 4))):
                    if rng.uniform() < 0.5:
                        aa = abs(z) * np.exp(rng.uniform(-3, 3))
                        Hz *= (z - aa) / (z + aa)
                    else:
                        tt, ee = abs(z) * np.exp(rng.uniform(-3, 3)), abs(z) * np.exp(rng.uniform(-3, 1))
                        Hz *= (z * z - ee * z + tt * tt) / (z * z + ee * z + tt * tt)
                worst = max(worst, float(np.real(Kn * Hz)) / V1 - 1)
            item["d_ok"] = bool(worst <= 1e-9)
            item["d_worst"] = worst
        elif lab == 1:
            cands = [float(np.real(Kn * (z - e) / (z + e))) for e in EPS_FINE * abs(z)]
            cands += [float(np.real(Kn * (1 - e * z) / (1 + e * z))) for e in EPS_FINE / abs(z)]
            for tt in np.geomspace(1e-2, 1e2, 81) * abs(z):
                for ee in np.geomspace(1e-4, 1e1, 51) * tt:
                    cands.append(float(np.real(Kn * (z * z - ee * z + tt * tt) / (z * z + ee * z + tt * tt))))
            best = max(cands)
            item["d_gain"] = best / V1 - 1
            item["d_ok"] = bool(any(best * (1 - eta) > V1 for eta in ETA_FINE))
        out.append(item)
    return out


# ---------------------------------------------------------------- one model
def run_model(rec):
    t0 = time.time()
    path = k1.DATA / f"{rec['id']}.xml"
    out = dict(id=rec["id"])
    try:
        res, status = k1.load_model(path)
    except Exception as e:
        out.update(status="load_error", error=str(e)[:200])
        return out
    out["status"] = status
    if status != "ok":
        return out
    A, Q, J, r = res["A"], res["Q"], res["J"], res["r"]
    # K1r-b
    try:
        Jref, BIref, chk = exact_jacobian(path, res)
        out["check"] = chk
        out["jac_dev"] = float(np.max(np.abs(J - Jref)) / max(np.max(np.abs(Jref)), 1e-300))
    except Exception as e:                                       # Unsupported, or an evaluation error
        out["check"] = dict(covered=False, error=f"{type(e).__name__}: {str(e)[:150]}")
        Jref = None
    # K1r-a: the family I labels again, and with the exact Jacobian
    if "I" in res["fam"] and res["fam"]["I"][0].shape[1]:
        Bz = res["fam"]["I"][0]
        a = k1.analyze_linear(A, Bz, Q, r)
        o, i = np.nonzero(a["coupled"])
        stored = rec["famI"] or dict(out=[], inp=[], calm_B=[])
        sset = {(oo, ii): c for oo, ii, c in zip(stored["out"], stored["inp"], stored["calm_B"])}
        out["famI"] = dict(n=len(o), same_coupled=bool(set(zip(o.tolist(), i.tolist())) == set(sset)),
                           same_labels=int(sum(sset.get((oo, ii)) == int(a["calm_B"][oo, ii]) for oo, ii in zip(o, i))))
        if Jref is not None and out["check"]["covered"]:
            Aref = Q.T @ Jref @ Q
            evr = np.linalg.eigvals(Aref)
            if np.max(evr.real) < -k1.STAB_TOL * r:
                ar = k1.analyze_linear(Aref, Q.T @ BIref, Q, r)
                out["famI"]["exact"] = dict(stable=True, calm_B=int(sum(ar["calm_B"][oo, ii] for oo, ii in zip(o, i))),
                                            same_as_fd=int(sum(ar["calm_B"][oo, ii] == a["calm_B"][oo, ii] for oo, ii in zip(o, i))),
                                            calm_B_fd=int(sum(a["calm_B"][oo, ii] for oo, ii in zip(o, i))))
            else:
                out["famI"]["exact"] = dict(stable=False)
    # K1r-c and K1r-d
    rng = np.random.default_rng([4202, rec["seed"]])
    pts = {}
    for fam, (Bz, _names) in res["fam"].items():
        if Bz.shape[1] == 0:
            continue
        try:
            pts[fam] = check_points(A, Q, Bz, r, rng)
        except Exception as e:
            pts[fam] = dict(error=str(e)[:200])
    out["points"] = pts
    out["sec"] = time.time() - t0
    return out


def _work(rec):
    try:
        return run_model(rec)
    except Exception as e:
        return dict(id=rec["id"], status="error", error=str(e)[:200])


def run_all(out_dir, procs, limit=None):
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    recs = [r for r in model_list() if not (out_dir / f"{r['id']}.json").exists()]
    if limit:
        recs = recs[:limit]
    from multiprocessing import Pool
    with Pool(procs) as pool:
        for res in pool.imap_unordered(_work, recs):
            (out_dir / f"{res['id']}.json").write_text(json.dumps(res))
            print(res["id"], res.get("status"), f"{res.get('sec', 0):.0f}s", flush=True)


# ---------------------------------------------------------------- verdicts
def analyze(out_dir):
    out_dir = pathlib.Path(out_dir)
    recs = [json.loads(p.read_text()) for p in sorted(out_dir.glob("BIOMD*.json"))]
    ok = [m for m in recs if m.get("status") == "ok"]
    res = dict(models=len(recs), models_ok=len(ok))
    # K1r-a
    fi = [m["famI"] for m in ok if "famI" in m]
    res["K1r-a"] = dict(models=len(fi), same_coupled=sum(f["same_coupled"] for f in fi),
                        pathways=sum(f["n"] for f in fi), same_labels=sum(f["same_labels"] for f in fi),
                        verdict="pass" if fi and all(f["same_coupled"] for f in fi)
                        and sum(f["same_labels"] for f in fi) == sum(f["n"] for f in fi) else "fail")
    ex = [f["exact"] for f in fi if "exact" in f]
    exs = [e for e in ex if e.get("stable")]
    res["exact_labels"] = dict(models=len(ex), stable=len(exs), pathways=sum(e["same_as_fd"] for e in exs),
                               calm_B_fd=sum(e["calm_B_fd"] for e in exs), calm_B_exact=sum(e["calm_B"] for e in exs))
    # K1r-b
    cov = [m for m in ok if m.get("check", {}).get("covered")]
    good = [m for m in cov if m["jac_dev"] <= JAC_TOL]
    errs = {}
    for m in ok:
        e = m.get("check", {}).get("error")
        if e:
            k = e.split(":")[0] + (": " + e.split(":")[1].strip()[:40] if ":" in e else "")
            errs[k] = errs.get(k, 0) + 1
    if len(cov) < 0.8 * len(ok):
        vb = "not testable"
    else:
        vb = "pass" if len(good) >= 0.95 * len(cov) else "fail"
    devs = sorted(m["jac_dev"] for m in cov)
    res["K1r-b"] = dict(covered=len(cov), within=len(good), not_covered=len(ok) - len(cov), errors=errs,
                        dev_quantiles=[float(np.quantile(devs, q)) for q in (0.5, 0.9, 0.99, 1.0)] if devs else None,
                        over=[(m["id"], m["jac_dev"]) for m in cov if m["jac_dev"] > JAC_TOL],
                        verdict=vb)
    # K1r-c and K1r-d
    P = [p for m in ok for f in m.get("points", {}).values() if isinstance(f, list) for p in f]
    lim = [p for p in P if p["noise_ratio"] > NOISE_LIM or p["cancel"] > CANCEL_LIM]
    free = [p for p in P if not (p["noise_ratio"] > NOISE_LIM or p["cancel"] > CANCEL_LIM)]
    bad = [p for p in free if p["err"] > max(1e-6, 10 * p["spread"])]
    res["K1r-c"] = dict(points=len(P), precision_limited=len(lim), free=len(free), bad=len(bad),
                        max_err_free=max((p["err"] for p in free), default=None),
                        within_1e6_all=sum(p["err"] <= 1e-6 for p in P),
                        verdict="pass" if P and not bad and len(lim) <= 0.25 * len(P) else "fail")
    D = [p for p in P if "d_ok" in p]
    res["K1r-d"] = dict(points=len(D), label_A=sum(p["label"] == 0 for p in D), label_B=sum(p["label"] == 1 for p in D),
                        failed=sum(not p["d_ok"] for p in D),
                        verdict="pass" if D and all(p["d_ok"] for p in D) else "fail")
    res["point_errors"] = sum(1 for m in ok for f in m.get("points", {}).values() if isinstance(f, dict))
    res["seconds"] = sum(m.get("sec", 0) for m in recs)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", type=int)
    ap.add_argument("--run")
    ap.add_argument("--procs", type=int, default=3)
    ap.add_argument("--analyze")
    a = ap.parse_args()
    if a.smoke:
        for rec in model_list()[:a.smoke]:
            r = run_model(rec)
            print(json.dumps({k: v for k, v in r.items() if k != "points"}),
                  {f: (len(v) if isinstance(v, list) else v) for f, v in r.get("points", {}).items()}, flush=True)
    if a.run:
        run_all(a.run, a.procs)
    if a.analyze:
        res = analyze(a.analyze)
        (ROOT / "results" / "e53_k1r.json").write_text(json.dumps(res, indent=1))
        print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
