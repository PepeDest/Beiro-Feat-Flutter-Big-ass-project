"""Post-hoc checks of K1b, K1c and K1d (docs/K.md). These are NOT pre-registered rules.

The K1 run of 2026-12-10 failed K1b, K1c and K1d. This script looks at the models that failed:

  K1b  For each flagged model: (1) the Jacobian of the run (central differences, step 1e-6) against the same
       Jacobian with the steps 1e-4 ... 1e-8, (2) the roadrunner Jacobian with other step sizes and modes.
  K1c  For each model with a bad point: the same points again (the same random draws), with the integral on a
       log scale of omega, split at the eigenvalues of A. Also the cancellation ratio int |g| / |V|.
  K1d  For each model with a failed point: a finer witness search (4001 values of epsilon, eta down to 1e-14) and
       the distance of the label from the boundary of the cone of Corollary 4.2.
  D    The D2 and D3 numbers again without the flagged models (from the run output only).

    python experiments/posthoc_k1_checks.py --out cluster_out_k --workers 4
"""
import argparse, json, os, pathlib, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")                               # one thread for each worker process
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e42_k1_biomodels as e42

FD_STEPS = (1e-4, 1e-5, 1e-6, 1e-7, 1e-8)
RR_SETTINGS = (("conc", 1e-5), ("conc", 1e-7), ("conc", 1e-9), ("amount", 1e-5))
EPS_FINE = np.geomspace(1e-4, 1e4, 4001)
ETA_FINE = np.geomspace(1e-1, 1e-14, 40)


def proj_J(res):
    return res["Q"] @ res["A"] @ res["Q"].T


# ---------------------------------------------------------------- K1b
def check_jac(path):
    import roadrunner
    C = roadrunner.Config
    out = dict(id=path.stem)
    ref = None
    devs = {}
    for h in FD_STEPS:
        e42.FD_STEP = h
        res, st = e42.load_model(path)
        if st != "ok":
            out["status_" + str(h)] = st
            continue
        P = proj_J(res)
        if h == 1e-6:
            ref = P
            out["k1b_dev_run"] = res["info"]["k1b_dev"]
            out["k1b_error"] = res["info"].get("k1b_error")
        devs[h] = P
    e42.FD_STEP = 1e-6
    if ref is None:
        out["status"] = "no_ref"
        return out
    scale = max(float(np.max(np.abs(ref))), 1e-300)
    out["fd_dev"] = {str(h): float(np.max(np.abs(P - ref)) / scale) for h, P in devs.items()}
    rr_dev = {}
    for mode, step in RR_SETTINGS:
        C.setValue(C.ROADRUNNER_JACOBIAN_MODE, C.ROADRUNNER_JACOBIAN_MODE_CONCENTRATIONS if mode == "conc"
                   else C.ROADRUNNER_JACOBIAN_MODE_AMOUNTS)
        C.setValue(C.ROADRUNNER_JACOBIAN_STEP_SIZE, step)
        res, st = e42.load_model(path)
        rr_dev[f"{mode}_{step:g}"] = res["info"]["k1b_dev"] if st == "ok" else None
    C.setValue(C.ROADRUNNER_JACOBIAN_MODE, C.ROADRUNNER_JACOBIAN_MODE_CONCENTRATIONS)
    C.setValue(C.ROADRUNNER_JACOBIAN_STEP_SIZE, 1e-5)
    out["rr_dev"] = rr_dev
    out["status"] = "ok"
    return out


# ---------------------------------------------------------------- K1c and K1d (the same draws as e42.check_points)
def seg_integral(g, bps, rel=1e-12):
    """The integral of g over (0, inf): log scale between the break points, plain quad on the two tails."""
    from scipy.integrate import quad
    bps = np.sort(np.asarray([b for b in bps if np.isfinite(b) and b > 0], float))
    keep = [bps[0]]
    for b in bps[1:]:                                            # merge break points closer than 0.02 decades
        if np.log10(b / keep[-1]) > 0.02:
            keep.append(b)
    bps = np.array(keep)
    lo, hi = bps[0] * 1e-6, bps[-1] * 1e6
    us = np.log(np.concatenate([[lo], bps, [hi]]))
    # more points between far break points: at most one decade for each segment
    grid = [us[0]]
    for a, b in zip(us[:-1], us[1:]):
        k = max(1, int(np.ceil((b - a) / np.log(10.0))))
        grid.extend(np.linspace(a, b, k + 1)[1:])
    tot = quad(g, 0, lo, limit=200, epsabs=0, epsrel=rel)[0]
    for a, b in zip(grid[:-1], grid[1:]):
        tot += quad(lambda u: g(np.exp(u)) * np.exp(u), a, b, limit=200, epsabs=0, epsrel=rel)[0]
    tot += quad(g, hi, np.inf, limit=200, epsabs=0, epsrel=rel)[0]
    return tot


def check_points_posthoc(A, Q, Bz, r, rng):
    from scipy.integrate import quad
    out = []
    n_out, n_in = Q.shape[0], Bz.shape[1]
    ev = np.linalg.eigvals(A)
    ev_bps = list(np.abs(ev)) + list(np.abs(ev.imag)) + list(np.abs(ev.real))
    from scipy.linalg import matrix_balance
    Abal, T = matrix_balance(A, permute=False)
    Tinv, cbal = np.linalg.inv(T), Q @ T
    from scipy.linalg import schur, solve_triangular
    Ts, Zs = schur(A.astype(complex), output='complex')          # K(s) in O(n^2): a triangular solve
    cZ = Q @ Zs
    for _ in range(e42.N_CHECK_V):
        yo, ii = int(rng.integers(n_out)), int(rng.integers(n_in))
        lam = float(e42.KAPPA[rng.integers(len(e42.KAPPA))] * r)
        Om = float(e42.RATIO[rng.integers(len(e42.RATIO))] * lam)
        z = lam + 1j * Om
        c, b = Q[yo], Bz[:, ii]
        K = lambda s: c @ np.linalg.solve(s * np.eye(A.shape[0]) - A, b)
        Kz = K(z)
        if abs(Kz) == 0:
            continue
        sgn = -1.0 if np.real(Kz) < 0 else 1.0
        # the noise floor of Re K(z): the cancellation in the dot product, and a second arithmetic path (balanced A)
        xz = np.linalg.solve(z * np.eye(A.shape[0]) - A, b)
        noise_ratio = float(np.sum(np.abs(c * xz)) / max(abs(np.real(Kz)), 1e-300))
        Kz_bal = cbal[yo] @ np.linalg.solve(z * np.eye(A.shape[0]) - Abal, Tinv @ b)
        spread = float(abs(np.real(Kz_bal) - np.real(Kz)) / max(abs(np.real(Kz)), 1e-300))
        t0, eps = abs(z) * rng.uniform(0.1, 10), abs(z) * rng.uniform(0.05, 1)
        zb = Zs.conj().T @ b
        Kf = lambda s: cZ[yo] @ solve_triangular(s * np.eye(A.shape[0]) - Ts, zb)
        Hs = [lambda s: 1.0 + 0 * s, lambda s: (s * s - eps * s + t0 * t0) / (s * s + eps * s + t0 * t0)]
        S = lambda w: lam / (lam ** 2 + (w - Om) ** 2) + lam / (lam ** 2 + (w + Om) ** 2)
        errs, errs_new, cancel = [], [], []
        for H in Hs:
            g = lambda w: np.real(K(1j * w) * H(1j * w)) * S(w) / np.pi
            ref = float(np.real(K(z) * H(z)))
            den = max(abs(ref), abs(np.real(Kz)) * 1e-3, 1e-300)
            pts = sorted({Om, t0, abs(z)})
            val = quad(g, 0, pts[-1] * 10, points=pts, limit=2000, epsabs=0, epsrel=1e-12)[0]
            val += quad(g, pts[-1] * 10, np.inf, limit=2000, epsabs=0, epsrel=1e-12)[0]
            errs.append(abs(val - ref) / den)
            bps = ev_bps + [Om, t0, abs(z), lam, eps]
            gf = lambda w: np.real(Kf(1j * w) * H(1j * w)) * S(w) / np.pi
            v2 = seg_integral(gf, bps)
            errs_new.append(abs(v2 - ref) / den)
            cancel.append(seg_integral(lambda w: abs(gf(w)), bps, rel=1e-4) / den)
        lab = int(e42.osc_label(np.array([Kz]), np.array([z]))[0])
        V1 = sgn * np.real(Kz)
        Kn = sgn * Kz
        phi, th = float(np.angle(Kn)), float(np.arctan2(Om, lam))
        item = dict(k1c_err=float(max(errs)), k1c_err_log=float(max(errs_new)), cancel=float(max(cancel)),
                    label=lab, cone_margin=float(np.pi / 2 - th - abs(phi)), re_over_abs=float(abs(np.real(Kz)) / abs(Kz)),
                    cond_A=float(np.linalg.cond(A)), point=[yo, ii, lam, Om, float(t0), float(eps)],
                    errs=[float(x) for x in errs], errs_log=[float(x) for x in errs_new],
                    noise_ratio=noise_ratio, spread=spread)
        if lab == 0:
            worst = -np.inf
            for _ in range(e42.N_RANDOM_H):                       # the same draws as the run
                Hz = rng.uniform(0, 1) / (1 + z * abs(z) ** -1 * np.exp(rng.uniform(-3, 3)))
                for _k in range(int(rng.integers(1, 4))):
                    if rng.uniform() < 0.5:
                        aa = abs(z) * np.exp(rng.uniform(-3, 3))
                        Hz *= (z - aa) / (z + aa)
                    else:
                        tt, ee = abs(z) * np.exp(rng.uniform(-3, 3)), abs(z) * np.exp(rng.uniform(-3, 1))
                        Hz *= (z * z - ee * z + tt * tt) / (z * z + ee * z + tt * tt)
                worst = max(worst, float(np.real(Kn * Hz)) / V1 - 1)
            item["k1d_ok"] = bool(worst <= 1e-9)
        elif lab == 1:
            neg = np.real(Kn / z) < 0
            Hw = (lambda e: (z - e) / (z + e)) if neg else (lambda e: (1 - e * z) / (1 + e * z))
            sc = abs(z) if neg else 1 / abs(z)
            # the run: the coarse grid
            best = max((float(np.real(Kn * Hw(f * sc))), f) for f in e42.EPS_GRID)
            ok = False
            if best[0] > V1:
                for eta in e42.ETA_GRID:
                    if float(np.real(Kn * (1 - eta) * Hw(best[1] * sc))) > V1:
                        ok = True; break
            item["k1d_ok"] = ok
            # post hoc: the fine grid, both first-order forms, and the second-order all-pass of Theorem 4 (b)
            cands = [float(np.real(Kn * (z - e) / (z + e))) for e in EPS_FINE * abs(z)]
            cands += [float(np.real(Kn * (1 - e * z) / (1 + e * z))) for e in EPS_FINE / abs(z)]
            for tt in np.geomspace(1e-2, 1e2, 81) * abs(z):
                for ee in np.geomspace(1e-4, 1e1, 51) * tt:
                    cands.append(float(np.real(Kn * (z * z - ee * z + tt * tt) / (z * z + ee * z + tt * tt))))
            bestv = max(cands)
            item["fine_gain"] = bestv / V1 - 1
            item["fine_ok"] = bool(any(bestv * (1 - eta) > V1 for eta in ETA_FINE))
        out.append(item)
    return out


def replay(path, seed, n_coupled):
    t0 = time.time()
    res, st = e42.load_model(path)
    if st != "ok":
        return dict(id=path.stem, status=st)
    rng = np.random.default_rng([4201, seed])
    out = dict(id=path.stem, status="ok")
    for fam, (Bz, _names) in res["fam"].items():
        if Bz.shape[1] == 0:
            continue
        nc = n_coupled.get(f"fam{fam}", 0)
        if nc == 0:
            continue
        out[f"fam{fam}"] = check_points_posthoc(res["A"], res["Q"], Bz, res["r"], rng)
        rng.choice(nc, size=min(e42.N_CHECK_Z, nc), replace=False)   # the draw of check_zeros in the run
    out["sec"] = time.time() - t0
    return out


def work(job):
    kind, name, seed, nc = job
    path = e42.DATA / f"{name}.xml"
    try:
        return kind, check_jac(path) if kind == "b" else replay(path, seed, nc)
    except Exception as e:
        return kind, dict(id=name, status="error", error=str(e)[:200])


# ---------------------------------------------------------------- D without the flagged models
def d_without(models, drop):
    res = {}
    for fam in ("famI", "famII"):
        P = [(m, k) for m in models if fam in m and m["id"] not in drop for k in range(len(m[fam]["out"]))]
        calm = np.array([m[fam]["calm_B"][k] for m, k in P])
        m1 = np.array([np.inf if m[fam]["margin"][k][4] is None else m[fam]["margin"][k][4] for m, k in P])
        res[fam] = dict(models=len({m["id"] for m, _ in P}), pathways=len(P),
                        frac_calm_B=float(calm.mean()) if len(P) else None,
                        n_calm_B=int(calm.sum()), frac_margin_below_1=float(np.mean(m1 < 1)) if len(P) else None)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="cluster_out_k")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--only", default="bcd")
    a = ap.parse_args()
    out_dir = pathlib.Path(a.out)
    recs = [json.loads(f.read_text())["result"] for f in sorted((out_dir / "k1").glob("k1_BIOMD*.json"))]
    names = sorted(f.stem for f in e42.DATA.glob("BIOMD*.xml"))
    seed_of = {n: j for j, n in enumerate(names)}               # the seed of e42.tasks: the index in the sorted list
    ok = [m for m in recs if m["status"] == "ok"]
    fb = {m["id"] for m in ok if m["k1b_dev"] is None or m["k1b_dev"] > 1e-4}
    fc, fd = set(), set()
    for m in ok:
        for fam in ("famI", "famII"):
            for p in m.get(fam, {}).get("checks_v", []):
                if not p["k1c_err"] <= 1e-6:
                    fc.add(m["id"])
                if "k1d_ok" in p and not p["k1d_ok"]:
                    fd.add(m["id"])
    ncs = {m["id"]: {f: len(m[f]["out"]) for f in ("famI", "famII") if f in m} for m in ok}
    jobs = []
    if "b" in a.only:
        jobs += [("b", i, seed_of[i], None) for i in sorted(fb)]
    if "c" in a.only or "d" in a.only:
        jobs += [("cd", i, seed_of[i], ncs[i]) for i in sorted(fc | fd)]
    # the slow models first
    sec = {m["id"]: m.get("sec", 0) for m in ok}
    jobs.sort(key=lambda j: -sec.get(j[1], 0))
    pdir = out_dir / "posthoc_k1"
    pdir.mkdir(exist_ok=True)
    jobs = [j for j in jobs if not (pdir / f"{j[0]}_{j[1]}.json").exists()]   # keep the results of an earlier start
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(a.workers) as pool:
        for n, (kind, r) in enumerate(pool.imap_unordered(work, jobs), 1):
            (pdir / f"{kind}_{r['id']}.json").write_text(json.dumps(r))
            print(f"{time.strftime('%H:%M:%S')} {n}/{len(jobs)} {kind} {r['id']} {r.get('status')}", flush=True)
    print(f"done in {(time.time() - t0) / 3600:.2f} h")
    summary = dict(flagged=dict(b=sorted(fb), c=sorted(fc), d=sorted(fd)),
                   D_all=d_without(ok, set()), D_without_b=d_without(ok, fb), D_without_c=d_without(ok, fc),
                   D_without_bcd=d_without(ok, fb | fc | fd))
    (pdir / "summary_D.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
