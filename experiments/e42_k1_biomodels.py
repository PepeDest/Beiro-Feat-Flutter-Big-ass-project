"""Niche K, step K1 (docs/K.md): the sieve of BioModels with Theorem 4.

For each manually curated model of BioModels (the fixed list cluster/data/biomodels_curated_manifest.tsv): the steady state, the reduced Jacobian, the pathways of families I
(boundary species -> floating species) and II (reaction flux -> floating species), the calm label (Corollary 4.1) and
the oscillating labels with the timing margin (Corollary 4.2). Checks K1a (synthetic kernels), K1b (Jacobian against
roadrunner), K1c (V identity), K1d (the theorem on the data) and K1e (calm grid against exact zeros).

    python cluster/fetch_biomodels.py                     # the data, with the SHA-256 check
    python experiments/e42_k1_biomodels.py --smoke        # K1a and 5 models, for the code only
    python cluster/run_cluster.py --jobs k1               # all models of the list (one task for each model)
    python experiments/e42_k1_biomodels.py --analyze OUT  # the verdicts and the tables from the output folder OUT
"""
import argparse, json, pathlib, sys, time
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
DATA = ROOT / "cluster" / "data" / "biomodels_curated"

N_MAX, SS_TOL, NEG_TOL, STAB_TOL = 300, 1e-9, 1e-9, 1e-9
FD_STEP, RANK_TOL = 1e-6, 1e-10
REAL_X = np.linspace(-4, 4, 2001)                         # lambda = r 10^x
KAPPA = 10.0 ** np.linspace(-2, 2, 9)
RATIO = np.concatenate([[0.0], np.geomspace(1e-2, 1e2, 41)])
COUPLE_TOL, SIGN_TOL, RE_TOL = 1e-9, 1e-8, 1e-12
EPS_GRID = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
ETA_GRID = (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)
N_CHECK_V, N_CHECK_Z, N_RANDOM_H = 4, 8, 1000


# ---------------------------------------------------------------- labels (Corollaries 4.1 and 4.2)
def calm_label(Kreal):
    """Kreal: (n_grid, ...) values of K on the real grid. 'B' if two neighbors have opposite signs and both are
    larger than SIGN_TOL * max |K| (per pathway). Returns a boolean array (True = calm B)."""
    m = np.max(np.abs(Kreal), axis=0)
    big = np.abs(Kreal) > SIGN_TOL * m
    # the points with |K| <= SIGN_TOL max |K| are skipped: the sign of the big points must change (a zero makes its
    # own grid neighbors small, so a test on the neighbors only would miss it)
    sg = np.where(big, np.sign(Kreal), 0.0)
    return (np.max(sg, axis=0) > 0) & (np.min(sg, axis=0) < 0)


def osc_label(Kz, z):
    """Kz: K at z = lambda + i Omega. Returns 'A', 'B' or 'boundary' as an int array: 0 A, 1 B, 2 boundary."""
    re = np.real(Kz)
    bound = np.abs(re) <= RE_TOL * np.abs(Kz)
    Kn = np.where(re < 0, -Kz, Kz)
    phi = np.angle(Kn)
    theta = np.arctan2(np.imag(z), np.real(z))
    lab = np.where(np.abs(phi) < np.pi / 2 - theta, 0, 1)
    return np.where(bound, 2, lab)


def transfer(A, Bz, Cz, svals):
    """K[s, out, in] = Cz (s I - A)^-1 Bz for the values in svals."""
    n = A.shape[0]
    I = np.eye(n)
    out = np.empty((len(svals), Cz.shape[0], Bz.shape[1]), complex)
    for i, s in enumerate(svals):
        out[i] = Cz @ np.linalg.solve(s * I - A, Bz)
    return out


def analyze_linear(A, Bz, Cz, r):
    """All labels for the pathways (out, in) of one linear system. Returns a dict of arrays."""
    lam = r * 10.0 ** REAL_X
    Kr = np.real(transfer(A, Bz, Cz, lam))                       # (2001, out, in)
    norm_c = np.linalg.norm(Cz, axis=1)[:, None]
    norm_b = np.linalg.norm(Bz, axis=0)[None, :]
    coupled = np.max(np.abs(Kr), axis=0) > COUPLE_TOL * norm_c * norm_b / r
    calm = calm_label(Kr)
    zs = np.array([k * r * (1 + 1j * q) for k in KAPPA for q in RATIO])
    Kz = transfer(A, Bz, Cz, zs).reshape(len(KAPPA), len(RATIO), Cz.shape[0], Bz.shape[1])
    lab = osc_label(Kz, zs.reshape(len(KAPPA), len(RATIO))[:, :, None, None])
    isB = lab == 1
    first = np.where(isB.any(axis=1), np.argmax(isB, axis=1), -1)  # (kappa, out, in)
    margin = np.where(first >= 0, RATIO[np.clip(first, 0, None)], np.inf)
    n_bound = np.sum(lab == 2, axis=(0, 1))
    return dict(coupled=coupled, calm_B=calm, margin=margin, n_boundary=n_bound, Kr=Kr)


# ---------------------------------------------------------------- K1a: synthetic kernels
def synthetic():
    out = {}
    a, b, g = 1 / 10.0, 1 / 0.05 + 1 / 10.0, 1.0
    cases = {
        "ecoli": (np.array([[-a, 0], [g, -b]]), np.array([[1.0], [0.0]]), np.array([[0.0, 1.0]]),
                  lambda s: g / ((s + a) * (s + b)), None),
        "nmp": (np.diag([-1.0, -3.0]), np.array([[1.0], [1.0]]), np.array([[1.0, -2.0]]),
                lambda s: (1 - s) / ((s + 1) * (s + 3)), 1.0),
        "osc": (np.array([[0.0, 1.0], [-1.0, -0.2]]), np.array([[0.0], [1.0]]), np.array([[1.0, 0.0]]),
                lambda s: 1 / (s * s + 0.2 * s + 1), None),
    }
    ok_all = True
    for name, (A, Bz, Cz, Kf, zero) in cases.items():
        r = float(np.exp(np.mean(np.log(np.abs(np.linalg.eigvals(A))))))
        res = analyze_linear(A, Bz, Cz, r)
        lam = r * 10.0 ** REAL_X
        Kc = Kf(lam)
        calm_ref = bool(np.any(np.sign(Kc[1:]) * np.sign(Kc[:-1]) < 0))
        zs = np.array([k * r * (1 + 1j * q) for k in KAPPA for q in RATIO]).reshape(len(KAPPA), len(RATIO))
        lab_ref = osc_label(Kf(zs), zs)
        Kz = transfer(A, Bz, Cz, zs.ravel()).reshape(len(KAPPA), len(RATIO))
        lab = osc_label(Kz, zs)
        ok = bool(res["calm_B"][0, 0]) == calm_ref and np.array_equal(lab, lab_ref)
        item = dict(calm_B=bool(res["calm_B"][0, 0]), calm_ref=calm_ref, labels_equal=bool(np.array_equal(lab, lab_ref)),
                    margin_kappa1=float(res["margin"][4, 0, 0]))
        if zero is not None:
            i = int(np.flatnonzero(np.sign(Kc[1:]) * np.sign(Kc[:-1]) < 0)[0])
            item["zero_found_between"] = [float(lam[i]), float(lam[i + 1])]
            ok = ok and lam[i] <= zero <= lam[i + 1]
        item["ok"] = bool(ok)
        ok_all = ok_all and ok
        out[name] = item
    out["verdict"] = "pass" if ok_all else "fail"
    return out


# ---------------------------------------------------------------- one model
def load_model(path):
    import roadrunner
    roadrunner.Logger.setLevel(roadrunner.Logger.LOG_ERROR)
    info = dict(id=path.stem)
    rr = roadrunner.RoadRunner(str(path))
    m = rr.model
    info["name"] = m.getModelName()
    all_ids = list(m.getFloatingSpeciesIds())
    ruled = set(rr.getAssignmentRuleIds())
    sidx = np.array([i for i, s in enumerate(all_ids) if s not in ruled], dtype=int)   # the state: no rule species
    ids = [all_ids[i] for i in sidx]
    info.update(n_float=len(ids), n_bound=m.getNumBoundarySpecies(), n_rxn=m.getNumReactions(),
                n_events=m.getNumEvents(), n_rate_rules=m.getNumRateRules(),
                n_algebraic=len(rr.getAlgebraicRuleIds()), n_rule_species=len(all_ids) - len(ids))
    if info["n_events"] or info["n_rate_rules"] or info["n_algebraic"]:
        return info, "rule1_events_or_rate_rules"
    if not 2 <= len(ids) <= N_MAX:
        return info, "rule1_size"
    # rule 2: the steady state
    rs = roadrunner.RoadRunner(str(path))
    rs.conservedMoietyAnalysis = True

    def ss_ok():
        x = np.array(rs.model.getFloatingSpeciesConcentrations())
        # concentration rates, the units of x (fix of 2026-12-10: the first run used getRatesOfChange(), the amount
        # rates, and accepted points that are not steady states in models with small volumes)
        res = np.max(np.abs(rs.model.getFloatingSpeciesConcentrationRates())) if len(x) else 0.0
        return res <= SS_TOL * max(1.0, float(np.max(np.abs(x)))), res
    try:
        rs.steadyState()
        good, res = ss_ok()
    except Exception:
        good, res = False, np.inf
    if not good:
        try:
            rs.reset(); rs.simulate(0, 1e4, 1000); rs.steadyState()
            good, res = ss_ok()
            info["ss_fallback"] = True
        except Exception:
            good = False
    if not good:
        return info, "rule2_steady_state"
    xs = dict(zip(rs.model.getFloatingSpeciesIds(), rs.model.getFloatingSpeciesConcentrations()))
    x = np.array([xs[i] for i in ids])
    info["ss_residual"] = float(res)
    if np.min(x) < -NEG_TOL:
        return info, "rule3_negative"
    # the Jacobian (central differences) on a model without moiety analysis
    setx = lambda xx: m.setFloatingSpeciesConcentrations(sidx, np.asarray(xx, float))
    setx(x)
    xb = np.array(m.getBoundarySpeciesConcentrations())
    f = lambda xx: (setx(xx), np.array(m.getFloatingSpeciesConcentrationRates())[sidx])[1]
    n = len(ids)
    J = np.zeros((n, n))
    for j in range(n):
        h = FD_STEP * max(abs(x[j]), 1e-9)
        xp, xm = x.copy(), x.copy(); xp[j] += h; xm[j] -= h
        J[:, j] = (f(xp) - f(xm)) / (2 * h)
    setx(x)
    all_b = list(m.getBoundarySpeciesIds())
    bidx = [j for j, s in enumerate(all_b) if s not in ruled]   # a boundary species set by a rule is not an input
    bnames, Bin = [all_b[j] for j in bidx], []
    for j in bidx:
        h = FD_STEP * max(abs(xb[j]), 1e-9)
        m.setBoundarySpeciesConcentrations(np.array([j]), np.array([xb[j] + h])); fp = f(x)
        m.setBoundarySpeciesConcentrations(np.array([j]), np.array([xb[j] - h])); fm = f(x)
        m.setBoundarySpeciesConcentrations(np.array([j]), np.array([xb[j]]))
        Bin.append((fp - fm) / (2 * h))
    setx(x)
    try:
        Jn = rr.getFullJacobian()
        jn = list(Jn.rownames)
        perm = [jn.index(i) for i in ids]
        Jrr = np.array(Jn)[np.ix_(perm, perm)]
        info["k1b_dev"] = float(np.max(np.abs(J - Jrr)) / max(np.max(np.abs(Jrr)), 1e-300))
    except Exception as e:                                       # K1b: a model without a roadrunner Jacobian
        info["k1b_dev"] = None
        info["k1b_error"] = str(e)[:120]
    # stoichiometry in concentration units and Q
    N = rr.getFullStoichiometryMatrix()
    Nn = np.array(N)
    rows = [list(N.rownames).index(i) for i in ids]
    vol = np.array(m.getCompartmentVolumes())
    vi = np.array([vol[m.getCompartmentIndexForFloatingSpecies(int(i))] for i in sidx])
    Nc = Nn[rows] / vi[:, None]
    U, sv, _ = np.linalg.svd(Nc, full_matrices=False)
    rank = int(np.sum(sv > RANK_TOL * (sv[0] if len(sv) else 0)))
    if rank == 0:
        return info, "rule4_no_dynamics"
    Q = U[:, :rank]
    A = Q.T @ J @ Q
    ev = np.linalg.eigvals(A)
    r = float(np.exp(np.mean(np.log(np.abs(ev)))))
    info.update(rank=rank, r=r, max_re=float(np.max(ev.real)), n_complex=int(np.sum(np.abs(ev.imag) > 1e-9 * np.abs(ev))))
    if not np.max(ev.real) < -STAB_TOL * r:
        return info, "rule4_unstable"
    fam = {}
    if Bin:
        BI = np.array(Bin).T                                       # (n, n_boundary)
        info["fam1_proj_residual"] = float(np.linalg.norm(BI - Q @ (Q.T @ BI)) / max(np.linalg.norm(BI), 1e-300))
        fam["I"] = (Q.T @ BI, bnames)
    fam["II"] = (Q.T @ Nc, list(N.colnames))
    # J, the raw input columns and more are returned for K1-m and K1-r (docs/K1m.md, docs/K1r.md). They do not
    # change any K1 result.
    return dict(info=info, A=A, Q=Q, fam=fam, ids=ids, r=r, J=J, BI=(np.array(Bin).T if Bin else None),
                bnames=bnames, rr=rr, sidx=sidx, Nc=Nc, bidx=bidx), "ok"


def check_points(A, Q, Bz, r, rng):
    """K1c and K1d on N_CHECK_V random (pathway, kappa, Omega/lambda) points of one family."""
    from scipy.integrate import quad
    out = []
    n_out, n_in = Q.shape[0], Bz.shape[1]
    for _ in range(N_CHECK_V):
        yo, ii = int(rng.integers(n_out)), int(rng.integers(n_in))
        lam = float(KAPPA[rng.integers(len(KAPPA))] * r)
        Om = float(RATIO[rng.integers(len(RATIO))] * lam)
        z = lam + 1j * Om
        c, b = Q[yo], Bz[:, ii]
        K = lambda s: c @ np.linalg.solve(s * np.eye(A.shape[0]) - A, b)
        Kz = K(z)
        if abs(Kz) == 0:
            continue
        sgn = -1.0 if np.real(Kz) < 0 else 1.0
        # K1c: frequency integral against the closed form, for H = 1 and one all-pass
        t0, eps = abs(z) * rng.uniform(0.1, 10), abs(z) * rng.uniform(0.05, 1)
        Hs = [lambda s: 1.0 + 0 * s, lambda s: (s * s - eps * s + t0 * t0) / (s * s + eps * s + t0 * t0)]
        S = lambda w: lam / (lam ** 2 + (w - Om) ** 2) + lam / (lam ** 2 + (w + Om) ** 2)
        errs = []
        for H in Hs:
            g = lambda w: np.real(K(1j * w) * H(1j * w)) * S(w) / np.pi
            pts = sorted({Om, t0, abs(z)})
            val = quad(g, 0, pts[-1] * 10, points=pts, limit=2000, epsabs=0, epsrel=1e-12)[0]
            val += quad(g, pts[-1] * 10, np.inf, limit=2000, epsabs=0, epsrel=1e-12)[0]
            ref = float(np.real(K(z) * H(z)))
            errs.append(abs(val - ref) / max(abs(ref), abs(np.real(Kz)) * 1e-3, 1e-300))
        lab = int(osc_label(np.array([Kz]), np.array([z]))[0])
        V1 = sgn * np.real(Kz)
        item = dict(k1c_err=float(max(errs)), label=lab)
        Kn = sgn * Kz
        if lab == 0:
            worst = -np.inf
            for _ in range(N_RANDOM_H):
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
            item["k1d_worst"] = worst
        elif lab == 1:
            if np.real(Kn / z) < 0:
                Hw = lambda e: (z - e) / (z + e)
            else:
                Hw = lambda e: (1 - e * z) / (1 + e * z)
            best = max((float(np.real(Kn * Hw(f * (abs(z) if np.real(Kn / z) < 0 else 1 / abs(z))))), f) for f in EPS_GRID)
            ok = False
            if best[0] > V1:
                e = best[1] * (abs(z) if np.real(Kn / z) < 0 else 1 / abs(z))
                for eta in ETA_GRID:
                    if float(np.real(Kn * (1 - eta) * Hw(e))) > V1:
                        ok = True; break
            item["k1d_ok"] = ok
        out.append(item)
    return out


def check_zeros(A, Q, Bz, r, coupled, calm, rng):
    """K1e on N_CHECK_Z random coupled pathways: the calm label against the real zeros of odd multiplicity."""
    from scipy.linalg import eigvals, matrix_balance
    idx = np.argwhere(coupled)
    out = []
    if len(idx) == 0:
        return out
    n = A.shape[0]
    Ab, T = matrix_balance(A, permute=False)                     # diagonal similarity: the zeros do not change
    for k in rng.choice(len(idx), size=min(N_CHECK_Z, len(idx)), replace=False):
        yo, ii = idx[k]
        b = np.linalg.solve(T, Bz[:, ii]); c = Q[yo] @ T
        b, c = b / np.linalg.norm(b), c / np.linalg.norm(c)
        M = np.block([[Ab, b[:, None]], [c[None, :], np.zeros((1, 1))]])
        Nm = np.zeros((n + 1, n + 1)); Nm[:n, :n] = np.eye(n)
        zz = eigvals(M, Nm)
        zz = zz[np.isfinite(zz)]
        cand = np.real(zz[(np.abs(np.imag(zz)) <= 1e-8 * np.abs(zz)) & (np.real(zz) > 1e-4 * r)
                          & (np.real(zz) < 1e4 * r)])
        Kf = lambda s: float(np.real(c @ np.linalg.solve(s * np.eye(n) - Ab, b)))
        # the pencil is not accurate in stiff models: a candidate counts if K changes sign within +-10 % of it
        # (with both values above SIGN_TOL of the largest |K| on the grid, as in the calm test)
        kmax = max(abs(Kf(r * 10.0 ** x)) for x in REAL_X[::20])
        conf = []
        for z in cand:
            lo, hi = Kf(0.9 * z), Kf(1.1 * z)
            if lo * hi < 0 and min(abs(lo), abs(hi)) > SIGN_TOL * kmax:
                conf.append(float(z))
        out.append(dict(calm_B=bool(calm[yo, ii]), odd_zero=bool(conf), zeros=conf[:5]))
    return out


def run_model(path, seed):
    t0 = time.time()
    try:
        res, status = load_model(path)
    except Exception as e:
        return dict(id=path.stem, status="rule1_load", error=str(e)[:200])
    if status != "ok":
        res["status"] = status
        return res
    info = res["info"]
    info["status"] = "ok"
    rng = np.random.default_rng([4201, seed])
    for fam, (Bz, names) in res["fam"].items():
        if Bz.shape[1] == 0:
            continue
        a = analyze_linear(res["A"], Bz, res["Q"], res["r"])
        cp = a["coupled"]
        o, i = np.nonzero(cp)
        info[f"fam{fam}"] = dict(
            inputs=names, outputs=res["ids"], out=o.tolist(), inp=i.tolist(),
            calm_B=a["calm_B"][o, i].astype(int).tolist(),
            margin=[[None if not np.isfinite(v) else float(v) for v in a["margin"][:, oo, ii]] for oo, ii in zip(o, i)],
            n_boundary=a["n_boundary"][o, i].astype(int).tolist())
        if len(o):
            info[f"fam{fam}"]["checks_v"] = check_points(res["A"], res["Q"], Bz, res["r"], rng)
            info[f"fam{fam}"]["checks_z"] = check_zeros(res["A"], res["Q"], Bz, res["r"], cp, a["calm_B"], rng)
    info["sec"] = time.time() - t0
    return info


# ---------------------------------------------------------------- the runner interface (cluster/run_cluster.py)
def tasks(smoke=False):
    # the list and the seeds come from the fixed manifest (the seed of a model is its index in the sorted list)
    man = ROOT / "cluster" / "data" / "biomodels_curated_manifest.tsv"
    ids = sorted(line.split("\t")[0] for line in man.read_text().splitlines()[1:] if line.strip())   # line 1: header
    files = [DATA / f"{i}.xml" for i in ids]
    missing = [f.name for f in files if not f.exists()]
    if missing:
        raise SystemExit(f"{len(missing)} models missing in {DATA} (first: {missing[0]}): "
                         "run python cluster/fetch_biomodels.py first")
    if smoke:
        files = files[:5]
    out = [dict(job="k1", name="k1_synthetic", kind="synthetic", cost=5)]
    for j, f in enumerate(files):
        out.append(dict(job="k1", name=f"k1_{f.stem}", kind="model", file=f.name, seed=j, cost=60))
    return out


def run_task(t):
    if t["kind"] == "synthetic":
        return synthetic()
    return run_model(DATA / t["file"], t["seed"])


# ---------------------------------------------------------------- verdicts and tables
def analyze(out_dir):
    out_dir = pathlib.Path(out_dir)
    recs = {f.stem: json.loads(f.read_text())["result"] for f in (out_dir / "k1").glob("*.json")}
    res = {"K1a": recs.get("k1_synthetic", {}).get("verdict")}
    models = [v for k, v in recs.items() if k != "k1_synthetic"]
    status = {}
    for m in models:
        status[m["status"]] = status.get(m["status"], 0) + 1
    ok = [m for m in models if m["status"] == "ok"]
    dev = [m["k1b_dev"] if m["k1b_dev"] is not None else np.inf for m in ok]
    res["K1b"] = dict(n=len(dev), n_ok=sum(d <= 1e-4 for d in dev),
                      verdict="pass" if dev and sum(d <= 1e-4 for d in dev) >= 0.95 * len(dev) else "fail")
    cv = [c for m in ok for f in ("famI", "famII") if f in m for c in m[f].get("checks_v", [])]
    res["K1c"] = dict(n=len(cv), max_err=max((c["k1c_err"] for c in cv), default=None),
                      verdict="pass" if cv and max(c["k1c_err"] for c in cv) <= 1e-6 else "fail")
    cd = [c for c in cv if "k1d_ok" in c]
    res["K1d"] = dict(n=len(cd), n_A=sum(c["label"] == 0 for c in cd), n_B=sum(c["label"] == 1 for c in cd),
                      n_fail=sum(not c["k1d_ok"] for c in cd), verdict="pass" if cd and all(c["k1d_ok"] for c in cd) else "fail")
    cz = [c for m in ok for f in ("famI", "famII") if f in m for c in m[f].get("checks_z", [])]
    agree = sum(c["calm_B"] == c["odd_zero"] for c in cz)
    res["K1e"] = dict(n=len(cz), agree=agree, verdict="pass" if cz and agree >= 0.99 * len(cz) else "fail")
    res["D1"] = dict(models=len(models), status=status)
    for fam in ("famI", "famII"):
        P = [(m, k) for m in ok if fam in m for k in range(len(m[fam]["out"]))]
        if not P:
            continue
        calm = np.array([m[fam]["calm_B"][k] for m, k in P])
        m1 = np.array([np.inf if m[fam]["margin"][k][4] is None else m[fam]["margin"][k][4] for m, k in P])
        res[f"D1_{fam}"] = dict(pathways=len(P), models=len({m["id"] for m, _ in P}))
        res[f"D2_{fam}"] = dict(frac_calm_B=float(calm.mean()), n_calm_B=int(calm.sum()),
                                models_with_calm_B=len({m["id"] for (m, k), c in zip(P, calm) if c}))
        fin = m1[np.isfinite(m1)]
        res[f"D3_{fam}"] = dict(frac_margin_below_1=float(np.mean(m1 < 1)),
                                margin_quartiles=np.percentile(fin, [25, 50, 75]).tolist() if len(fin) else None,
                                frac_no_B_up_to_100=float(np.mean(~np.isfinite(m1))))
    D4 = []
    for m in ok:
        f = m.get("famI")
        if not f:
            continue
        for k, c in enumerate(f["calm_B"]):
            if c:
                D4.append(dict(model=m["id"], name=m["name"], input=f["inputs"][f["inp"][k]],
                               output=f["outputs"][f["out"][k]], margin_k1=f["margin"][k][4]))
    res["D4"] = D4
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--analyze")
    a = ap.parse_args()
    if a.smoke:
        t0 = time.time()
        for t in tasks(smoke=True):
            r = run_task(t)
            s = json.dumps(r)
            print(t["name"], s[:600], "...", f"({len(s)} chars)")
        print(f"smoke done in {time.time() - t0:.1f} s")
    elif a.analyze:
        sys.path.insert(0, str(HERE))
        from common import save_json
        res = analyze(a.analyze)
        save_json("e42_k1_biomodels.json", res)
        print(json.dumps({k: v for k, v in res.items() if k != "D4"}, indent=1))
        print("D4 rows:", len(res["D4"]))


if __name__ == "__main__":
    main()
