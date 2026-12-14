"""K1-o (docs/K1o.md): the curated models that K1 calls "unstable". Which of them oscillate, and the calm test for the
mean response of an oscillator.

1. Classification. A long roadrunner simulation from the initial state of the model: "limit_cycle" (a closed orbit,
   checked), "other_steady" (it goes to a stable point), "diverges", or "other".
2. For a limit cycle with period P: the linearization along the cycle is a periodic system dp/dt = A(t) p + B(t) u.
   The input does not know the phase of the cycle, so the phase is uniform and independent of the input. Then the
   covariance of the output with the input depends only on the mean kernel Kbar(t) = mean over the phase of the
   response to an impulse. Its Laplace transform at real lambda > 0 is

       H0(lambda) = mean over one period of C p(t),   p periodic,   dp/dt = (A(t) - lambda) p + B(t).

   (The input e^{lambda t} gives the state e^{lambda t} p(t).) The calm test of K1n is applied to H0 on the grid.

The periodic solution: N steps of length h = P/N. In each step A and B are held at the midpoint, the step map is
exact for the homogeneous part (expm), and the input term uses I0 = int_0^h e^{Av} dv and I1 = int_0^h v e^{Av} dv:
int_0^h e^{-lambda v} e^{Av} dv B ~ (I0 - lambda I1) B. Then p(0) = (I - e^{-lambda P} M)^{-1} q(P), with M the
monodromy matrix and q the solution from q(0) = 0.

    python experiments/e61_k1o.py --synthetic   # the checks K1o-s only
    python experiments/e61_k1o.py               # all models, then the verdicts
    python experiments/e61_k1o.py --analyze
"""
import argparse
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e42_k1_biomodels as e42  # noqa: E402
import e43_k1_noise_floor as e43  # noqa: E402
import e60_k1e as e60  # noqa: E402

DATA = ROOT / "cluster" / "data" / "biomodels_curated"
K1 = ROOT / "cluster_out_k" / "k1"
K1N = ROOT / "cluster_out_k" / "k1n"
OUT = ROOT / "cluster_out_k" / "k1o"
SEED, N_BOOT = 20261214, 2000
WORKERS, TIME_LIMIT, N_MAX_O = 2, 3600.0, 100
X_GRID = np.linspace(-2.0, 1.0, 61)            # lambda = (2 pi / P) 10^x
N_STEPS = 1600
CHUNKS, PTS = 3, 20001
CLOSE_TOL, STEADY_TOL, PERIOD_TOL = 1e-4, 1e-6, 1e-2


# ---------------------------------------------------------------- the mean kernel of a periodic system
def step_maps(A, h):
    """expm(A h), I0, I1 for one step (A held constant)."""
    from scipy.linalg import expm
    n = A.shape[0]
    Z = np.zeros((3 * n, 3 * n))
    Z[:n, :n] = A * h
    Z[:n, n:2 * n] = np.eye(n) * h
    Z[n:2 * n, 2 * n:] = np.eye(n) * h
    E = expm(Z)
    # E[0,1] = int_0^1 e^{A h (1-s)} h ds = I0,  E[0,2] = int_0^1 e^{A h (1-s)} s h^2 ds = h I0 - I1
    Phi, I0, E2 = E[:n, :n], E[:n, n:2 * n], E[:n, 2 * n:]
    I1 = h * I0 - E2
    return Phi, I0, I1


def h0(Amid, Bmid, C, P, lams):
    """Amid: (N, n, n), Bmid: (N, n, m) at the step midpoints, C: (k, n). Returns H0 with shape (L, k, m)."""
    N, n, m = Amid.shape[0], Amid.shape[1], Bmid.shape[2]
    h = P / N
    L = len(lams)
    lam = np.asarray(lams, float)
    dec = np.exp(-lam * h)
    maps = []
    M = np.eye(n)
    q = np.zeros((L, n, m))
    for k in range(N):
        Phi, I0, I1 = step_maps(Amid[k], h)
        G0, G1 = I0 @ Bmid[k], I1 @ Bmid[k]
        maps.append((Phi, G0, G1))
        q = dec[:, None, None] * np.einsum("ij,ljm->lim", Phi, q) + G0[None] - lam[:, None, None] * G1[None]
        M = Phi @ M
    p = np.stack([np.linalg.solve(np.eye(n) - np.exp(-l * P) * M, q[i]) for i, l in enumerate(lam)])
    acc = np.zeros_like(p)
    for k in range(N):
        Phi, G0, G1 = maps[k]
        acc += 0.5 * p
        p = dec[:, None, None] * np.einsum("ij,ljm->lim", Phi, p) + G0[None] - lam[:, None, None] * G1[None]
        acc += 0.5 * p
    return np.einsum("kn,lnm->lkm", C, acc / N)


def h0_cached(Amid, Bmid, C, P, lams):
    """h0 without storing the step maps when they are large (recomputes them in the second pass)."""
    N, n = Amid.shape[0], Amid.shape[1]
    if N * n * n * 3 * 8 < 4e8:
        return h0(Amid, Bmid, C, P, lams)
    h = P / N
    lam = np.asarray(lams, float)
    dec = np.exp(-lam * h)
    m = Bmid.shape[2]
    M = np.eye(n)
    q = np.zeros((len(lam), n, m))
    for k in range(N):
        Phi, I0, I1 = step_maps(Amid[k], h)
        q = dec[:, None, None] * np.einsum("ij,ljm->lim", Phi, q) + (I0 @ Bmid[k])[None] - lam[:, None, None] * (I1 @ Bmid[k])[None]
        M = Phi @ M
    p = np.stack([np.linalg.solve(np.eye(n) - np.exp(-l * P) * M, q[i]) for i, l in enumerate(lam)])
    acc = np.zeros_like(p)
    for k in range(N):
        Phi, I0, I1 = step_maps(Amid[k], h)
        acc += 0.5 * p
        p = dec[:, None, None] * np.einsum("ij,ljm->lim", Phi, p) + (I0 @ Bmid[k])[None] - lam[:, None, None] * (I1 @ Bmid[k])[None]
        acc += 0.5 * p
    return np.einsum("kn,lnm->lkm", C, acc / N)


# ---------------------------------------------------------------- K1o-s: synthetic systems with a known H0
def synthetic():
    out = {}
    # (a) the Stuart-Landau oscillator, input on x, output x: H0 = 1/2 [(s+2)/((s+2)^2+w^2) + s/(s^2+w^2)]
    w = 2 * np.pi
    P = 1.0
    N = N_STEPS
    t = (np.arange(N) + 0.5) * P / N
    x, y = np.cos(w * t), np.sin(w * t)
    A = np.stack([np.array([[1 - 3 * a * a - b * b, -w - 2 * a * b], [w - 2 * a * b, 1 - a * a - 3 * b * b]])
                  for a, b in zip(x, y)])
    B = np.tile(np.array([[1.0], [0.0]]), (N, 1, 1))
    lams = (2 * np.pi / P) * 10.0 ** X_GRID
    H = h0(A, B, np.array([[1.0, 0.0]]), P, lams)[:, 0, 0]
    ref = 0.5 * ((lams + 2) / ((lams + 2) ** 2 + w * w) + lams / (lams ** 2 + w * w))
    err_a = float(np.max(np.abs(H - ref) / np.abs(ref)))
    out["stuart_landau"] = dict(max_rel_err=err_a, ok=bool(err_a <= 1e-3))
    # (b) constant A, periodic B: H0 = 1/(s+1) - 2/(s+3), a zero at s = 1 (calm B)
    A2 = np.tile(np.diag([-1.0, -3.0]), (N, 1, 1))
    B2 = np.stack([np.array([[1 + 0.8 * np.cos(w * s)], [1 + 0.8 * np.sin(w * s)]]) for s in t])
    H2 = h0(A2, B2, np.array([[1.0, -2.0]]), P, lams)[:, 0, 0]
    ref2 = 1 / (lams + 1) - 2 / (lams + 3)
    err_b = float(np.max(np.abs(H2 - ref2) / np.maximum(np.abs(ref2), 1e-3 * np.max(np.abs(ref2)))))
    sg = np.sign(H2)
    i = int(np.flatnonzero(sg[1:] * sg[:-1] < 0)[0]) if np.any(sg[1:] * sg[:-1] < 0) else -1
    calm_b = i >= 0 and lams[i] <= 1.0 <= lams[i + 1]
    out["periodic_input"] = dict(max_rel_err=err_b, sign_change_at_1=bool(calm_b), ok=bool(err_b <= 1e-3 and calm_b))
    out["verdict"] = "pass" if all(v["ok"] for v in out.values() if isinstance(v, dict)) else "fail"
    return out


def lti_check(ids):
    """K1o-s, part (c): on K1n models with a stable steady state, the orbit is the steady state itself (any P). Then
    H0 must equal K of K1 at the same lambda."""
    rows = []
    for mid in ids:
        sbml = (DATA / f"{mid}.xml").read_text(encoding="utf-8")
        d, st = e60.load_model(sbml, 1e-6)
        if st != "ok" or "I" not in d["fam"] and "II" not in d["fam"]:
            rows.append(dict(id=mid, ok=True, note=f"status {st}, no family"))
            continue
        fam = "I" if "I" in d["fam"] else "II"
        Bz = d["fam"][fam][0][:, :8]
        A, Q, r = d["A"], d["Q"], d["r"]
        P = 2 * np.pi / r
        lams = r * 10.0 ** X_GRID
        N = N_STEPS
        H = h0(np.tile(A, (N, 1, 1)), np.tile(Bz, (N, 1, 1)), Q, P, lams)
        K = np.stack([Q @ np.linalg.solve(l * np.eye(A.shape[0]) - A, Bz) for l in lams])
        big = np.abs(K) > 1e-6 * np.max(np.abs(K))
        err = float(np.max(np.abs(H - K)[big] / np.abs(K)[big])) if big.any() else 0.0
        rows.append(dict(id=mid, ok=bool(err <= 1e-3), max_rel_err=err))
    return dict(rows=rows, verdict="pass" if all(r["ok"] for r in rows) else "fail")


# ---------------------------------------------------------------- one model
def classify(sbml, ids, P0):
    """Returns (status, info, orbit start state or None, period or None). The start state is a simulated state at an
    upward crossing (not an interpolated one), and the orbit from it closes within CLOSE_TOL after one period."""
    import roadrunner
    roadrunner.Logger.setLevel(roadrunner.Logger.LOG_ERROR)
    rr = roadrunner.RoadRunner(sbml)
    rr.timeCourseSelections = ["time"] + [f"[{s}]" for s in ids]
    rr.integrator.relative_tolerance = 1e-9
    rr.integrator.absolute_tolerance = 1e-12
    rr.integrator.max_steps = 10 ** 6
    info = dict(P0=P0)
    T = 200 * P0
    t0 = 0.0
    seen = None
    for c in range(CHUNKS):
        try:
            res = np.array(rr.simulate(t0, t0 + T, PTS))
        except Exception as e:
            return "sim_error", dict(info, error=str(e)[:200], chunk=c), None, None
        t0 += T
        X = res[:, 1:]
        if not np.all(np.isfinite(X)) or np.max(np.abs(X)) > 1e12 * (1 + np.max(np.abs(X[0]))):
            return "diverges", dict(info, chunk=c), None, None
        H = X[PTS // 2:]
        tt = res[PTS // 2:, 0]
        scale = np.max(np.abs(H), axis=0) + 1e-12 * max(float(np.max(np.abs(H))), 1e-300)
        rng_rel = (np.max(H, axis=0) - np.min(H, axis=0)) / scale
        if np.all(rng_rel <= STEADY_TOL):
            return "other_steady", dict(info, chunk=c), None, None
        v = int(np.argmax(rng_rel))
        mid = 0.5 * (np.max(H[:, v]) + np.min(H[:, v]))
        z = H[:, v] - mid
        up = np.flatnonzero((z[:-1] < 0) & (z[1:] >= 0))
        if len(up) < 6:
            continue
        tc = tt[up] - z[up] * (tt[up + 1] - tt[up]) / (z[up + 1] - z[up])
        per = np.diff(tc)[-5:]
        if (np.max(per) - np.min(per)) / np.mean(per) > PERIOD_TOL:
            continue
        Pc = float(np.mean(per))
        xend = X[-1].copy()
        # the next upward crossing after the end of the chunk, at a fine resolution
        try:
            r2 = orbit(sbml, ids, xend, 3 * Pc, PTS, full=True)
        except Exception as e:
            return "sim_error", dict(info, error=str(e)[:200], chunk=c), None, None
        z2 = r2[:, 1 + v] - mid
        u2 = np.flatnonzero((z2[:-1] < 0) & (z2[1:] >= 0))
        if len(u2) < 2:
            continue
        cross = [r2[i, 0] - z2[i] * (r2[i + 1, 0] - r2[i, 0]) / (z2[i + 1] - z2[i]) for i in u2[:2]]
        P = cross[1] - cross[0]
        xa = orbit(sbml, ids, xend, cross[0], 2)[-1]          # a simulated state at the crossing
        Xo = orbit(sbml, ids, xa, P, 2)
        close = float(np.max(np.abs(Xo[-1] - Xo[0])) / max(float(np.max(np.abs(r2[:, 1:]))), 1e-300))
        seen = dict(chunk=c, var=v, P=P, closure_try=close)
        if close <= CLOSE_TOL:
            return "candidate", dict(info, **seen), xa, P
        rr.reset()                                             # go on from the end of the chunk
        all_ids = list(rr.model.getFloatingSpeciesIds())
        rr.model.setFloatingSpeciesConcentrations(np.array([all_ids.index(s) for s in ids]), xend)
    if seen is not None:
        return "other_not_closed", dict(info, **seen), None, None
    return "other", dict(info, chunks=CHUNKS), None, None


def orbit(sbml, ids, xstart, P, npts, full=False):
    """The orbit from xstart over the time P, npts points (the last one is at time P). full=True keeps the time."""
    import roadrunner
    rr = roadrunner.RoadRunner(sbml)
    m = rr.model
    all_ids = list(m.getFloatingSpeciesIds())
    m.setFloatingSpeciesConcentrations(np.array([all_ids.index(s) for s in ids]), np.asarray(xstart, float))
    rr.timeCourseSelections = ["time"] + [f"[{s}]" for s in ids]
    rr.integrator.relative_tolerance = 1e-10
    rr.integrator.absolute_tolerance = 1e-14
    rr.integrator.max_steps = 10 ** 6
    res = np.array(rr.simulate(0, P, npts))
    return res if full else res[:, 1:]


def jac_at(d, x, step):
    f = d["f"]
    n = len(x)
    J = np.zeros((n, n))
    for j in range(n):
        h = step * max(abs(x[j]), 1e-9)
        xp, xm = x.copy(), x.copy(); xp[j] += h; xm[j] -= h
        J[:, j] = (f(xp) - f(xm)) / (2 * h)
    m, xb = d["m"], d["xb"]
    Bin = []
    for j in d["bidx"]:
        hb = step * max(abs(xb[j]), 1e-9)
        m.setBoundarySpeciesConcentrations(np.array([j]), np.array([xb[j] + hb])); fp = f(x)
        m.setBoundarySpeciesConcentrations(np.array([j]), np.array([xb[j] - hb])); fm = f(x)
        m.setBoundarySpeciesConcentrations(np.array([j]), np.array([xb[j]]))
        Bin.append((fp - fm) / (2 * hb))
    return J, (np.array(Bin).T if Bin else np.zeros((n, 0)))


def kernels(d, X, P, nsteps, step):
    """H0 for families I and II with nsteps steps; X has 4 N_STEPS + 1 orbit points."""
    stride = (X.shape[0] - 1) // nsteps
    Q = d["Q"]
    mids = [X[k * stride + stride // 2] for k in range(nsteps)]
    JB = [jac_at(d, x, step) for x in mids]
    A = np.stack([Q.T @ J @ Q for J, _ in JB])
    lams = (2 * np.pi / P) * 10.0 ** X_GRID
    out, bn = {}, {}
    if JB[0][1].shape[1]:
        BI = np.stack([Q.T @ B for _, B in JB])
        out["I"] = h0_cached(A, BI, Q, P, lams)
        bn["I"] = np.linalg.norm(BI.mean(axis=0), axis=0)          # the input norm of the coupling test: the mean B
    if "II" in d["fam"]:
        B2 = d["fam"]["II"][0]
        out["II"] = h0_cached(A, np.tile(B2, (nsteps, 1, 1)), Q, P, lams)
        bn["II"] = np.linalg.norm(B2, axis=0)
    return out, A, bn


def labels(Ka, Kb, Kc, Q, Bnorm, r):
    """The K1n labels (e43.labels_block) for H0 on the K1-o grid."""
    Kr = np.real(Ka)
    spread = np.maximum(np.abs(Kr - np.real(Kb)), np.abs(Kr - np.real(Kc)))
    kmax = np.max(np.abs(Kr), axis=0)
    coupled = kmax > e42.COUPLE_TOL * np.linalg.norm(Q, axis=1)[:, None] * Bnorm[None, :] / r
    big = np.abs(Kr) > e42.SIGN_TOL * kmax
    out = dict(coupled=coupled)
    for F in e43.FACTORS:
        res = big & (np.abs(Kr) > F * spread)
        sg = np.where(res, np.sign(Kr), 0.0)
        out[f"calm_{F:g}"] = (np.max(sg, axis=0) > 0) & (np.min(sg, axis=0) < 0)
        out[f"noise_{F:g}"] = ~np.any(res, axis=0)
    return out


def run_model(path):
    t0 = time.time()
    sbml = path.read_text(encoding="utf-8")
    out = dict(id=path.stem)
    d, st = e60.load_model(sbml, 1e-6, keep_unstable=True)
    if st != "unstable":
        out["status"] = "load_" + str(st)
        return out
    ev = d["ev"]
    k = int(np.argmax(ev.real))
    lead = ev[k]
    P0 = 2 * np.pi / abs(lead.imag) if abs(lead.imag) > 1e-9 * abs(lead) else 1.0 / max(lead.real, 1e-9 * d["r"], 1e-300)
    out.update(n=len(d["x"]), rank=d["Q"].shape[1], lead_re=float(lead.real), lead_im=float(lead.imag))
    status, info, xs, P = classify(sbml, d["ids"], P0)
    out.update(info)
    if status != "candidate":
        out["status"] = status
        return out
    X = orbit(sbml, d["ids"], xs, P, 4 * N_STEPS + 1)
    sc = np.max(np.abs(X))
    close = float(np.max(np.abs(X[-1] - X[0])) / sc)
    amp = float(np.max(np.max(X, axis=0) - np.min(X, axis=0)) / sc)
    out.update(closure=close, amplitude=amp, P=P)
    if close > CLOSE_TOL or amp < 1e-6:
        out["status"] = "other_not_closed"
        return out
    out["status"] = "limit_cycle"
    if np.min(X) < -e42.NEG_TOL * sc:
        out["status"] = "limit_cycle_negative"
        return out
    if d["Q"].shape[1] > N_MAX_O:
        out["status"] = "limit_cycle_too_big"
        return out
    Ka, A, bn = kernels(d, X, P, N_STEPS, 1e-6)
    ev_mean = np.linalg.eigvals(A.mean(axis=0))
    Kb, _, _ = kernels(d, X, P, 2 * N_STEPS, 1e-6)
    Kc, _, _ = kernels(d, X, P, N_STEPS, 1e-5)
    r = 2 * np.pi / P
    out["mean_A_max_re"] = float(np.max(ev_mean.real))
    for fam in Ka:
        if fam not in Kb or fam not in Kc:
            continue
        L = labels(Ka[fam], Kb[fam], Kc[fam], d["Q"], bn[fam], r)
        o, i = np.nonzero(L["coupled"])
        dd = dict(out=o.tolist(), inp=i.tolist())
        for F in e43.FACTORS:
            dd[f"calm_{F:g}"] = L[f"calm_{F:g}"][o, i].astype(int).tolist()
            dd[f"noise_{F:g}"] = L[f"noise_{F:g}"][o, i].astype(int).tolist()
        out[f"fam{fam}"] = dd
    out["sec"] = time.time() - t0
    return out


def _child(path, q):
    try:
        r = run_model(pathlib.Path(path))
    except Exception as e:
        r = dict(id=pathlib.Path(path).stem, status="error", error=f"{type(e).__name__}: {str(e)[:200]}")
    q.put(r)


def k1_unstable_ids():
    ids = []
    for p in sorted(K1.glob("k1_BIOMD*.json")):
        d = json.loads(p.read_text())
        r = d.get("result", d)
        if r.get("status") == "rule4_unstable":
            ids.append(r["id"])
    return ids


# ---------------------------------------------------------------- the verdicts
def famII_lc():
    """Family II counts of the "limit_cycle" models (e59.famII_counts reads only the status "ok")."""
    n = nz = b = mods = 0
    for p in sorted(OUT.glob("k1o_BIOMD*.json")):
        r = json.loads(p.read_text())["result"]
        f2 = r.get("famII") if r.get("status") == "limit_cycle" else None
        if f2:
            mods += 1
            noise = np.array(f2["noise_10"], bool)
            n += len(noise); nz += int(noise.sum()); b += int((np.array(f2["calm_10"], bool) & ~noise).sum())
    return dict(models=mods, pathways=n, noise=nz, frac_calm_B=b / max(n - nz, 1))


def analyze():
    from e59_k1x import pooled, per_model as per_model_k1n
    syn = json.loads((OUT / "k1o_synthetic.json").read_text())
    res = dict(K1o_s=syn["verdict"])
    st, fo = {}, {}
    for p in sorted(OUT.glob("k1o_BIOMD*.json")):
        r = json.loads(p.read_text())["result"]
        st[r.get("status")] = st.get(r.get("status"), 0) + 1
        fi = r.get("famI") if r.get("status") == "limit_cycle" else None
        if fi:
            noise = np.array(fi["noise_10"], bool)
            calm = np.array(fi["calm_10"], bool)
            fo[r["id"]] = (int((~noise).sum()), int((calm & ~noise).sum()), len(noise))
    fo = {k: v for k, v in fo.items() if v[0] > 0}
    res["K1o_1"] = dict(status=st, famI_models=len(fo), famI_pathways=sum(v[2] for v in fo.values()),
                        famI_resolved=sum(v[0] for v in fo.values()), famII=famII_lc())
    _, fn = per_model_k1n(K1N, "k1n_BIOMD")
    fn = {k: v for k, v in fn.items() if v[0] > 0}
    po, pn = pooled(fo, list(fo)), pooled(fn, list(fn))
    if len(fo) >= 2:
        rng = np.random.default_rng(SEED)
        ko, kn = np.array(list(fo)), np.array(list(fn))
        dd = [pooled(fo, rng.choice(ko, len(ko))) - pooled(fn, rng.choice(kn, len(kn))) for _ in range(N_BOOT)]
        lo, hi = np.nanquantile(dd, [0.025, 0.975])
        verdict = "higher" if lo > 0 else ("lower" if hi < 0 else "no difference")
    else:
        lo = hi = np.nan
        verdict = "too few models"
    res["K1o_2"] = dict(frac_K1o=po, frac_K1n=pn, d=po - pn, ci=[float(lo), float(hi)], models_K1o=len(fo),
                        models_K1n=len(fn), verdict=verdict)
    if res["K1o_s"] != "pass":
        res["note"] = "K1o-s failed: K1o-1 and K1o-2 are invalid"
    (ROOT / "results" / "e61_k1o.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analyze", action="store_true")
    ap.add_argument("--synthetic", action="store_true")
    ap.add_argument("--smoke", nargs="*")
    a = ap.parse_args()
    if a.analyze:
        return analyze()
    if a.synthetic or a.smoke is not None:
        print(json.dumps(synthetic(), indent=1))
        rng = np.random.default_rng(SEED)
        okids = e60.k1n_ok_ids()
        print(json.dumps(lti_check(sorted(rng.choice(okids, 5, replace=False).tolist())), indent=1))
        for mid in a.smoke or []:
            r = run_model(DATA / f"{mid}.xml")
            print(mid, {k: v for k, v in r.items() if not k.startswith("fam")}, flush=True)
        return
    OUT.mkdir(parents=True, exist_ok=True)
    syn = synthetic()
    rng = np.random.default_rng(SEED)
    okids = e60.k1n_ok_ids()
    syn["lti"] = lti_check(sorted(rng.choice(okids, 5, replace=False).tolist()))
    syn["verdict"] = "pass" if syn["verdict"] == "pass" and syn["lti"]["verdict"] == "pass" else "fail"
    (OUT / "k1o_synthetic.json").write_text(json.dumps(syn, default=float))
    print("K1o-s", syn["verdict"], flush=True)
    e60.run_all([DATA / f"{i}.xml" for i in k1_unstable_ids()], OUT, "k1o_", workers=WORKERS, limit=TIME_LIMIT,
                target=_child)
    analyze()


if __name__ == "__main__":
    main()
