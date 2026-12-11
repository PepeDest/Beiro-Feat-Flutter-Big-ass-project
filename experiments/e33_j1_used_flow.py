"""Niche J, step J1 (docs/J.md): the used flow U = min over interventions on the sensor channel, with V(H) >= V(1), of
l(H) - l(0), where l is the learning rate of the agent about h. Classes A (complex H), Z (real H in [0, 1]) and
C (causal H = p / (1 + i w theta)). Rules J1a-J1i and the expectations are in docs/J.md (fixed before this run).

    python experiments/e33_j1_used_flow.py            # the full run (4 workers)
    python experiments/e33_j1_used_flow.py --smoke    # 6 systems, for the code only
"""
import json, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.linalg import solve_continuous_lyapunov
from scipy.optimize import minimize
from scipy.stats import spearmanr
from common import RES, save_json
import e31_h_energy as e31

KNOTS, K_LO, K_HI = 64, 1e-4, 1e4
N_STARTS, MAX_IT = 8, 500
GRID = dict(n=28_000, lo=1e-6, hi=1e9)       # docs/J.md: change after the smoke test
P_GRID = np.linspace(0.0, 1.0, 51)
TH_GRID = np.concatenate([[0.0], np.geomspace(1e-3, 1e3, 61)])


# ---------------------------------------------------------------- the linear functionals of H (docs/J.md, J1)
class Spec:
    """All quantities of l(H) are linear in Delta = H - 1. Precomputed on the frequency grid of niche H."""

    def __init__(self, sy, grid):
        B, D, S, X, s, h, T = sy["B"], sy["D"], sy["S"], sy["X"], sy["s"], sy["h"], sy["T"]
        self.Bxx = B[np.ix_(X, X)]
        inp = -B[X, h]
        i0 = X.index(s)
        self.bs = np.zeros(len(X)); self.bs[i0] = inp[i0]
        self.bp = inp.copy(); self.bp[i0] = 0.0
        self.iT = X.index(T)
        w = grid.w
        G = np.linalg.inv(1j * w[:, None, None] * np.eye(len(X))[None] + self.Bxx[None])
        self.u = G @ self.bs                                  # (N, dx)
        self.v = G @ self.bp
        self.wq = grid.q / (2 * np.pi) * 2 * D[h, h] / (B[h, h] ** 2 + w ** 2)   # weight x S_h, (1/pi) int_0^inf
        self.S1 = S[np.ix_(X, X)].copy()
        self.c1 = S[X, h].copy()
        self.Shh = S[h, h]
        self.w = w

    def functionals(self, Delta):
        """(R, dc, dk) for Delta (N,) or (N, m): Sigma_X = S1 + R + R^T, c = c1 + dc, kappa = Shh + dk."""
        wq = self.wq if Delta.ndim == 1 else self.wq[:, None]
        R = np.real(np.einsum("n...,ni,nj->...ij", wq * Delta, self.u, np.conj(self.v)))
        dc = np.real(np.einsum("n...,ni->...i", wq * Delta, self.u))
        dk = np.real(np.sum(wq * Delta, axis=0))
        return R, dc, dk

    def learning(self, R, dc, dk):
        """l = c^T A^-1 c' / Var(h), and the parts needed for the gradient. Vectorised over a leading axis."""
        Sig = self.S1 + R + np.swapaxes(R, -1, -2)
        c = self.c1 + dc
        kap = self.Shh + dk
        cp = -(c @ self.Bxx.T) + self.bs * np.asarray(kap)[..., None] + self.bp * self.Shh
        A = Sig - c[..., :, None] * c[..., None, :] / self.Shh
        a = np.linalg.solve(A, c[..., None])[..., 0]
        b = np.linalg.solve(A, cp[..., None])[..., 0]
        l = np.sum(c * b, axis=-1) / self.Shh
        return l, a, b, c

    def l_of(self, Delta):
        return self.learning(*self.functionals(Delta))[0]

    def var_T(self, R):
        return self.S1[self.iT, self.iT] + 2 * R[..., self.iT, self.iT]


def knot_matrix(w, K):
    kn = np.log(np.geomspace(K_LO, K_HI, K))
    x = np.clip(np.log(w), kn[0], kn[-1])
    P = np.zeros((w.size, K))
    for k in range(K):
        e = np.zeros(K); e[k] = 1.0
        P[:, k] = np.interp(x, kn, e)
    return P


class KnotProblem:
    """Classes A and Z on K knots: H = P z. Exact gradient (docs/J.md, J1. Computation)."""

    def __init__(self, sp, cls, K=KNOTS):
        self.sp, self.cls, self.K = sp, cls, K
        P = knot_matrix(sp.w, K)
        wu = sp.wq[:, None] * sp.u
        self.FR = np.einsum("nk,ni,nj->ijk", P, wu, np.conj(sp.v))          # (dx, dx, K) complex
        self.Fc = np.einsum("nk,ni->ik", P, wu)                              # (dx, K)
        self.Fk = sp.wq @ P                                                  # (K,)
        self.R1 = np.real(np.einsum("ni,nj->ij", wu, np.conj(sp.v)))         # value at H = 1 (to subtract)
        self.c1 = np.real(wu.sum(0)); self.k1 = float(sp.wq.sum())
        self.l0 = float(sp.l_of(-np.ones_like(sp.w)))

    def z_of(self, x):
        return x.astype(complex) if self.cls == "Z" else x[:self.K] + 1j * x[self.K:]

    def parts(self, x):
        z = self.z_of(x)
        R = np.real(self.FR @ z) - self.R1
        dc = np.real(self.Fc @ z) - self.c1
        dk = float(np.real(self.Fk @ z)) - self.k1
        return R, dc, dk

    def f(self, x):
        R, dc, dk = self.parts(x)
        l, a, b, c = self.sp.learning(R, dc, dk)
        sp = self.sp
        s = sp.Shh
        g_c = (b - sp.Bxx.T @ a + a * (c @ b) / s + b * (a @ c) / s) / s
        WR = -(np.outer(a, b) + np.outer(b, a)) / s
        g_k = float(a @ sp.bs) / sp.Shh
        gz = np.einsum("ij,ijk->k", WR, self.FR) + g_c @ self.Fc + g_k * self.Fk
        grad = np.real(gz) if self.cls == "Z" else np.concatenate([np.real(gz), -np.imag(gz)])
        return float(l) - self.l0, grad

    def con(self, x):
        R, _, _ = self.parts(x)
        return -R[self.sp.iT, self.sp.iT]

    def con_grad(self, x):
        F = self.FR[self.sp.iT, self.sp.iT]
        return -(np.real(F) if self.cls == "Z" else np.concatenate([np.real(F), -np.imag(F)]))

    def solve(self, rng, n_starts=N_STARTS):
        K = self.K
        cons = [dict(type="ineq", fun=self.con, jac=self.con_grad)]
        if self.cls == "A":
            cons.append(dict(type="ineq", fun=lambda x: 1 - x[:K] ** 2 - x[K:] ** 2,
                             jac=lambda x: np.hstack([np.diag(-2 * x[:K]), np.diag(-2 * x[K:])])))
            bounds = [(-1, 1)] * (2 * K)
            starts = [np.r_[np.ones(K), np.zeros(K)], np.zeros(2 * K)]
            for _ in range(n_starts - 2):
                r, ph = rng.uniform(0, 1, K), rng.uniform(-np.pi, np.pi, K)
                starts.append(np.r_[r * np.cos(ph), r * np.sin(ph)])
        else:
            bounds = [(0, 1)] * K
            starts = [np.ones(K), np.zeros(K)] + [rng.uniform(0, 1, K) for _ in range(n_starts - 2)]
        ext = self.extreme()
        best, best_x = self.f(starts[0])[0], starts[0]              # H = 1 is always feasible
        for x0 in starts:
            try:
                r = minimize(self.f, x0, jac=True, method="SLSQP", bounds=bounds, constraints=cons,
                             options=dict(maxiter=MAX_IT, ftol=1e-12))
            except Exception:
                continue
            x = self.repair(r.x, ext)
            if x is None:
                continue
            val = self.f(x)[0]
            if val < best:
                best, best_x = val, x
        return best, best_x

    def extreme(self):
        """The knot vector with the most negative constraint value (the most feasible point)."""
        F = self.FR[self.sp.iT, self.sp.iT]
        if self.cls == "Z":
            return (np.real(F) < 0).astype(float)
        z = -np.conj(F) / np.maximum(np.abs(F), 1e-300)
        return np.r_[np.real(z), np.imag(z)]

    def repair(self, x, ext):
        """Project into the box, then mix with `ext` so that the constraint holds. The constraint is affine."""
        K = self.K
        x = np.array(x, float)
        if self.cls == "Z":
            x = np.clip(x, 0, 1)
        else:
            m = np.maximum(1.0, np.sqrt(x[:K] ** 2 + x[K:] ** 2))
            x = np.r_[x[:K] / m, x[K:] / m]
        gx, ge = self.con(x), self.con(ext)
        if gx >= 0:
            return x
        if ge <= gx:
            return None
        lam = ge / (ge - gx)
        return lam * x + (1 - lam) * ext


def class_C(sp):
    """Grid over (p, theta), then Nelder-Mead from the best feasible point. Returns (U_C, p, theta, l values)."""
    l0 = float(sp.l_of(-np.ones_like(sp.w)))
    vt1 = sp.S1[sp.iT, sp.iT]
    # relative tolerance (fix of 2026-12-11, docs/J.md, J3-tol). The run of 2026-12 used 1e-12 * (1 + |vt1|)
    tol = 1e-12 * abs(vt1)
    allvals, best = [], (np.inf, None, None)
    R1, c1_, k1_ = sp.functionals(np.ones_like(sp.w))
    for th in TH_GRID:
        r = 1.0 / (1.0 + 1j * sp.w * th)
        Rr, cr, kr = sp.functionals(r)
        # Delta = p r - 1  ->  F(Delta) = p F(r) - F(1)
        R = P_GRID[:, None, None] * Rr[None] - R1[None]
        dc = P_GRID[:, None] * cr[None] - c1_[None]
        dk = P_GRID * kr - k1_
        l = sp.learning(R, dc, dk)[0]
        feas = sp.var_T(R) <= vt1 + tol
        allvals.append(l)
        for p, lv, ok in zip(P_GRID, l, feas):
            if ok and lv - l0 < best[0]:
                best = (lv - l0, p, th)

    def obj(y):
        p, th = float(np.clip(y[0], 0, 1)), float(np.exp(y[1]))
        D = p / (1.0 + 1j * sp.w * th) - 1.0
        R, dc, dk = sp.functionals(D)
        l = float(sp.learning(R, dc, dk)[0])
        pen = max(0.0, float(sp.var_T(R) - vt1 - tol))
        obj.ls.append(l)
        return l - l0 + 1e6 * pen
    obj.ls = []
    U, p, th = best
    if th and th > 0:
        r = minimize(obj, [p, np.log(th)], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=400))
        p2, th2 = float(np.clip(r.x[0], 0, 1)), float(np.exp(r.x[1]))
        D = p2 / (1.0 + 1j * sp.w * th2) - 1.0
        R, dc, dk = sp.functionals(D)
        if sp.var_T(R) <= vt1 + tol and float(sp.l_of(D)) - l0 < U:
            U, p, th = float(sp.l_of(D)) - l0, p2, th2
    lmin = float(min(np.min(np.concatenate(allvals)), min(obj.ls) if obj.ls else np.inf))
    return dict(U=float(U), p=float(p), theta=float(th), l0=l0, l_min_seen=lmin)


# ---------------------------------------------------------------- J1a (2): an exact Markov form of class C
def markov_l(sy, p, th):
    """Learning rate of the agent about h in the Markov system (h, g, eta1, eta2, x) that realises
    H = p / (1 + i w th) with the noise xi of spectrum (1 - |H|^2) S_h (docs/J.md, J1a)."""
    B0, D0, X, s, h = sy["B"], sy["D"], sy["X"], sy["s"], sy["h"]
    dx = len(X); n = 4 + dx
    bh, Dh = B0[h, h], D0[h, h]
    inp = -B0[X, h]; i0 = X.index(s)
    bs = np.zeros(dx); bs[i0] = inp[i0]; bp = inp.copy(); bp[i0] = 0.0
    a = np.sqrt(max(0.0, 1 - p * p))
    B = np.zeros((n, n)); d = np.zeros(n)
    H_, G_, E1, E2 = 0, 1, 2, 3
    xs = list(range(4, n))
    B[H_, H_] = bh; d[H_] = Dh
    B[G_, G_] = 1 / th; B[G_, H_] = -p / th
    B[E1, E1] = bh; d[E1] = Dh
    B[E2, E2] = 1 / th; B[E2, E1] = -1 / th
    B[np.ix_(xs, xs)] = B0[np.ix_(X, X)]
    B[xs, H_] = -bp; B[xs, G_] = -bs; B[xs, E1] = -bs; B[xs, E2] = -(a - 1) * bs
    d[xs] = np.diag(D0)[X]
    S = solve_continuous_lyapunov(B, 2 * np.diag(d))
    S = (S + S.T) / 2
    c = S[xs, H_]; cp = (-B @ S)[xs, H_]
    A = S[np.ix_(xs, xs)] - np.outer(c, c) / S[H_, H_]
    return float(c @ np.linalg.solve(A, cp) / S[H_, H_])


# ---------------------------------------------------------------- one system
def run_system(args):
    fam, i = args
    sy = e31.family_h()[i] if fam == "H" else e31.draw_r(i)
    sp = Spec(sy, e31.Grid(**GRID))
    rng = np.random.default_rng([3301, ord(fam), i])
    out = dict(fam=fam, i=i)
    Sinv = np.linalg.inv(sy["S"])
    M = sy["B"] - sy["D"] @ Sinv
    out["l_M"] = float(np.diag(M)[sy["X"]].sum())
    out["l1"] = float(sp.l_of(np.zeros_like(sp.w)))
    R0 = sp.functionals(-np.ones_like(sp.w))[0]
    out["helpful"] = bool(sp.var_T(R0) > sp.S1[sp.iT, sp.iT])
    C = class_C(sp)
    out.update(U_C=C["U"], p_C=C["p"], theta_C=C["theta"], l0=C["l0"], l_min_C=C["l_min_seen"])
    for cls in ("A", "Z"):
        kp = KnotProblem(sp, cls)
        U, x = kp.solve(rng)
        out["U_" + cls] = float(U)
    if (fam == "H" and i < 50) or (fam == "R" and i < 50):
        chk = []
        for _ in range(3):
            p, th = float(rng.uniform(0.05, 0.95)), float(np.exp(rng.uniform(np.log(0.01), np.log(100))))
            ls = float(sp.l_of(p / (1 + 1j * sp.w * th) - 1.0))
            lm = markov_l(sy, p, th)
            chk.append(abs(ls - lm) / max(abs(lm), 1e-300))
        out["markov_dev"] = max(chk)
    return out


def stability(args):
    """J1d: 32 and 128 knots, and 200 random feasible knot vectors, on one system."""
    fam, i = args
    sy = e31.family_h()[i] if fam == "H" else e31.draw_r(i)
    sp = Spec(sy, e31.Grid(**GRID))
    rng = np.random.default_rng([3302, ord(fam), i])
    res = {}
    for cls in ("A", "Z"):
        vals = {}
        for K in (32, 64, 128):
            vals[K] = KnotProblem(sp, cls, K).solve(np.random.default_rng([3301, ord(fam), i]))[0]
        kp = KnotProblem(sp, cls)
        # random feasible: mix a random point with the extreme feasible point
        ext = np.ones(kp.K) if cls == "Z" else np.r_[np.ones(kp.K), np.zeros(kp.K)]
        worst = np.inf
        F = kp.FR[sp.iT, sp.iT]
        if cls == "Z":
            ext = (np.real(F) < 0).astype(float)
        else:
            z = -np.conj(F) / np.maximum(np.abs(F), 1e-300)
            ext = np.r_[np.real(z), np.imag(z)]
        best_rand = np.inf
        for _ in range(200):
            if cls == "Z":
                x = rng.uniform(0, 1, kp.K)
            else:
                r, ph = rng.uniform(0, 1, kp.K), rng.uniform(-np.pi, np.pi, kp.K)
                x = np.r_[r * np.cos(ph), r * np.sin(ph)]
            gx, ge = kp.con(x), kp.con(ext)
            if gx < 0:
                lam = ge / (ge - gx)                       # con is linear: lam x + (1 - lam) ext has con = 0
                x = lam * x + (1 - lam) * ext
            best_rand = min(best_rand, kp.f(x)[0])
        res[cls] = dict(U32=vals[32], U64=vals[64], U128=vals[128], best_random=float(best_rand))
    return dict(fam=fam, i=i, **res)


def main(smoke=False):
    t0 = time.time()
    jobs = [("H", i) for i in range(400)] + [("R", j) for j in range(e31.N_R)]
    if smoke:
        jobs = [("H", 0), ("H", 1), ("H", 2), ("R", 1), ("R", 2), ("R", 4)]
    with ProcessPoolExecutor(4) as ex:
        rows = list(ex.map(run_system, jobs, chunksize=4))
    h31 = {(r["fam"], r["i"]): r for r in json.load(open(RES / "e31_h_energy.json"))["rows"]}
    for r in rows:
        o = h31[(r["fam"], r["i"])]
        r.update(q_X=o["q_X"], S_Z=o["S_Z"], l_X=o["l_X"])
    sel = [(r["fam"], r["i"]) for r in rows if r["helpful"] and r["fam"] == "H"][:20] + \
          [(r["fam"], r["i"]) for r in rows if r["helpful"] and r["fam"] == "R"][:20]
    if smoke:
        sel = sel[:2]
    with ProcessPoolExecutor(4) as ex:
        stab = list(ex.map(stability, sel))
    rel = lambda a, b: abs(a - b) / max(abs(a), abs(b), 1e-300)
    v, res = {}, {}
    # J1a
    a1 = max(rel(r["l1"], r["l_M"]) for r in rows)
    a2 = max(r["markov_dev"] for r in rows if "markov_dev" in r)
    res["J1a"] = dict(max_rel_H1=a1, max_rel_markov=a2)
    v["J1a"] = "pass" if a1 < 1e-6 and a2 < 1e-5 else "fail"
    # J1b
    lmin = min(r["l_min_C"] for r in rows)
    res["J1b"] = dict(min_l_class_C=lmin); v["J1b"] = "pass" if lmin >= -1e-9 else "fail"
    # J1c
    marg = min(r["q_X"] - r["l0"] - r["U_" + k] for r in rows for k in "AZC")
    res["J1c"] = dict(min_margin=marg); v["J1c"] = "pass" if marg >= -1e-9 else "fail"
    # J1d
    dev = []
    okr = True
    for s in stab:
        for k in "AZ":
            for K in ("U32", "U128"):
                d_abs = abs(s[k][K] - s[k]["U64"])
                dev.append(min(d_abs / max(abs(s[k]["U64"]), 1e-300), d_abs / 1e-6 * 1e-3))
            okr &= s[k]["best_random"] >= s[k]["U64"] - 1e-9 * max(1, abs(s[k]["U64"]))
    res["J1d"] = dict(max_dev=float(max(dev)) if dev else None, random_ok=bool(okr), systems=stab)
    v["J1d"] = "pass" if dev and max(dev) < 1e-3 and okr else "fail"
    # J1e to J1i, for each family
    voi = {d["i"]: d["VoI"] for d in json.load(open(RES / "e23_b4a_homeostat.json"))["organisms"]}
    q = lambda x: [float(np.median(x)), float(np.quantile(x, 0.1)), float(np.quantile(x, 0.9))] if len(x) else None
    for F in ("H", "R"):
        rr = [r for r in rows if r["fam"] == F]
        hp = [r for r in rr if r["helpful"]]
        a = lambda k, L=hp: np.array([r[k] for r in L], float)
        neg = int(np.sum(a("U_C") < -1e-9))
        v[f"J1e_{F}"] = "yes" if neg == 0 else "no"
        d = dict(n=len(rr), n_helpful=len(hp), n_UC_negative=neg,
                 n_UA_negative=int(np.sum(a("U_A") < -1e-9)), n_UZ_negative=int(np.sum(a("U_Z") < -1e-9)))
        gap = a("l1") - a("l0")
        for k in "AZC":
            d[f"U{k}_over_qX"] = q(a("U_" + k) / a("q_X"))
            d[f"U{k}_over_gap"] = q(a("U_" + k)[gap > 0] / gap[gap > 0])
        d["gap_over_qX"] = q(gap / a("q_X"))
        if len(hp) > 2:
            d["rho_UC_SZ"] = float(spearmanr(a("U_C"), a("S_Z"))[0])
        d["n_UC_pos_SZ_zero"] = int(sum(1 for r in rr if r["U_C"] > 1e-9 and r["S_Z"] <= 1e-12))
        d["n_SZ_pos_UC_zero"] = int(sum(1 for r in rr if r["S_Z"] > 1e-12 and r["U_C"] <= 1e-9))
        d["causal_opt_is_actual"] = int(sum(1 for r in hp if r["p_C"] == 1.0 and r["theta_C"] == 0.0))
        if F == "H":
            ids = [r for r in rr if r["i"] in voi]
            if len(ids) > 2:
                d["J1i"] = dict(n=len(ids), rho_UC_VoI=float(spearmanr([r["U_C"] for r in ids], [voi[r["i"]] for r in ids])[0]),
                                rho_UA_VoI=float(spearmanr([r["U_A"] for r in ids], [voi[r["i"]] for r in ids])[0]),
                                rho_UZ_VoI=float(spearmanr([r["U_Z"] for r in ids], [voi[r["i"]] for r in ids])[0]),
                                rho_SZ_VoI=float(spearmanr([r["S_Z"] for r in ids], [voi[r["i"]] for r in ids])[0]))
        res[F] = d
    # J1h: the H3 counterexample point
    if not smoke:
        c = json.load(open(RES / "e31b_h3_search.json"))["H3a"]["confirm"]
        Bm, Dm = np.array(c["B"]), np.diag(c["D"])
        from vlife.gaussian import stationary_cov
        n = Bm.shape[0]
        sy = dict(fam="R", i=-1, B=Bm, D=Dm, S=stationary_cov(Bm, Dm), h=0, X=list(range(1, n)), s=1, T=n - 1)
        sp = Spec(sy, e31.Grid(**GRID))
        Cc = class_C(sp)
        hres = dict(q_X=c["q_X"], S_Z=c["S_Z"], l_X=c["l_X"], U_C=Cc["U"], l0=Cc["l0"])
        for cls in ("A", "Z"):
            hres["U_" + cls] = KnotProblem(sp, cls).solve(np.random.default_rng(3303))[0]
        res["J1h"] = hres
    res["seconds"] = time.time() - t0
    name = "e33_j1_smoke" if smoke else "e33_j1_used_flow"
    save_json(name + ".json", dict(verdicts=v, results=res, rows=rows))
    L = [f"# E33: the used flow U (niche J, step J1){' — SMOKE, not a result' if smoke else ''}", "",
         "Rules: docs/J.md.", "", "| Rule | Value | Verdict |", "|---|---|---|",
         f"| J1a | H = 1 against Σ M_ii: {a1:.1e}. Class C against the Markov form: {a2:.1e} | {v['J1a']} |",
         f"| J1b | smallest l in class C: {lmin:.3g} | {v['J1b']} |",
         f"| J1c | smallest q_X − l(0) − U: {marg:.3g} | {v['J1c']} |",
         f"| J1d | largest change with 32 or 128 knots: {res['J1d']['max_dev']}. Random feasible never below: {okr} | {v['J1d']} |"]
    for F in ("H", "R"):
        d = res[F]
        L.append(f"| J1e ({F}) | U_C < 0 in {d['n_UC_negative']} of {d['n_helpful']} helpful systems "
                 f"(U_A < 0: {d['n_UA_negative']}, U_Z < 0: {d['n_UZ_negative']}) | {v[f'J1e_{F}']} |")
    L += ["", "Description (median [10 %, 90 %], helpful systems):"]
    for F in ("H", "R"):
        L.append(f"- Family {F}: " + json.dumps({k: x for k, x in res[F].items() if k not in ("J1i",)}))
        if "J1i" in res[F]:
            L.append(f"- J1i: {json.dumps(res[F]['J1i'])}")
    if "J1h" in res:
        L.append(f"- J1h (H3 point): {json.dumps(res['J1h'])}")
    L.append(f"- Time {res['seconds']:.0f} s.")
    (RES / (name + ".md")).write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main(smoke="--smoke" in sys.argv)
