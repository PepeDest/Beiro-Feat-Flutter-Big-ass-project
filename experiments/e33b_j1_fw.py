"""Niche J, step J1, classes A and Z again (docs/J.md, "J1-r"). The knot method of e33 failed J1d. Here H lives on
the full frequency grid (no knots). l(H) depends on H only through a few linear functionals, so we use a fully
corrective Frank-Wolfe method: the feasible set is convex, and its linear minimization has a closed form per frequency.

    python experiments/e33b_j1_fw.py            # the full run (4 workers)
    python experiments/e33b_j1_fw.py --smoke    # 6 systems, for the code only
"""
import json, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from common import RES, save_json
import e31_h_energy as e31
import e33_j1_used_flow as e33

N_RAND = 16                     # random starts per class
MAX_FW, GAP_TOL = 400, 1e-10    # Frank-Wolfe iterations, stop when gap <= GAP_TOL * (1 + |l|)
GRID = e33.GRID
GRID_HALF = dict(n=14_000, lo=1e-6, hi=1e9)      # J1d-r (2): half the density per decade


class FW:
    """min over H in class K (A or Z) with V(H) >= V(1) of l(H) - l(0). H is a vector on the grid of `sp`."""

    def __init__(self, sp, cls):
        self.sp, self.cls = sp, cls
        self.N = sp.w.size
        self.e = sp.wq * sp.u[:, sp.iT] * np.conj(sp.v[:, sp.iT])          # R_TT = Re sum e (H - 1)
        self.l0 = float(sp.l_of(-np.ones(self.N)))
        self.tol = 0.0                    # exact: a tolerance frees the frequencies where the constraint is ~0 (docs/J.md)

    # ---- the image of H
    def image(self, H):
        return self.sp.functionals(H - 1.0)

    def rtt(self, H):
        return float(np.real(np.sum(self.e * (H - 1.0))))

    def slack(self, H):
        """Feasible when slack <= 0: R_TT(H) <= tol."""
        return self.rtt(H) - self.tol

    def value_grad(self, R, dc, dk):
        sp = self.sp
        l, a, b, c = sp.learning(R, dc, dk)
        s = sp.Shh
        g_c = (b - sp.Bxx.T @ a + a * (c @ b) / s + b * (a @ c) / s) / s
        WR = -(np.outer(a, b) + np.outer(b, a)) / s
        g_k = float(a @ sp.bs) / s
        return float(l), WR, g_c, g_k

    def gz(self, WR, g_c, g_k):
        """dl = Re sum gz_n dH_n."""
        sp = self.sp
        t = np.einsum("ni,ij,nj->n", sp.u, WR, np.conj(sp.v)) + sp.u @ g_c + g_k
        return sp.wq * t

    # ---- the linear minimization over the feasible set
    def pointwise(self, g):
        """argmin over H in the class (no constraint) of Re sum g H, and the value."""
        if self.cls == "A":
            m = np.abs(g)
            H = np.where(m > 0, -np.conj(g) / np.maximum(m, 1e-300), 0.0)
            return H, -float(m.sum())
        H = (np.real(g) < 0).astype(complex)
        return H, float(np.minimum(0.0, np.real(g)).sum())

    def lmo(self, g):
        """argmin of Re sum g H over the class with R_TT(H) <= 0. Dual search on the multiplier mu."""
        H0, _ = self.pointwise(g)
        if self.slack(H0) <= 0:
            return H0
        # R_TT(H(mu)) does not increase with mu (it is minus the slope of the concave dual). Bisection on log mu.
        sc = max(np.abs(g).max() / max(np.abs(self.e).max(), 1e-300), 1e-300)
        lo, hi = -60.0, 0.0
        Hhi = self.pointwise(g + sc * np.exp(hi) * self.e)[0]
        while self.slack(Hhi) > 0 and hi < 200:
            lo, hi = hi, hi + 5
            Hhi = self.pointwise(g + sc * np.exp(hi) * self.e)[0]
        if self.slack(Hhi) > 0:
            return self.ext()
        Hlo = self.pointwise(g + sc * np.exp(lo) * self.e)[0]
        if self.slack(Hlo) <= 0:
            Hlo = H0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            Hm = self.pointwise(g + sc * np.exp(mid) * self.e)[0]
            if self.slack(Hm) > 0:
                lo, Hlo = mid, Hm
            else:
                hi, Hhi = mid, Hm
            if hi - lo < 1e-14:
                break
        tl, th = self.slack(Hlo), self.slack(Hhi)
        lam = tl / (tl - th)                                             # R_TT is affine
        return self.fix((1 - lam) * Hlo + lam * Hhi)

    def ext(self):
        """The most feasible point: the smallest R_TT."""
        return self.pointwise(self.e)[0]

    def fix(self, H):
        """Mix with ext() until R_TT <= 0 exactly (ext has R_TT <= 0)."""
        t = self.slack(H)
        if t <= 0:
            return H
        E = self.ext(); te = self.slack(E)
        lam = t / (t - te)
        H2 = (1 - lam) * H + lam * E
        while self.slack(H2) > 0:
            lam = min(1.0, lam * (1 + 1e-9) + 1e-15)
            H2 = (1 - lam) * H + lam * E
        return H2

    # ---- fully corrective Frank-Wolfe from a set of feasible atoms
    def run(self, atoms):
        atoms = [a for a in atoms]
        imgs = [self.image(a) for a in atoms]
        alpha = np.full(len(atoms), 1.0 / len(atoms))
        hist = None
        for it in range(MAX_FW):
            alpha = self.corrective(imgs, alpha)
            keep = alpha > 1e-13
            atoms = [a for a, k in zip(atoms, keep) if k]
            imgs = [m for m, k in zip(imgs, keep) if k]
            alpha = alpha[keep] / alpha[keep].sum()
            R, dc, dk = self.mix(imgs, alpha)
            l, WR, g_c, g_k = self.value_grad(R, dc, dk)
            g = self.gz(WR, g_c, g_k)
            H = np.tensordot(alpha, np.array(atoms), axes=1)
            Hn = self.lmo(g)
            gap = float(np.real(np.sum(g * (H - Hn))))
            hist = (l - self.l0, gap, it)
            if gap <= GAP_TOL * (1 + abs(l)):
                break
            atoms.append(Hn); imgs.append(self.image(Hn))
            alpha = np.r_[alpha * 0.9, 0.1]
        H = np.tensordot(alpha, np.array(atoms), axes=1)
        return dict(U=hist[0], gap=hist[1], iters=hist[2] + 1, H=H)

    @staticmethod
    def mix(imgs, alpha):
        R = sum(a * m[0] for a, m in zip(alpha, imgs))
        dc = sum(a * m[1] for a, m in zip(alpha, imgs))
        dk = sum(a * m[2] for a, m in zip(alpha, imgs))
        return R, dc, dk

    def corrective(self, imgs, alpha0):
        Rs = np.array([m[0] for m in imgs]); Cs = np.array([m[1] for m in imgs]); Ks = np.array([m[2] for m in imgs])

        def f(al):
            R = np.tensordot(al, Rs, 1); dc = al @ Cs; dk = float(al @ Ks)
            l, WR, g_c, g_k = self.value_grad(R, dc, dk)
            gr = np.einsum("ij,mij->m", WR, Rs) + Cs @ g_c + g_k * Ks
            return l, gr
        if len(imgs) == 1:
            return np.ones(1)
        r = minimize(f, alpha0, jac=True, method="SLSQP", bounds=[(0, 1)] * len(imgs),
                     constraints=[dict(type="eq", fun=lambda a: a.sum() - 1, jac=lambda a: np.ones_like(a))],
                     options=dict(maxiter=500, ftol=1e-15))
        a = np.clip(r.x, 0, None)
        a = a / a.sum()
        return a if f(a)[0] <= f(alpha0)[0] else alpha0

    # ---- starts
    def starts(self, rng):
        one = np.ones(self.N, complex)
        out = [("one", [one]), ("ext", [one, self.ext()])]
        zero = np.zeros(self.N, complex)
        if self.slack(zero) <= 0:
            out.append(("zero", [one, zero]))
        dx = self.sp.Bxx.shape[0]
        for k in range(N_RAND):
            W = rng.normal(size=(dx, dx)); W = W + W.T
            g = self.gz(W, rng.normal(size=dx), float(rng.normal()))
            out.append((f"rand{k}", [one, self.lmo(g)]))
        return out

    def solve(self, rng):
        res = []
        for name, atoms in self.starts(rng):
            r = self.run(atoms)
            res.append((r["U"], name, r["gap"], r["iters"], r["H"]))
        res.sort(key=lambda t: t[0])
        best = res[0]
        vals = np.array([t[0] for t in res])
        n_hit = int(np.sum(vals <= best[0] + 1e-6 * (1 + abs(best[0]))))
        return dict(U=float(best[0]), start=best[1], gap=float(best[2]), iters=int(best[3]),
                    n_starts=len(res), n_hit=n_hit, worst_start=float(vals.max())), best[4]


def system(fam, i):
    return e31.family_h()[i] if fam == "H" else e31.draw_r(i)


def run_system(args):
    fam, i = args
    sp = e33.Spec(system(fam, i), e31.Grid(**GRID))
    out = dict(fam=fam, i=i)
    for cls in ("A", "Z"):
        fw = FW(sp, cls)
        r, H = fw.solve(np.random.default_rng([3311, ord(fam), i, ord(cls)]))
        out[cls] = r
        out[cls]["rtt"] = fw.slack(H)
        out[cls]["max_abs_H"] = float(np.abs(H).max())
        out[cls]["min_re_H"] = float(np.real(H).min())
        out[cls]["only_H1_feasible"] = bool(cls == "Z" and np.all(np.real(fw.e) < 0))
    return out


def stability(args):
    """J1d-r (2) and (3): half grid density, and 1000 random feasible points."""
    fam, i = args
    sy = system(fam, i)
    out = dict(fam=fam, i=i)
    sp2 = e33.Spec(sy, e31.Grid(**GRID_HALF))
    sp = e33.Spec(sy, e31.Grid(**GRID))
    rng = np.random.default_rng([3312, ord(fam), i])
    for cls in ("A", "Z"):
        fw2 = FW(sp2, cls)
        r2, _ = fw2.solve(np.random.default_rng([3311, ord(fam), i, ord(cls)]))
        fw = FW(sp, cls)
        best = np.inf
        P = e33.knot_matrix(sp.w, 64)
        E = fw.ext()
        for k in range(1000):
            if k % 2 == 0:                                   # random 64-knot vector, as in e33
                if cls == "Z":
                    z = rng.uniform(0, 1, 64)
                else:
                    z = rng.uniform(0, 1, 64) * np.exp(1j * rng.uniform(-np.pi, np.pi, 64))
                H = P @ z
            else:                                            # random point on the frequency grid, smooth in log w
                nk = int(rng.integers(2, 40))
                Pk = e33.knot_matrix(sp.w, nk)
                if cls == "Z":
                    z = rng.uniform(0, 1, nk) ** rng.uniform(0.2, 5)
                else:
                    z = rng.uniform(0, 1, nk) ** rng.uniform(0.2, 5) * np.exp(1j * rng.uniform(-np.pi, np.pi, nk))
                H = Pk @ z
            H = fw.fix(H.astype(complex))
            best = min(best, float(sp.l_of(H - 1.0)) - fw.l0)
        out[cls] = dict(U_half=r2["U"], best_random=best)
    return out


def recheck(args):
    """J1d-r (1): make the old e33 points again (same code, same seeds) and keep those that are feasible in exact
    arithmetic here (R_TT <= 0 with the sum on the grid). The old repair put them on the boundary, so round-off decides."""
    fam, i, cls, U_new = args
    sp = e33.Spec(system(fam, i), e31.Grid(**GRID))
    fw = FW(sp, cls)
    cands = []
    rng = np.random.default_rng([3301, ord(fam), i])                 # e33 run_system: A, then Z, one rng
    for c in ("A", "Z"):
        x = e33.KnotProblem(sp, c).solve(rng)[1]
        if c == cls:
            cands.append((64, x))
    for K in (32, 64, 128):                                          # e33 stability: a new rng for each K
        cands.append((K, e33.KnotProblem(sp, cls, K).solve(np.random.default_rng([3301, ord(fam), i]))[1]))
    rng = np.random.default_rng([3302, ord(fam), i])                 # e33 stability: the 200 random points
    for c in ("A", "Z"):
        kp = e33.KnotProblem(sp, c)
        F = kp.FR[sp.iT, sp.iT]
        if c == "Z":
            ext = (np.real(F) < 0).astype(float)
        else:
            zz = -np.conj(F) / np.maximum(np.abs(F), 1e-300)
            ext = np.r_[np.real(zz), np.imag(zz)]
        for _ in range(200):
            if c == "Z":
                x = rng.uniform(0, 1, kp.K)
            else:
                r_, ph = rng.uniform(0, 1, kp.K), rng.uniform(-np.pi, np.pi, kp.K)
                x = np.r_[r_ * np.cos(ph), r_ * np.sin(ph)]
            gx, ge = kp.con(x), kp.con(ext)
            if gx < 0:
                lam = ge / (ge - gx)
                x = lam * x + (1 - lam) * ext
            if c == cls:
                cands.append((kp.K, x))
    best, n_feas, n_all = np.inf, 0, 0
    for K, x in cands:
        if x is None:
            continue
        z = x if cls == "Z" else x[:K] + 1j * x[K:]
        H = (e33.knot_matrix(sp.w, K) @ z).astype(complex)
        n_all += 1
        if fw.slack(H) <= 0:
            n_feas += 1
            best = min(best, float(sp.l_of(H - 1.0)) - fw.l0)
    return dict(fam=fam, i=i, cls=cls, U_new=U_new, min_exact_feasible=float(best), n_feasible=n_feas, n=n_all)


def main(smoke=False):
    t0 = time.time()
    jobs = [("H", i) for i in range(400)] + [("R", j) for j in range(e31.N_R)]
    if smoke:
        jobs = [("H", 0), ("H", 1), ("H", 2), ("R", 1), ("R", 2), ("R", 4)]
    with ProcessPoolExecutor(4) as ex:
        rows = list(ex.map(run_system, jobs, chunksize=1))
    old = {(r["fam"], r["i"]): r for r in json.load(open(RES / "e33_j1_used_flow.json"))["rows"]}
    o31 = {(r["fam"], r["i"]): r for r in json.load(open(RES / "e31_h_energy.json"))["rows"]}
    for r in rows:
        o = old[(r["fam"], r["i"])]
        r.update({k: o[k] for k in ("helpful", "l1", "l0", "U_C", "U_A", "U_Z")})
        r["l0_old"] = r.pop("l0")
        r.update(q_X=o31[(r["fam"], r["i"])]["q_X"], S_Z=o31[(r["fam"], r["i"])]["S_Z"])
    old_stab = json.load(open(RES / "e33_j1_used_flow.json"))["results"]["J1d"]["systems"]
    sel = [(s["fam"], s["i"]) for s in old_stab]
    if smoke:
        sel = [("H", 0), ("R", 1)]
    with ProcessPoolExecutor(4) as ex:
        stab = list(ex.map(stability, sel))
    byk = {(r["fam"], r["i"]): r for r in rows}
    oldk = {(s["fam"], s["i"]): s for s in old_stab}
    rel = lambda a, b: abs(a - b) / max(abs(a), abs(b), 1e-300)
    v, res = {}, {}

    # J1d-r (1): never above the old knot values (all systems), and the KKT gap
    worst_old, worst_gap, flagged = -np.inf, 0.0, []
    for r in rows:
        for cls in ("A", "Z"):
            ref = [r["U_" + cls]]
            k = (r["fam"], r["i"])
            if k in oldk:
                s = oldk[k][cls]
                ref += [s["U32"], s["U64"], s["U128"], s["best_random"]]
            worst_old = max(worst_old, r[cls]["U"] - min(ref))
            if r[cls]["U"] > min(ref) + 1e-9:
                flagged.append((r["fam"], r["i"], cls, r[cls]["U"]))
            worst_gap = max(worst_gap, r[cls]["gap"] / (1 + abs(r[cls]["U"] + r["l0_old"])))
    # an old value below U counts against U only if its point is feasible in exact arithmetic (docs/J.md, J1d-r)
    with ProcessPoolExecutor(4) as ex:
        rechecks = list(ex.map(recheck, flagged))
    n_bad_old = sum(1 for c in rechecks if c["min_exact_feasible"] < c["U_new"] - 1e-9)
    # J1d-r (2), (3)
    dev, rand_ok, n_rand_below = 0.0, True, 0
    for s in stab:
        r = byk[(s["fam"], s["i"])]
        for cls in ("A", "Z"):
            a, b = r[cls]["U"], s[cls]["U_half"]
            dev = max(dev, min(rel(a, b), abs(a - b) / 1e-6 * 1e-3) if abs(a - b) > 1e-6 else 0.0)
            if s[cls]["best_random"] < a - 1e-9 * (1 + abs(a)):
                rand_ok = False; n_rand_below += 1
    # feasibility of the answers
    worst_rtt = max(max(r["A"]["rtt"], r["Z"]["rtt"]) for r in rows)
    box_ok = all(r["A"]["max_abs_H"] <= 1 + 1e-12 and r["Z"]["min_re_H"] >= -1e-12 for r in rows)
    res["J1d_r"] = dict(max_U_minus_old=worst_old, n_above_old=len(flagged), n_above_old_exact_feasible=n_bad_old,
                        rechecks=rechecks, max_rel_gap=worst_gap, max_dev_half_grid=dev,
                        random_never_below=rand_ok, n_random_below=n_rand_below, max_RTT=worst_rtt, box_ok=box_ok,
                        systems=stab)
    v["J1d_r"] = "pass" if (n_bad_old == 0 and worst_gap <= 1e-6 and dev < 1e-3 and rand_ok
                            and worst_rtt <= 0 and box_ok) else "fail"
    # J1c for A and Z (the theorem)
    marg = min(r["q_X"] - r["l0_old"] - r[cls]["U"] for r in rows for cls in ("A", "Z"))
    res["J1c_r"] = dict(min_margin=marg)
    v["J1c_r"] = "pass" if marg >= -1e-9 else "fail"

    def q(x):
        x = np.asarray(x, float)
        return [float(np.median(x)), float(np.quantile(x, 0.1)), float(np.quantile(x, 0.9))]
    for fam in ("H", "R"):
        hr = [r for r in rows if r["fam"] == fam and r["helpful"]]
        d = dict(n_helpful=len(hr))
        for cls in ("A", "Z"):
            U = np.array([r[cls]["U"] for r in hr])
            gap = np.array([r["l1"] - r["l0_old"] for r in hr])
            d[cls] = dict(n_negative=int(np.sum(U < -1e-9)), U_over_qX=q(U / np.array([r["q_X"] for r in hr])),
                          U_over_gap=q(U / gap), change_vs_old=q(U - np.array([r["U_" + cls] for r in hr])),
                          n_hit_median=float(np.median([r[cls]["n_hit"] for r in hr])),
                          n_only_H1_feasible=int(sum(r[cls]["only_H1_feasible"] for r in hr)),
                          rho_U_SZ=float(e33.spearmanr(U, [r["S_Z"] for r in hr])[0]))
        res["fam_" + fam] = d
    voi = {d["i"]: d["VoI"] for d in json.load(open(RES / "e23_b4a_homeostat.json"))["organisms"]}
    ids = [r for r in rows if r["fam"] == "H" and r["i"] in voi]
    if len(ids) > 2:
        res["J1i_r"] = {cls: float(e33.spearmanr([r[cls]["U"] for r in ids], [voi[r["i"]] for r in ids])[0])
                        for cls in ("A", "Z")}
        res["J1i_r"]["n"] = len(ids)
    # J1h: the H3 point
    if not smoke:
        c = json.load(open(RES / "e31b_h3_search.json"))["H3a"]["confirm"]
        Bm, Dm = np.array(c["B"]), np.diag(c["D"])
        from vlife.gaussian import stationary_cov
        n = Bm.shape[0]
        sy = dict(fam="R", i=-1, B=Bm, D=Dm, S=stationary_cov(Bm, Dm), h=0, X=list(range(1, n)), s=1, T=n - 1)
        sp = e33.Spec(sy, e31.Grid(**GRID))
        hres = dict(q_X=c["q_X"], S_Z=c["S_Z"])
        for cls in ("A", "Z"):
            hres["U_" + cls] = FW(sp, cls).solve(np.random.default_rng(3313))[0]["U"]
        res["J1h_r"] = hres
    res["time_s"] = time.time() - t0
    out = dict(verdicts=v, results=res, rows=rows)
    name = "e33b_j1_fw_smoke" if smoke else "e33b_j1_fw"
    save_json(name + ".json", out)
    lines = [f"# E33b: classes A and Z on the full grid (docs/J.md, J1-r)", "", "| Rule | Verdict |", "|---|---|"]
    lines += [f"| {k} | {x} |" for k, x in v.items()]
    lines += ["", "```", json.dumps({k: x for k, x in res.items() if k != "J1d_r"}, indent=1),
              json.dumps({k: x for k, x in res["J1d_r"].items() if k != "systems"}, indent=1), "```"]
    (RES / f"{name}.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main(smoke="--smoke" in sys.argv)
