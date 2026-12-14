"""J7 (docs/J7.md): the example S_Z / q_X = 500 of paper J with a tolerance on the gain in viability.

S_Z^alpha = min I_s(H) over class Z (0 <= H <= 1 real) with V(H) - V(0) >= alpha (V(1) - V(0)). alpha = 1 is the S_Z
of niche H. The constraint is linear in H, so the Lagrange solution of e31.solve holds with the target alpha c_act.

    python experiments/e62_j7.py
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

from common import RES, save_json
import e31_h_energy as e
import e31b_h3_search as s3

ALPHAS = (0.9, 0.99, 0.999, 1.0)
ALPHA = 0.99
WORKERS = 2


def solve_tol(sy, grid, alpha, sp=None):
    """(I_s at H = 1, S_Z^alpha) for class Z."""
    Sh, Np, c, var1 = e.spectra(sy, grid) if sp is None else sp
    q = grid.q
    I1 = e.info_rate(q, Sh, Np, np.ones_like(Sh))
    c_act = float((q * c.real).sum())
    if c_act >= 0:
        return I1, 0.0
    target = alpha * c_act
    wgt = np.clip(-c.real, 0, None)

    def Hm(mu):
        X = (mu * wgt) ** 2 * Sh * (Sh + Np)
        return np.minimum(1.0, mu * wgt * (Sh + Np) / (Sh + np.sqrt(Sh ** 2 + X)))
    g = lambda H: float((q * c.real * H).sum())
    lo, hi = -30.0, 30.0
    while g(Hm(10 ** hi)) > target:
        hi += 10
        if hi > 300:
            raise RuntimeError("no feasible garbling")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(Hm(10 ** mid)) > target:
            lo = mid
        else:
            hi = mid
    H = Hm(10 ** hi)
    return I1, e.info_rate(q, Sh, Np, H ** 2)


def ratio_tol(sy, grid, alpha=ALPHA):
    r = e.thermo_fast(sy)
    return solve_tol(sy, grid, alpha)[1] / r["q_X"]


def search(job):
    fam, i = job
    grid = e.Grid(4000)
    sy0 = s3.base_system(fam, i)
    th0, ent, sign = s3.pack(sy0)

    def f(th):
        sy = s3.unpack(sy0, th, ent, sign)
        if sy is None:
            return 1e6
        try:
            return -ratio_tol(sy, grid)
        except Exception:
            return 1e6
    res = minimize(f, th0, method="Nelder-Mead", options=dict(maxfev=600, xatol=1e-6, fatol=1e-10))
    th = np.clip(res.x, s3.LO, s3.HI)
    return dict(fam=fam, i=i, start=-f(th0), best=-res.fun, theta=th.tolist(), nfev=int(res.nfev),
                at_limit=bool(np.any(np.isclose(th, s3.LO, atol=1e-3) | np.isclose(th, s3.HI, atol=1e-3))))


def at_point(fam, i, theta):
    """S_Z^alpha / q_X for all ALPHAS on the fine grid, and the checks H1a-H1c of H3."""
    sy0 = s3.base_system(fam, i)
    _, ent, sign = s3.pack(sy0)
    sy = s3.unpack(sy0, np.array(theta), ent, sign)
    gf = e.Grid(200_000, 1e-8, 1e6)
    sp = e.spectra(sy, gf)
    r = e.thermo(sy)
    out = {f"{a:g}": solve_tol(sy, gf, a, sp)[1] / r["q_X"] for a in ALPHAS}
    c = s3.confirm(dict(fam=fam, i=i, theta=list(theta), which="SZ"))
    return dict(ratio=out, q_X=r["q_X"], checks=c["checks"], S_Z=c["S_Z"])


def families():
    """J7-3: S_Z^0.99 / q_X and S_Z / q_X over the 2400 systems of H2."""
    rows = json.load(open(RES / "e31_h_energy.json"))["rows"]
    grid = e.Grid()
    fh = e.family_h()
    out = []
    for r in rows:
        sy = fh[r["i"]] if r["fam"] == "H" else e.draw_r(r["i"])
        sp = e.spectra(sy, grid)
        out.append(dict(fam=r["fam"], i=r["i"], r99=solve_tol(sy, grid, ALPHA, sp)[1] / r["q_X"],
                        r1=solve_tol(sy, grid, 1.0, sp)[1] / r["q_X"], SZ_e31=r["S_Z"] / r["q_X"]))
    return out


def main():
    t0 = time.time()
    h3 = json.load(open(RES / "e31b_h3_search.json"))
    b = h3["H3a"]["best"]
    p500 = at_point(b["fam"], b["i"], b["theta"])
    print("J7-1", json.dumps(p500["ratio"]), flush=True)
    rows = json.load(open(RES / "e31_h_energy.json"))["rows"]
    pick = lambda F, n: [r["i"] for r in sorted([r for r in rows if r["fam"] == F],
                                                  key=lambda r: -r["S_Z"] / r["q_X"])[:n]]
    starts = [("R", i) for i in pick("R", 40)] + [("H", i) for i in pick("H", 8)]
    with Pool(WORKERS) as p:
        recs = p.map(search, starts, chunksize=1)
    rr = sorted(recs, key=lambda r: -r["best"])
    best = rr[0]
    cb = at_point(best["fam"], best["i"], best["theta"])
    ok = cb["ratio"][f"{ALPHA:g}"] > 1 and all(cb["checks"].values())
    fam = families()
    st = {}
    for F in ("H", "R"):
        a = np.array([x["r99"] for x in fam if x["fam"] == F])
        b1 = np.array([x["r1"] for x in fam if x["fam"] == F])
        st[F] = dict(median_99=float(np.median(a)), max_99=float(np.max(a)), median_1=float(np.median(b1)),
                     max_1=float(np.max(b1)), n_99_above_1=int(np.sum(a > 1)))
    check = max(abs(x["r1"] - x["SZ_e31"]) / max(abs(x["SZ_e31"]), 1e-300) for x in fam)
    out = dict(J7_1=p500, J7_2=dict(best=best, confirm=cb, verdict="counterexample" if ok else "none found",
                                    n_above_1=int(sum(r["best"] > 1 for r in rr)),
                                    top5=[(r["fam"], r["i"], r["start"], r["best"], r["at_limit"]) for r in rr[:5]]),
               J7_3=st, J7_s=dict(max_rel_diff_alpha1_vs_e31=check, verdict="pass" if check <= 1e-9 else "fail"),
               seconds=time.time() - t0, all=recs)
    save_json("e62_j7.json", out)
    print(json.dumps({k: v for k, v in out.items() if k != "all"}, indent=1, default=float))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
