"""Niche K, step K5 (docs/K.md): Theorem 4 on the linear systems of niche J.

For each system: the points s_j and residues r_j of Corollary 4.3, the label (a) / (b) / boundary / degenerate,
and the checks K5a (residues against the frequency grid of semcontrols), K5c (the all-pass witness of case (b)) and
K5e (the learning rate of the witness against the first-order optimum of e33).

    python experiments/e41_k5_criterion.py --smoke        # 6 J1 systems and 20 J3 networks, for the code only
    python experiments/e41_k5_criterion.py --j1           # K5a to K5e on the 2400 J1 systems (this PC)
    python cluster/run_cluster.py --jobs k5j1,k5j3        # the same as cluster jobs (k5j3 is K5f)
    python experiments/e41_k5_criterion.py --analyze OUT  # the verdicts from the cluster output folder OUT
"""
import argparse, glob, json, pathlib, sys, time
import numpy as np
from scipy.optimize import minimize_scalar

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
for p in (HERE, ROOT / "src", ROOT / "semcontrols" / "src"):
    sys.path.insert(0, str(p))

TOL_LABEL = 1e-9
T_GRID = np.geomspace(1e-4, 1e4, 4001)
EPS_GRID = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
ETA_GRID = (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)
DEGEN = 1e-7
J3_N, J3_CHUNK = 1_000_000, 500


# ---------------------------------------------------------------- Corollary 4.3: points and residues
def residues(B, D, X, h, T, chan):
    """s_j and r_j with V(H) - V(1) = sum_j r_j (H^(s_j) - 1), V = -Var(target). Returns (s, r, degenerate)."""
    Bxx = B[np.ix_(X, X)]
    inp = -B[X, h]
    bs = np.where(chan, inp, 0.0)
    bp = np.where(chan, 0.0, inp)
    iT = X.index(T)
    lam, Dhh = B[h, h], D[h, h]
    mu, Rv = np.linalg.eig(Bxx)
    s = np.concatenate([[lam + 0j], mu])
    scale = np.max(np.abs(s))
    dist = np.abs(s[:, None] - s[None, :]) + np.eye(len(s)) * scale
    degenerate = bool(np.min(dist) < DEGEN * scale)
    n = len(X)
    eT = np.zeros(n); eT[iT] = 1.0
    uT = lambda z: eT @ np.linalg.solve(z * np.eye(n) + Bxx, bs)
    vT = lambda z: eT @ np.linalg.solve(Bxx - z * np.eye(n), bp)
    r = np.zeros(len(s), complex)
    r[0] = 4 * Dhh * uT(lam) * vT(lam) * (-1.0 / (2 * lam))          # Res of 1/(lam^2 - s^2) at s = lam
    left = eT @ Rv
    right = np.linalg.solve(Rv, bp)
    for k, m in enumerate(mu):
        res_v = -left[k] * right[k]                                   # Res of e_T (B - s)^-1 b_p at s = mu_k
        r[k + 1] = 4 * Dhh / (lam ** 2 - m ** 2) * uT(m) * res_v
    return s, r, degenerate


def phi(s, r, t):
    t = np.atleast_1d(t)
    return np.real(np.sum(r[None] * s[None] / (s[None] ** 2 + t[:, None] ** 2), axis=1))


def phi_n(s, r, t):
    """The normalized Phi~(t) = Phi(t) (t^2 + S^2) / S, S = max |s_j|. Same sign as Phi, limit Psi / S at t = inf."""
    S = np.max(np.abs(s))
    t = np.atleast_1d(t)
    return phi(s, r, t) * (t ** 2 + S ** 2) / S


def label(s, r):
    """(label, min Phi~, t at the min, Psi) of Theorem 4 with the tolerance of docs/K.md. t = inf stands for Psi."""
    S = float(np.max(np.abs(s)))
    psi = float(np.real(np.sum(r * s)))
    tt = np.concatenate([[0.0], T_GRID * S])
    f = phi_n(s, r, tt)
    i = int(np.argmin(f))
    fmin, tmin = float(f[i]), float(tt[i])
    if 0 < i < len(tt) - 1:
        lo, hi = tt[i - 1], tt[i + 1]
        o = minimize_scalar(lambda x: float(phi_n(s, r, x)[0]), bounds=(lo, hi), method="bounded",
                            options=dict(xatol=1e-12 * max(hi, 1e-300)))
        if o.fun < fmin:
            fmin, tmin = float(o.fun), float(o.x)
    if psi / S < fmin:
        fmin, tmin = psi / S, np.inf
    bound = TOL_LABEL * float(np.sum(np.abs(r)))
    lab = "a" if fmin > bound else ("b" if fmin < -bound else "boundary")
    return lab, fmin, tmin, psi


def H_first(p, th):
    return lambda z: p / (1.0 + z * th)


def H_allpass(t0, eps):
    if np.isinf(t0):
        return lambda z: (1.0 - eps * z) / (1.0 + eps * z)
    return lambda z: (z * z - eps * z + t0 * t0) / (z * z + eps * z + t0 * t0)


def dV_res(s, r, H):
    return float(np.real(np.sum(r * (H(s) - 1.0))))


# ---------------------------------------------------------------- one system: K5a, K5c, K5e
def check_system(B, D, S, X, h, T, chan, rng, full=True):
    from semcontrols.usedflow import _Spec, GRID
    s, r, deg = residues(B, D, X, h, T, chan)
    out = dict(degenerate=deg, n_s=int(len(s)), n_complex=int(np.sum(np.abs(s.imag) > 1e-9 * np.abs(s))))
    if deg:
        out["label"] = "degenerate"
        return out
    lab, fmin, tmin, psi = label(s, r)
    out.update(label=lab, phi_min=fmin, t_min=tmin, psi=psi, scale=float(np.max(np.abs(s))))
    if not full:
        return out
    sp = _Spec(B, D, S, X, h, T, chan, GRID)
    z = 1j * sp.w
    vt1 = float(sp.S1[sp.iT, sp.iT])
    varT = lambda H: float(sp.var_T(sp.functionals(H(z) - 1.0)[0]))
    # K5a: 3 first-order and 3 all-pass filters
    errs = []
    sc = out["scale"]
    for _ in range(3):
        H = H_first(rng.uniform(0.05, 0.95), np.exp(rng.uniform(np.log(0.01 / sc), np.log(100 / sc))))
        errs.append(abs(varT(H) - (vt1 - dV_res(s, r, H))) / abs(vt1))
    for _ in range(3):
        t0 = sc * np.exp(rng.uniform(np.log(0.01), np.log(10)))
        H = H_allpass(t0, t0 * rng.uniform(0.05, 1.0))
        errs.append(abs(varT(H) - (vt1 - dV_res(s, r, H))) / abs(vt1))
    out["k5a_err"] = float(max(errs))                              # docs/K.md: pass if <= 1e-4
    # K5c / K5e: the witness of case (b)
    if lab == "b":
        t0 = tmin                                                       # Phi(t0) < 0, or t0 = inf when Psi < 0
        if np.isinf(t0):
            eps_list = [f / sc for f in EPS_GRID]
        elif t0 == 0.0:
            eps_list = [f * float(np.min(np.abs(s))) for f in EPS_GRID]
        else:
            eps_list = [f * t0 for f in EPS_GRID]
        best = None
        for eps in eps_list:
            H = H_allpass(t0, eps)
            v = varT(H)
            if best is None or v < best[0]:
                best = (v, eps)
        out["witness_t0"] = float(t0) if np.isfinite(t0) else "inf"
        out["witness_eps"] = float(best[1])
        out["witness_dVar"] = float(best[0] - vt1)
        feas = None
        H0 = H_allpass(t0, best[1])
        for eta in ETA_GRID:
            H = (lambda H0_, e_: (lambda zz: (1 - e_) * H0_(zz)))(H0, eta)
            if varT(H) <= vt1:
                feas = eta
                l_w = float(sp.l_of(H(z) - 1.0))
                break
        out["witness_eta"] = feas
        if feas is not None:
            out["witness_l"] = l_w
    return out


# ---------------------------------------------------------------- J1 systems
def j1_system(fam, i):
    import e31_h_energy as e31
    sy = e31.family_h()[i] if fam == "H" else e31.draw_r(i)
    X = sy["X"]
    chan = np.array([x == sy["s"] for x in X])
    return sy, chan


def run_j1(fam, idx, full=True):
    rows = []
    for i in idx:
        sy, chan = j1_system(fam, i)
        rng = np.random.default_rng([4105, ord(fam), i])
        t0 = time.time()
        row = dict(fam=fam, i=int(i))
        row.update(check_system(sy["B"], sy["D"], sy["S"], sy["X"], sy["h"], sy["T"], chan, rng, full=full))
        row["sec"] = time.time() - t0
        rows.append(row)
    return rows


# ---------------------------------------------------------------- J3 networks (K5f)
def run_j3(k_lo, k_hi):
    import e35_j3_crn as e35
    rows = []
    for k in range(k_lo, k_hi):
        net = e35.draw(k)
        x = e35.steady(net)
        if x is None:
            rows.append(dict(k=k, ok=False)); continue
        s_, _, _ = e35.lna(net, x)
        if np.min(np.linalg.eigvalsh(s_.S)) <= 0:
            rows.append(dict(k=k, ok=False)); continue
        X, h, T = list(s_.agent), s_.env[0], s_.target[0]
        chan = np.array([a not in s_.target for a in X])
        B = np.asarray(s_.B, float)
        if not np.any(chan & (B[X, h] != 0)):
            rows.append(dict(k=k, ok=True, zero_channel=True)); continue
        row = dict(k=k, ok=True, zero_channel=False)
        row.update(check_system(B, np.asarray(s_.D, float), np.asarray(s_.S, float), X, h, T, chan, None, full=False))
        rows.append(row)
    return rows


# ---------------------------------------------------------------- the runner interface (cluster/run_cluster.py)
def tasks(smoke=False):
    out = []
    if smoke:
        out.append(dict(job="k5j1", name="k5j1_smoke", fam="H", idx=[0, 1, 2], cost=30))
        out.append(dict(job="k5j1", name="k5j1_smokeR", fam="R", idx=[0, 1, 2], cost=30))
        out.append(dict(job="k5j3", name="k5j3_smoke", lo=0, hi=20, cost=30))
        return out
    for a in range(0, 400, 50):
        out.append(dict(job="k5j1", name=f"k5j1_H_{a:04d}", fam="H", idx=list(range(a, a + 50)), cost=50 * 20))
    for a in range(0, 2000, 50):
        out.append(dict(job="k5j1", name=f"k5j1_R_{a:04d}", fam="R", idx=list(range(a, a + 50)), cost=50 * 20))
    for a in range(0, J3_N, J3_CHUNK):
        out.append(dict(job="k5j3", name=f"k5j3_{a:07d}", lo=a, hi=a + J3_CHUNK, cost=J3_CHUNK * 0.05))
    return out


def run_task(t):
    if t["job"] == "k5j1":
        return run_j1(t["fam"], t["idx"])
    return run_j3(t["lo"], t["hi"])


# ---------------------------------------------------------------- verdicts
def analyze(out_dir, e33_json, j3n_dir=None):
    out_dir = pathlib.Path(out_dir)
    rows = [r for f in sorted((out_dir / "k5j1").glob("*.json")) for r in json.loads(f.read_text())["result"]]
    e33 = {(r["fam"], r["i"]): r for r in json.loads(pathlib.Path(e33_json).read_text())["rows"]}
    help_rows = [r for r in rows if e33[(r["fam"], r["i"])]["helpful"]]
    is_one = lambda e: e["p_C"] >= 1 - 1e-9 and e["theta_C"] <= 1e-9
    res = {}
    errs = [r["k5a_err"] for r in help_rows if "k5a_err" in r]
    res["K5a"] = dict(max_err=max(errs) if errs else None, n=len(errs),
                      verdict="pass" if errs and max(errs) <= 1e-4 else "fail")
    a_rows = [r for r in help_rows if r["label"] == "a"]
    bad = [(r["fam"], r["i"]) for r in a_rows if not is_one(e33[(r["fam"], r["i"])])]
    res["K5b"] = dict(n_a=len(a_rows), n_a_not_one=len(bad), examples=bad[:10], verdict="pass" if not bad else "fail")
    b_rows = [r for r in help_rows if r["label"] == "b"]
    n_feas = sum(r.get("witness_eta") is not None for r in b_rows)
    res["K5c"] = dict(n_b=len(b_rows), n_feasible=n_feas,
                      verdict=("pass" if b_rows and n_feas >= 0.99 * len(b_rows) else ("n/a" if not b_rows else "fail")))
    cnt = lambda L: {k: sum(r["label"] == k for r in L) for k in ("a", "b", "boundary", "degenerate")}
    one_rows = [r for r in help_rows if is_one(e33[(r["fam"], r["i"])])]
    res["K5d"] = dict(helpful=cnt(help_rows), helpful_n=len(help_rows), H_one=cnt(one_rows), H_one_n=len(one_rows),
                      by_family={f: cnt([r for r in help_rows if r["fam"] == f]) for f in "HR"})
    better = 0
    for r in b_rows:
        e = e33[(r["fam"], r["i"])]
        if "witness_l" in r and r["witness_l"] < e["U_C"] + e["l0"] - 1e-12:
            better += 1
    res["K5e"] = dict(n_b_feasible=n_feas, n_witness_below_e33=better)
    if j3n_dir:
        net = {}
        j3n_files = glob.glob(str(pathlib.Path(j3n_dir) / "*.json"))
        if not j3n_files:
            raise SystemExit(f"no j3n results in {j3n_dir}: K5f needs the output of the j3n job of niche J "
                             "(python cluster/run_cluster.py --jobs j3n --out cluster_out_j)")
        for f in j3n_files:
            for r in json.load(open(f))["result"]:
                net[r["k"]] = r
        k3 = [r for f in sorted((out_dir / "k5j3").glob("*.json")) for r in json.loads(f.read_text())["result"]]
        use = [r for r in k3 if r.get("ok") and not r.get("zero_channel") and net.get(r["k"], {}).get("helpful")]
        a3 = [r for r in use if r["label"] == "a"]
        bad3 = [r["k"] for r in a3 if not (net[r["k"]]["p"] is not None and net[r["k"]]["p"] >= 1 - 1e-9
                                            and net[r["k"]]["theta"] <= 1e-9)]
        res["K5f"] = dict(n=len(use), counts=cnt(use), n_a_not_one=len(bad3), examples=bad3[:10],
                          verdict="pass" if not bad3 else "fail")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--j1", action="store_true")
    ap.add_argument("--analyze")
    ap.add_argument("--j3n", default=None)
    a = ap.parse_args()
    if a.smoke:
        t0 = time.time()
        for t in tasks(smoke=True):
            rows = run_task(t)
            print(t["name"], json.dumps(rows)[:1500])
        print(f"smoke done in {time.time() - t0:.1f} s")
    elif a.j1:
        from common import save_json
        rows = run_j1("H", range(400)) + run_j1("R", range(2000))
        out = ROOT / "cluster_out_k_local" / "k5j1"
        out.mkdir(parents=True, exist_ok=True)
        (out / "all.json").write_text(json.dumps(dict(result=rows)))
        res = analyze(out.parent, ROOT / "results" / "e33_j1_used_flow.json")
        save_json("e41_k5_criterion.json", res)
        print(json.dumps(res, indent=1))
    elif a.analyze:
        from common import save_json
        res = analyze(a.analyze, ROOT / "results" / "e33_j1_used_flow.json", a.j3n)
        save_json("e41_k5_criterion.json", res)
        print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
