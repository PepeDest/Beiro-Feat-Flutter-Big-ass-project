"""K3p of docs/K3.md (rules written 2026-12-12, before this run): wasted bits for P. putida.

Model parameters: Table 1 of Theves, Taktikos, Zaburdaev, Stark and Beta, EPL 109, 28007 (2015). "bulk" are the values
of their 2013 paper (free cells), "confined" are cells in a 10 um channel. Run times have a gamma distribution with
shape k and mean tau. Kernel and noise: paper E, time constants scaled by f (as in e49_k3.py).

    python experiments/e49b_k3p.py
"""
import json, pathlib, sys, time
import numpy as np
from scipy.integrate import quad

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e49_k3 as k3                                          # noqa: E402

ENV = dict(bulk=dict(p=0.67, alpha=-0.95, v1=19.4, v2=38.3, tau=1.50, Dr=0.023),
           confined=dict(p=0.86, alpha=-0.98, v1=30.8, v2=49.9, tau=1.04, Dr=0.091))
MAIN = ("confined", "A", 3)
TOL = 1e-9


# ---------------------------------------------------------------- model
def betas(env, variant):
    e = ENV[env]
    return e["alpha"], (-e["alpha"] if variant == "A" else e["alpha"] + 2 * e["p"])


def G_terms(x, k, tau):
    """G_x(t) = E[x^N(t)] for a stationary renewal process with gamma(k, tau/k) run times: sum of a_m exp(r_m t)."""
    th = tau / k
    mag, arg = abs(x) ** (1 / k), (np.pi if x < 0 else 0.0)
    out = []
    for m in range(k):
        q = mag * np.exp(1j * (arg + 2 * np.pi * m) / k)
        r = (q - 1) / th
        a = (1 - x) ** 2 * q / (x * tau ** 2 * r ** 2)
        out.append((complex(a), complex(r)))
    return out


def world(env, variant, k):
    """Terms (a, s, 0) of C(t)/C(0) = sum a exp(-s t)."""
    e = ENV[env]
    vb, dv = (e["v1"] + e["v2"]) / 2, (e["v2"] - e["v1"]) / 2
    xa, xb = betas(env, variant)
    c0 = vb ** 2 + dv ** 2
    terms = []
    for wgt, x in ((vb ** 2 / c0, xa), (dv ** 2 / c0, xb)):
        for a, r in G_terms(x, k, e["tau"]):
            terms.append((wgt * a, -r + 2 * e["Dr"], 0))
    return terms


def C_t(terms, t):
    return np.real(sum(a * np.exp(-s * t) for a, s, m in terms))


def dip(env, k):
    """First negative minimum of the directional autocorrelation exp(-2 Dr t) G_alpha(t)."""
    e = ENV[env]
    t = np.arange(0, 20, 1e-3)
    d = np.real(sum(a * np.exp(r * t) for a, r in G_terms(e["alpha"], k, e["tau"]))) * np.exp(-2 * e["Dr"] * t)
    neg = np.where(d < 0)[0]
    if len(neg) == 0:
        return None
    i = neg[0]
    while i + 1 < len(d) and d[i + 1] < d[i]:
        i += 1
    return dict(t=float(t[i]), depth=float(d[i]))


# ---------------------------------------------------------------- labels (Theorem 4, exact sign of Phi)
def label(terms, f=1.0, grid=False):
    V1 = float(k3.c_of(terms, 0.0, f))
    sgn = 1.0 if V1 > 0 else -1.0
    s = np.array([t[1] for t in terms], dtype=complex)
    b = np.array([t[0] * k3.Khat(t[1], f) * sgn for t in terms], dtype=complex)
    bs = b * s
    Psi = float(np.real(bs.sum()))
    # A(u) = sum_j b_j s_j prod_{i != j} (s_i^2 + u), a real polynomial in u (highest power first)
    A = np.zeros(len(s), dtype=complex)
    for j in range(len(s)):
        pj = np.array([1.0 + 0j])
        for i in range(len(s)):
            if i != j:
                pj = np.convolve(pj, [1.0, s[i] ** 2])
        A[-len(pj):] += bs[j] * pj
    imag_rel = float(np.max(np.abs(A.imag)) / max(np.max(np.abs(A.real)), 1e-300))
    A = A.real
    Phi = lambda u: float(np.real(np.sum(bs / (s ** 2 + u))))
    roots = np.roots(A) if len(A) > 1 else np.array([])
    pos = np.sort([r.real for r in roots if abs(r.imag) <= 1e-9 * max(abs(r), 1e-300) and r.real > 0])
    test_u = [0.0] + [0.5 * (pos[i] + pos[i + 1]) for i in range(len(pos) - 1)] + ([2 * pos[-1]] if len(pos) else [])
    Phi_min = min(Phi(u) for u in test_u)
    tol_phi = TOL * float(np.max(np.abs(bs) / np.abs(s) ** 2))
    tol_psi = TOL * float(np.max(np.abs(bs)))
    if Phi_min < -tol_phi or Psi < -tol_psi:
        lab = "wasted"
    elif Phi_min > tol_phi and Psi > tol_psi:
        lab = "every bit counts"
    else:
        lab = "boundary"
    out = dict(label=lab, Phi0=Phi(0.0), Phi_min=Phi_min, Psi=Psi, V1=V1, pos_roots_u=[float(x) for x in pos],
               A_imag_rel=imag_rel)
    if grid:
        tg = np.geomspace(1e-4, 1e4, 20001)
        ph = np.array([Phi(u) for u in tg ** 2])
        out["grid_Phi_min"] = float(ph.min())
        out["grid_t_at_min"] = float(tg[np.argmin(ph)])
        out["grid_label_agrees"] = bool((ph.min() < -tol_phi or Psi < -tol_psi) == (lab == "wasted"))
    return out


def boundaries(terms_fn, lo=0.01, hi=100.0, n=81):
    fg = np.geomspace(lo, hi, n)
    labs = [label(terms_fn(), float(f))["label"] for f in fg]
    fs = []
    for i in range(n - 1):
        if labs[i] != labs[i + 1]:
            a, b, la = np.log(fg[i]), np.log(fg[i + 1]), labs[i]
            for _ in range(60):
                m = 0.5 * (a + b)
                if label(terms_fn(), float(np.exp(m)))["label"] == la:
                    a = m
                else:
                    b = m
            fs.append(dict(f_star=float(np.exp(0.5 * (a + b))), below=labs[i], above=labs[i + 1]))
    return fs, labs


# ---------------------------------------------------------------- checks
def V_quad(terms, H, f):
    g = lambda w: float(np.real(k3.Khat(1j * w, f) * H(1j * w)) * k3.S_of(terms, w))
    pts = [0, 1e-3, 1e-2, 1e-1, 1, 10, 100, 1e3, 1e4]
    tot = sum(quad(g, pts[i], pts[i + 1], epsrel=1e-12, epsabs=0, limit=500)[0] for i in range(len(pts) - 1))
    tot += quad(g, pts[-1], np.inf, epsrel=1e-12, epsabs=0, limit=500)[0]
    return tot / np.pi


def simulate(env, variant, k, T=2e5, dt=0.01, seed=20261214, drop=100.0, maxlag=6.0, chunk=10 ** 6):
    e = ENV[env]
    rng = np.random.default_rng(seed)
    th = e["tau"] / k
    nrun = int(1.3 * T / e["tau"]) + 1000
    runs = rng.gamma(k, th, size=nrun)
    starts = np.concatenate([[0.0], np.cumsum(runs)])
    assert starts[-1] > T + drop
    sp = np.array([e["v1"], e["v2"]])
    xa = e["alpha"]
    if variant == "A":
        turn = rng.choice([-1, 1], size=nrun) * np.arccos(xa)
        flip = np.ones(nrun, dtype=bool)
    else:
        rev = rng.random(nrun) < e["p"]
        co = (xa + e["p"]) / (1 - e["p"])
        turn = np.where(rev, np.pi, rng.choice([-1, 1], size=nrun) * np.arccos(co))
        flip = rev
    turn[0], flip[0] = 0.0, False
    cum_turn = np.cumsum(turn)
    spd_idx = (rng.integers(2) + np.cumsum(flip)) % 2
    L = int(round(maxlag / dt))
    lags = np.arange(0, L + 1, 10)
    acc = np.zeros(len(lags)); cnt = np.zeros(len(lags))
    ntot = int((T + drop) / dt)
    i0 = int(drop / dt)
    phi_last = 0.0
    tail_vx = tail_vy = None
    for c0 in range(0, ntot, chunk):
        idx = np.arange(c0, min(c0 + chunk, ntot))
        t = idx * dt
        run = np.searchsorted(starts, t, side="right") - 1
        dphi = rng.normal(0, np.sqrt(4 * e["Dr"] * dt), size=len(idx))
        diff = phi_last + np.cumsum(dphi)
        phi_last = diff[-1]
        ang = diff + cum_turn[run]
        v = sp[spd_idx[run]]
        vx, vy = v * np.cos(ang), v * np.sin(ang)
        keep = idx >= i0
        vx, vy = vx[keep], vy[keep]
        if tail_vx is not None:
            vx = np.concatenate([tail_vx, vx]); vy = np.concatenate([tail_vy, vy])
            off = len(tail_vx)
        else:
            off = 0
        for j, lg in enumerate(lags):
            a0 = max(off - lg, 0)
            if len(vx) - lg - a0 <= 0:
                continue
            acc[j] += np.sum(vx[a0:len(vx) - lg] * vx[a0 + lg:] + vy[a0:len(vx) - lg] * vy[a0 + lg:])
            cnt[j] += len(vx) - lg - a0
        tail_vx, tail_vy = vx[-L:], vy[-L:]
    Cs = acc / cnt
    return lags * dt, Cs / Cs[0]


# ---------------------------------------------------------------- main
def main():
    t_start = time.time()
    res, v = {}, {}
    models = [(env, var, k) for env in ENV for var in ("A", "B") for k in (1, 2, 3)]
    key = lambda m: f"{m[0]}_{m[1]}_k{m[2]}"
    W = {key(m): world(*m) for m in models}

    # K3p-a
    g0 = {key(m): float(abs(C_t(W[key(m)], 0.0) - 1.0)) for m in models}
    Gx0 = {f"{key(m)}_x{i}": float(abs(sum(a for a, r in G_terms(x, m[2], ENV[m[0]]["tau"])) - 1))
           for m in models for i, x in enumerate(betas(m[0], m[1]))}
    rows = []
    Hap = lambda s: (s - 0.05) / (s + 0.05)
    Hap_d = lambda s: 0.1 / (s + 0.05) ** 2
    for m in models:
        if m[2] == 1:
            continue
        for f in (0.3, 1.0, 3.0):
            V1c = k3.V_closed(W[key(m)], lambda s: 1.0 + 0 * s, lambda s: 0 * s, f)
            for name, H, Hd in (("one", lambda s: 1.0 + 0 * s, lambda s: 0 * s), ("allpass", Hap, Hap_d)):
                vc = k3.V_closed(W[key(m)], H, Hd, f)
                vq = V_quad(W[key(m)], H, f)
                rows.append(dict(model=key(m), f=f, H=name, closed=vc, quad=vq,
                                 rel=abs(vc - vq) / max(abs(vc), 1e-3 * abs(V1c))))
    print("K3p-a integrals done", max(r["rel"] for r in rows), flush=True)
    lag, Csim = simulate(*MAIN)
    Cth = C_t(W[key(MAIN)], lag)
    sim_diff = float(np.max(np.abs(Csim - Cth)))
    res["K3p_a"] = dict(G0_err_max=max(max(g0.values()), max(Gx0.values())), G0_err=Gx0, integral=rows,
                        sim=dict(lag=lag.tolist(), C_sim=Csim.tolist(), C_theory=Cth.tolist(), max_diff=sim_diff))
    v["K3p_a"] = "pass" if (res["K3p_a"]["G0_err_max"] <= 1e-12 and all(r["rel"] <= 1e-6 for r in rows)
                            and sim_diff <= 0.02) else "fail"
    print("K3p-a", v["K3p_a"], res["K3p_a"]["G0_err_max"], max(r["rel"] for r in rows), sim_diff, flush=True)

    # K3p-b
    fg = np.geomspace(0.01, 100, 41)
    exp_labels = {key(m): [label(W[key(m)], float(f))["label"] for f in fg] for m in models if m[2] == 1}
    sd_b = k3.solve(W["bulk_A_k1"], 1.0)
    res["K3p_b"] = dict(f_grid=fg.tolist(), labels=exp_labels, sdp_bulk_A_k1=sd_b)
    v["K3p_b"] = "pass" if (all(l == "every bit counts" for ls in exp_labels.values() for l in ls)
                            and sd_b["e"] >= 1 - 1e-3) else "fail"
    print("K3p-b", v["K3p_b"], sd_b, flush=True)

    # K3p-1
    lab = label(W[key(MAIN)], 1.0, grid=True)
    res["K3p_1"] = dict(model=key(MAIN), terms=[(str(a), str(s)) for a, s, m in W[key(MAIN)]], **lab)
    v["K3p_1"] = lab["label"]
    print("K3p-1", res["K3p_1"], flush=True)

    # K3p-2
    sd = k3.solve(W[key(MAIN)], 1.0)
    res["K3p_2"] = sd
    v["K3p_2"] = "agree" if (sd["e"] < 1 - 1e-3) == (lab["label"] == "wasted") else "do not agree"
    print("K3p-2", sd, v["K3p_2"], flush=True)

    # K3p-3
    tab = {}
    for m in models:
        fs, labs = boundaries(lambda m=m: W[key(m)])
        l1 = label(W[key(m)], 1.0, grid=True)
        tab[key(m)] = dict(label_f1=l1["label"], Phi0=l1["Phi0"], Phi_min=l1["Phi_min"], Psi=l1["Psi"],
                           grid_label_agrees=l1["grid_label_agrees"], f_star=fs, dip=dip(m[0], m[2]))
        print("K3p-3", key(m), tab[key(m)], flush=True)
    res["K3p_3"] = tab
    v["K3p_3"] = "descriptive"

    # K3p-4
    sz = []
    for mk, f in ((key(MAIN), 3.0), ("bulk_A_k3", 1.0), ("bulk_A_k3", 3.0)):
        r = k3.solve(W[mk], f)
        sz.append(dict(model=mk, f=f, label=label(W[mk], f)["label"], **r, wasted=1 - r["e"]))
        print("K3p-4", sz[-1], flush=True)
    sz.append(dict(model=key(MAIN), f=1.0, label=lab["label"], **sd, wasted=1 - sd["e"]))
    res["K3p_4"] = sz
    v["K3p_4"] = "descriptive"

    out = dict(rules="docs/K3.md, section K3p", params=dict(ENV=ENV, MAIN=MAIN, N=k3.N_SDP, dt=k3.DT_SDP, P=k3.P),
               verdicts=v, results=res, seconds=time.time() - t_start)
    (ROOT / "results" / "e49b_k3p.json").write_text(json.dumps(out, indent=1, default=float))
    print(v)


if __name__ == "__main__":
    main()
