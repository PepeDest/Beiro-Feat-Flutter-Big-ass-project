"""K3 of docs/K3.md (rules written 2026-12-12, before this run): wasted bits for a run-reverse-flick swimmer.

The signal is the velocity along a shallow gradient. Its autocovariance comes from the random-walk model of Taktikos,
Stark and Zaburdaev, PLoS ONE 8, e81936 (2013), Eqs. (7), (12), (20) and (21). The kernel and the noise are those of
paper E (one median E. coli cell, Table S1 of Mattingly et al. 2021), with the time constants tau1 and tau2 scaled by f.

    python experiments/e49_k3.py            (all rules)
    python experiments/e49_k3.py smoke      (one SDP solve on the E. coli control, for timing only)
"""
import json, pathlib, sys, time
import numpy as np
import scipy.sparse as sps
import cvxpy as cp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e40_e_exact as e40                                    # noqa: E402

P = e40.central()
# Taktikos et al. 2013, section "Comparison of the diffusion coefficient": E. coli v = 19 um/s, t_run = 1 s,
# alpha = <cos phi> = 0.33. V. alginolyticus v = 45 um/s, t_run = 0.3 s. D_r = 0.2 rad^2/s for both, t_rot = 1/(2 D_r).
TAK = dict(ecoli_trun=1.0, ecoli_alpha=0.33, valg_trun=0.3, Dr=0.2)
N_SDP, DT_SDP = 120, 0.05
TOL = 1e-9


# ---------------------------------------------------------------- kernel (paper E, time constants scaled by f)
def Khat(z, f=1.0):
    t1, t2 = P["tau1"] * f, P["tau2"] * f
    return (P["G"] / t1) / ((1 / t2 + z) * (1 / t1 + 1 / t2 + z))


def Khat_d(z, f=1.0):
    t1, t2 = P["tau1"] * f, P["tau2"] * f
    return -Khat(z, f) * (1 / (1 / t2 + z) + 1 / (1 / t1 + 1 / t2 + z))


def noise(w):
    return 2 * P["D_n"] / (1 / P["tau_n"] ** 2 + w ** 2)


# ---------------------------------------------------------------- worlds
# Each world is a list of terms (a, s, m): a * tau^m * exp(-s tau) for tau >= 0, m in {0, 1}. The scale of C_s does not
# change any label or e_N, so sigma^2 = 1.
def world_ou(lam):
    return [(1.0, lam, 0)]


def world_rrf(trun, Dr):
    """Run-reverse-flick with one run time, Eq. (21) times exp(-tau/t_rot): (1 - tau/(2 t_run)) exp(-kappa tau)."""
    kap = 1 / trun + 2 * Dr
    return [(1.0, kap, 0), (-1 / (2 * trun), kap, 1)]


def world_rrf2(tr, tf, Dr):
    """Run-reverse-flick with run times tr (after a reversal) and tf (after a flick), Eq. (20)."""
    den = (tf - tr) * (tf + tr)
    return [(tf * (tf - 2 * tr) / den, 1 / tf + 2 * Dr, 0), (-tr * (tr - 2 * tf) / den, 1 / tr + 2 * Dr, 0)]


def C_of(terms, tau):
    return sum(a * tau ** m * np.exp(-s * tau) for a, s, m in terms)


def S_of(terms, w):
    """Two-sided spectrum: S(w) = 2 Re int_0^inf C(tau) exp(-i w tau) d tau."""
    z = 1j * w
    return 2 * np.real(sum(a / (s + z) if m == 0 else a / (s + z) ** 2 for a, s, m in terms))


def c_of(terms, t, f=1.0):
    """c(t) = int_0^inf k(u) C(u + t) du, in closed form."""
    out = 0.0
    for a, s, m in terms:
        if m == 0:
            out = out + a * np.exp(-s * t) * Khat(s, f)
        else:
            out = out + a * np.exp(-s * t) * (t * Khat(s, f) - Khat_d(s, f))
    return np.real(out)


def V_closed(terms, Hhat, Hhat_d, f=1.0):
    """V(H) = int_0^inf (k * h)(u) C(u) du = sum a (K H)^(m)(s) (-1)^m."""
    v = 0.0
    for a, s, m in terms:
        if m == 0:
            v += a * Khat(s, f) * Hhat(s)
        else:
            v += -a * (Khat_d(s, f) * Hhat(s) + Khat(s, f) * Hhat_d(s))
    return float(np.real(v))


# ---------------------------------------------------------------- labels
def label(terms, f=1.0):
    """Theorem 4 of docs/K.md, with the double-pole form of docs/K3.md. Returns (label, Phi0, Psi, V1)."""
    V1 = float(c_of(terms, 0.0, f))
    sgn = 1.0 if V1 > 0 else -1.0
    if len(terms) == 2 and terms[1][2] == 1:            # run-reverse-flick, one run time
        kap, A = terms[0][1], -terms[1][0]              # C = exp(-kap tau) (1 - A tau), A = 1/(2 t_run)
        K = Khat(kap, f) * sgn
        Phi0 = sgn * V1 / kap - A * K / kap ** 2        # (kap^2 + t^2)^2 Phi(t) at t = 0, divided by kap^4
        Psi = sgn * V1 * kap + A * K
    else:                                               # simple poles: b_j = a_j K(s_j)
        b = [(a * Khat(s, f) * sgn, s) for a, s, m in terms]
        Phi0 = sum(bj / sj for bj, sj in b)
        Psi = sum(bj * sj for bj, sj in b)
    scale = max(abs(Phi0), abs(Psi), 1e-300)
    if min(Phi0, Psi) < -TOL * scale:
        lab = "wasted"
    elif min(Phi0, Psi) > TOL * scale:
        lab = "every bit counts"
    else:
        lab = "boundary"
    return lab, float(Phi0), float(Psi), V1


# ---------------------------------------------------------------- frequency-integral check (K3a)
def V_integral(terms, H, f=1.0, wmax=2e4, n=4_000_001):
    """V(H) = (1/2pi) int Re[K(iw) H(iw)] S(w) dw over the real line (= (1/pi) int_0^inf)."""
    w = np.linspace(0, wmax, n)
    K = Khat(1j * w, f)
    y = np.real(K * H(1j * w)) * S_of(terms, w)
    return float(np.trapezoid(y, w) / np.pi)


# ---------------------------------------------------------------- SDP (trace form, as in e47b)
def gram(terms, N, dt, f=1.0, wmax=400.0, dw=5e-4):
    w = np.arange(0, wmax, dw) + dw / 2
    wt = S_of(terms, w) * np.abs(Khat(1j * w, f)) ** 2 / noise(w)
    m = np.arange(N)
    r = np.array([np.sum(wt * np.cos(w * dt * mm)) * dw for mm in m]) / (2 * np.pi)
    return r[np.abs(m[:, None] - m[None, :])]


def solve(terms, f=1.0, delta=0.0, N=N_SDP, dt=DT_SDP):
    W = gram(terms, N, dt, f)
    cj = c_of(terms, dt * np.arange(N), f)
    if cj[0] < 0:
        cj = -cj
    ev, V = np.linalg.eigh(W)
    R = (V * np.sqrt(np.clip(ev, 0, None))).T
    X = cp.Variable((N + 1, N + 1), PSD=True)
    h = X[:N, N]
    rows, cols = [], []
    for k in range(N):
        for i in range(N - k):
            rows.append(k)
            cols.append((i + k) * (N + 1) + i)
    T = sps.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, (N + 1) ** 2))
    e1 = np.zeros(N); e1[0] = 1.0
    cons = [T @ cp.vec(X, order="F") == e1, X[N, N] == 1, cj @ h >= (1 - delta) * cj[0]]
    prob = cp.Problem(cp.Minimize(cp.sum_squares(R @ h)), cons)
    t0 = time.time()
    prob.solve(solver=cp.CLARABEL)
    hv = np.asarray(X.value[:N, N]).ravel()
    om = np.linspace(0, np.pi / dt, 8001)
    Hmax = float(np.max(np.abs(np.exp(-1j * np.outer(om, dt * np.arange(N))) @ hv)))
    return dict(e=float(hv @ W @ hv / W[0, 0]), status=prob.status, sec=time.time() - t0, Hmax=Hmax,
                V_ratio=float(cj @ hv / cj[0]))


# ---------------------------------------------------------------- main
def lam_ecoli_tak():
    return (1 - TAK["ecoli_alpha"]) / TAK["ecoli_trun"] + 2 * TAK["Dr"]


def boundary_f(trun, Dr, lo=0.01, hi=100.0):
    """The kernel scale f* where the label of the run-reverse-flick world changes, by bisection on log f."""
    g = lambda f: label(world_rrf(trun, Dr), f)[1]
    if g(lo) * g(hi) > 0:
        return None
    a, b = np.log(lo), np.log(hi)
    for _ in range(200):
        m = 0.5 * (a + b)
        a, b = (m, b) if g(np.exp(a)) * g(np.exp(m)) > 0 else (a, m)
    return float(np.exp(0.5 * (a + b)))


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "smoke":
        print(solve(world_ou(P["lam"])))
        return
    res, v = {}, {}
    valg = world_rrf(TAK["valg_trun"], TAK["Dr"])

    # K3a: closed form against the frequency integral, and the all-pass witness
    rng = np.random.default_rng(20261213)
    rows = []
    for f in (0.3, 1.0, 3.0, 10.0):
        eps = 0.05
        Hap = lambda s, e=eps: (s - e) / (s + e)
        Hap_d = lambda s, e=eps: 2 * e / (s + e) ** 2
        p = rng.uniform(0.5, 5.0)
        Hlp = lambda s, p=p: p / (s + p)
        Hlp_d = lambda s, p=p: -p / (s + p) ** 2
        for name, H, Hd in (("one", lambda s: 1.0 + 0 * s, lambda s: 0 * s), ("allpass", Hap, Hap_d),
                            ("lowpass", Hlp, Hlp_d)):
            vc = V_closed(valg, H, Hd, f)
            vi = V_integral(valg, H, f)
            rows.append(dict(f=f, H=name, closed=vc, integral=vi, rel=abs(vc - vi) / max(abs(vc), 1e-3 * abs(
                V_closed(valg, lambda s: 1.0, lambda s: 0.0, f)))))
    wit = []
    for f in (0.3, 1.0, 3.0, 10.0):
        lab = label(valg, f)[0]
        V1 = V_closed(valg, lambda s: 1.0, lambda s: 0.0, f)
        ok = []
        for eps in (1e-3, 1e-2):
            Vw = V_closed(valg, lambda s, e=eps: (s - e) / (s + e), lambda s, e=eps: 2 * e / (s + e) ** 2, f)
            ok.append(Vw > V1)
        wit.append(dict(f=f, label=lab, witness_raises_V=ok))
    res["K3a"] = dict(integral=rows, witness=wit)
    v["K3a"] = "pass" if (all(r["rel"] <= 1e-6 for r in rows)
                          and all(all(w["witness_raises_V"]) == (w["label"] == "wasted") for w in wit)) else "fail"
    print("K3a", v["K3a"], max(r["rel"] for r in rows), wit, flush=True)

    # K3b: the E. coli controls (one decay rate) in the label and in the SDP
    ctrl = {}
    for name, lam in (("ecoli_paperE", P["lam"]), ("ecoli_taktikos", lam_ecoli_tak())):
        lab = label(world_ou(lam))
        sd = solve(world_ou(lam))
        ctrl[name] = dict(lam=lam, label=lab[0], Phi0=lab[1], Psi=lab[2], sdp=sd)
        print("K3b", name, ctrl[name], flush=True)
    res["K3b"] = ctrl
    v["K3b"] = "pass" if all(c["label"] == "every bit counts" and c["sdp"]["e"] >= 1 - 1e-3
                             for c in ctrl.values()) else "fail"

    # K3-1: the main label
    lab = label(valg, 1.0)
    res["K3_1"] = dict(label=lab[0], Phi0=lab[1], Psi=lab[2], V1=lab[3], kappa=valg[0][1],
                       ratio_Phi0_over_V1_by_kappa=lab[1] / (lab[3] / valg[0][1]))
    v["K3_1"] = lab[0]
    print("K3-1", res["K3_1"], flush=True)

    # K3-2: the SDP at the main point agrees with the label
    sd = solve(valg, 1.0)
    res["K3_2"] = sd
    agree = (sd["e"] < 1 - 1e-3) == (lab[0] == "wasted")
    v["K3_2"] = "agree" if agree else "do not agree"
    print("K3-2", sd, v["K3_2"], flush=True)

    # K3-3: scans (descriptive)
    fgrid = np.geomspace(0.1, 10, 41)
    scan = {}
    for Dr in (0.0, 0.1, 0.2, 0.4):
        w = world_rrf(TAK["valg_trun"], Dr)
        scan[str(Dr)] = dict(f_star=boundary_f(TAK["valg_trun"], Dr),
                             labels=[label(w, float(f))[0] for f in fgrid])
    ratio = np.geomspace(0.5, 2.0, 13)
    rr = []
    for q in ratio:                                     # tr / tf = q at a mean run time of 0.3 s
        tf = 2 * 0.3 / (1 + q); tr = q * tf
        if abs(q - 1) < 1e-12:
            w = valg
        else:
            w = world_rrf2(tr, tf, TAK["Dr"])
        rr.append(dict(tr_over_tf=float(q), tr=tr, tf=tf, label=label(w, 1.0)[0]))
    res["K3_3"] = dict(f_grid=fgrid.tolist(), by_Dr=scan, run_time_ratio=rr)
    v["K3_3"] = "descriptive"
    print("K3-3", {k: s["f_star"] for k, s in scan.items()}, [r["label"] for r in rr], flush=True)

    # K3-4: the size of the waste (descriptive)
    sz = []
    for f in (0.3, 3.0, 10.0):
        r = solve(valg, f)
        sz.append(dict(f=f, label=label(valg, f)[0], **r, wasted=1 - r["e"]))
        print("K3-4", sz[-1], flush=True)
    sz.append(dict(f=1.0, label=lab[0], **sd, wasted=1 - sd["e"]))
    r0 = solve(world_rrf(TAK["valg_trun"], 0.0), 1.0)
    res["K3_4"] = dict(valg=sorted(sz, key=lambda x: x["f"]),
                       valg_Dr0=dict(label=label(world_rrf(TAK["valg_trun"], 0.0), 1.0)[0], **r0, wasted=1 - r0["e"]))
    v["K3_4"] = "descriptive"
    print("K3-4 Dr=0", res["K3_4"]["valg_Dr0"], flush=True)

    out = dict(rules="docs/K3.md", params=dict(P=P, TAK=TAK, N=N_SDP, dt=DT_SDP), verdicts=v, results=res)
    (ROOT / "results" / "e49_k3.json").write_text(json.dumps(out, indent=1, default=float))
    print(v)


if __name__ == "__main__":
    main()
