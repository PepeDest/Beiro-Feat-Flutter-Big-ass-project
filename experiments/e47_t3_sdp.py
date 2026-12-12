"""T3 of docs/T3.md (rules written 2026-12-12, before this run): the causal problem of paper E as an SDP over delay-line
filters h(t) = sum_j h_j delta(t - j Dt), with |H| <= 1 as a linear matrix inequality (bounded real lemma).

    python experiments/e47_t3_sdp.py
"""
import json, pathlib, sys, time
import numpy as np
import cvxpy as cp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e30_e_coli as e30                                     # noqa: E402
import e40_e_exact as e40                                    # noqa: E402

P = e40.central()
MARGIN = 1.014
OM_GRID = np.geomspace(0.1, 10, 12)
DELTAS = [0.05, 0.1, 0.2, 0.3, 0.5]


def Khat(z):
    return (P["G"] / P["tau1"]) / ((1 / P["tau2"] + z) * (1 / P["tau1"] + 1 / P["tau2"] + z))


def world(kind, om=0.0):
    """Returns (S(w), c(j Dt)) for the signal: 'ou' (one rate, oscillation om = Omega/lambda) or 'two' (lam, 10 lam)."""
    lam = P["lam"]
    s2 = e30.G_MM ** 2 * P["a_v"]
    if kind == "ou":
        Om = om * lam
        S = lambda w: s2 * (lam / (lam ** 2 + (w - Om) ** 2) + lam / (lam ** 2 + (w + Om) ** 2))
        z = lam + 1j * Om
        c = lambda t: s2 * np.real(Khat(z) * np.exp(-z * t))
    else:
        S = lambda w: s2 * 0.5 * sum(2 * l / (l ** 2 + w ** 2) for l in (lam, 10 * lam)) / 1.0
        c = lambda t: s2 * 0.5 * sum(Khat(l) * np.exp(-l * t) for l in (lam, 10 * lam))
    return S, c


def gram(S, N, dt, wmax=400.0, dw=5e-4):
    """W_m = (1/2pi) int_0^inf w(om) cos(om dt m) d om, the Toeplitz entries of the information form."""
    w = np.arange(0, wmax, dw) + dw / 2
    _, K, Nn = e30.spectra(w, P)
    wt = S(w) * np.abs(K) ** 2 / Nn
    m = np.arange(N)
    r = np.array([np.sum(wt * np.cos(w * dt * mm)) * dw for mm in m]) / (2 * np.pi)
    W = r[np.abs(m[:, None] - m[None, :])]
    return W


def solve(S, c, delta, N=120, dt=1 / 6):
    W = gram(S, N, dt)
    cj = c(dt * np.arange(N))
    if cj[0] < 0:                    # Corollary 4.2: the sign of K is chosen so that V(1) > 0
        cj = -cj
    ev, V = np.linalg.eigh(W)
    R = (V * np.sqrt(np.clip(ev, 0, None))).T
    h = cp.Variable(N)
    Pm = cp.Variable((N - 1, N - 1), symmetric=True)
    n = N - 1
    C = cp.reshape(h[1:], (1, n), order="C")
    D = cp.reshape(h[0], (1, 1), order="C")
    # A is the shift matrix (A[i+1, i] = 1) and B = e_1, so A'PA = [[P[1:,1:], 0], [0, 0]], A'PB = (P[1:,0], 0) and
    # B'PB = P[0,0]. Slices keep the compiled problem small.
    z = np.zeros((1, 1))
    ApA = cp.bmat([[Pm[1:, 1:], np.zeros((n - 1, 1))], [np.zeros((1, n - 1)), z]])
    ApB = cp.bmat([[cp.reshape(Pm[1:, 0], (n - 1, 1), order="C")], [z]])
    M = cp.bmat([[Pm - ApA, -ApB, C.T],
                 [-ApB.T, 1 - cp.reshape(Pm[0, 0], (1, 1), order="C"), D],
                 [C, D, np.ones((1, 1))]])
    cons = [M >> 0, cj @ h >= (1 - delta) * cj[0]]
    prob = cp.Problem(cp.Minimize(cp.sum_squares(R @ h)), cons)
    t0 = time.time()
    prob.solve(solver=cp.CLARABEL)
    hv = np.asarray(h.value).ravel()
    om = np.linspace(0, np.pi / dt, 4001)
    Hmax = float(np.max(np.abs(np.exp(-1j * np.outer(om, dt * np.arange(N))) @ hv)))
    return dict(e=float(hv @ W @ hv / W[0, 0]), status=prob.status, sec=time.time() - t0, Hmax=Hmax,
                V_ratio=float(cj @ hv / cj[0]))


def main():
    res, v = {}, {}
    g = e30.Grid()
    # T3a
    rows = []
    for d in DELTAS:
        eC = float(e40.e_exact(P, d, g)[0])
        r = solve(*world("ou"), d)
        rows.append(dict(delta=d, e_C=eC, **r, rel=(r["e"] - eC) / eC))
        print("T3a", rows[-1], flush=True)
    res["T3a"] = rows
    v["T3a"] = "pass" if all(-1e-3 <= x["rel"] <= 0.02 for x in rows) else "fail"
    # T3b
    b1 = solve(*world("ou"), 0.0)
    b2 = solve(*world("two"), 0.0)
    res["T3b"] = dict(one_rate=b1, two_rates=b2)
    v["T3b"] = "pass" if min(b1["e"], b2["e"]) >= 1 - 1e-3 else "fail"
    print("T3b", res["T3b"], flush=True)
    # T3c / T3d
    rows = []
    for q in OM_GRID:
        r = solve(*world("ou", q), 0.0)
        rows.append(dict(om_over_lam=float(q), **r, wasted=1 - r["e"]))
        print("T3c", rows[-1], flush=True)
    res["T3c"] = rows
    below = [x for x in rows if x["om_over_lam"] < 0.95 * MARGIN]
    above = [x for x in rows if x["om_over_lam"] > 1.05 * MARGIN]
    v["T3c"] = "pass" if all(x["e"] >= 1 - 1e-3 for x in below) and all(x["e"] < 1 - 1e-3 for x in above) else "fail"
    v["T3d"] = "descriptive"
    # T3e
    rows = []
    for N, dt in ((60, 1 / 3), (200, 0.1)):
        a = solve(*world("ou"), 0.2, N, dt)
        d = solve(*world("ou", OM_GRID[-1]), 0.0, N, dt)
        rows.append(dict(N=N, dt=dt, e_T3a_02=a["e"], e_T3d_max=d["e"]))
        print("T3e", rows[-1], flush=True)
    base_a = [x for x in res["T3a"] if x["delta"] == 0.2][0]["e"]
    base_d = res["T3c"][-1]["e"]
    res["T3e"] = dict(rows=rows, max_rel_change=max(max(abs(x["e_T3a_02"] - base_a) / base_a,
                                                        abs(x["e_T3d_max"] - base_d) / base_d) for x in rows))
    v["T3e"] = "descriptive"
    out = dict(rules="docs/T3.md", verdicts=v, results=res)
    (ROOT / "results" / "e47_t3_sdp.json").write_text(json.dumps(out, indent=1, default=float))
    print(v)


if __name__ == "__main__":
    main()
