"""Niche E, part 2, rule E7 (docs/E2.md, addendum): the exact causal optimum of Theorem 3 for the E. coli pathway.
For an OU signal, the best causal garbling with |H| <= 1 and V(H) >= (1 - delta) V(1) is the outer function with
modulus u = min(1, sqrt(mu P / (2 w))), P the Poisson kernel at lambda and w = S |K|^2 / N."""
import json, pathlib, sys, time
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from e30_e_coli import P0, Grid, spectra  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RES = ROOT / "results"
DELTAS = [1e-3, 1e-2, 0.05, 0.1, 0.2]


def central(**kw):
    p = {k: v for k, (v, s) in P0.items()}
    p.update(kw)
    return p


def poisson(w, lam):
    return lam / (np.pi * (lam ** 2 + w ** 2))


def modulus(w, p, delta, q=None):
    """u(w) of Theorem 3, with mu set by sum q P log u = log(1 - delta). q: weights of a full-line integral."""
    S, K, N = spectra(w, p)
    wt = S * np.abs(K) ** 2 / N
    P = poisson(w, p["lam"])
    u_of = lambda mu: np.minimum(1.0, np.sqrt(mu * P / (2 * wt)))
    g = lambda mu: float((q * P * np.log(u_of(mu))).sum()) - np.log(1 - delta)
    lo, hi = -300.0, 300.0                      # bisection on log mu
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if g(np.exp(mid)) < 0 else (lo, mid)
    return u_of(np.exp(hi)), wt, P


def e_exact(p, delta, grid):
    u, wt, P = modulus(grid.w, p, delta, grid.q)
    e = float((grid.q * u ** 2 * wt).sum() / (grid.q * wt).sum())
    below = grid.w[u < 0.5]
    return e, (float(below.min()), float(below.max())) if len(below) else None, float((grid.q * P).sum())


def check_outer(p, delta, M=2 ** 20, W=1e4):
    """E7b: build the minimum-phase filter from u by the cepstrum on a uniform grid and return V(H)/V(1)."""
    k = np.fft.fftfreq(M, d=1.0 / M)            # 0, 1, ..., M/2-1, -M/2, ..., -1
    dw = 2 * W / M
    w = k * dw
    aw = np.abs(w)
    # mu from the full-line uniform grid, so that the constraint holds on this grid
    q = np.full(M, dw)
    u, _, _ = modulus(aw, p, delta, q)
    L = np.log(u)
    c = np.fft.ifft(L).real
    cm = np.zeros(M)
    cm[0] = c[0]
    cm[1:M // 2] = 2 * c[1:M // 2]
    cm[M // 2] = c[M // 2]
    H = np.exp(np.fft.fft(cm))
    S, K, N = spectra(aw, p)
    K = np.where(w >= 0, K, np.conj(K))         # K(-w) = conj K(w)
    V = lambda HH: float((np.real(K * HH) * S).sum() * dw / (2 * np.pi))
    return V(H) / V(np.ones(M)), float(np.abs(np.abs(H) - u).max())


def main():
    t0 = time.time()
    g = Grid()
    p = central()
    e39 = json.loads((RES / "e39_e_causal.json").read_text())
    fam = {r["delta"]: r for r in e39["E5"]}
    rows, ok_a, ok_b = [], True, True
    for dl in DELTAS:
        e, band, pint = e_exact(p, dl, g)
        ratio, moddev = check_outer(p, dl)
        r = dict(delta=dl, eC_exact=e, u_below_half=band, P_integral=pint, eC_families=fam[dl]["eC"],
                 eZ=fam[dl]["eZ"], eA=fam[dl]["eA"], V_ratio_outer=ratio, mod_dev=moddev)
        ok_a &= e <= fam[dl]["eC"] * (1 + 1e-6)
        ok_b &= abs(ratio - (1 - dl)) <= 0.01 * (1 - dl)
        rows.append(r)
    d7 = []
    for t1 in (0.01, 0.05, 0.22):
        q = central(tau1=t1)
        d7.append(dict(tau1=t1, **{f"eC_{dl}": e_exact(q, dl, g)[0] for dl in (0.01, 0.1)}))
    v = dict(E7a="pass" if ok_a else "fail", E7b="pass" if ok_b else "fail")
    out = dict(verdicts=v, E7=rows, E7d=d7, seconds=time.time() - t0)
    (RES / "e40_e_exact.json").write_text(json.dumps(out, indent=1))
    L = ["# E40: the exact causal optimum (Theorem 3, rule E7)", "", "Rules: docs/E2.md (addendum).", "",
         f"E7a (closed form below the families for all δ): {v['E7a']}. E7b (outer filter meets the constraint within 1 %): {v['E7b']}.", "",
         "| δ | e_C exact | e_C families | e_Z | e_A | V(H)/V(1) of the outer filter | band with u < 1/2 (rad/s) |",
         "|---|---|---|---|---|---|---|"]
    for r in rows:
        b = "none" if r["u_below_half"] is None else f"{r['u_below_half'][0]:.3g} to {r['u_below_half'][1]:.3g}"
        L.append(f"| {r['delta']:g} | {r['eC_exact']:.4f} | {r['eC_families']:.4f} | {r['eZ']:.4f} | {r['eA']:.4f} | "
                 f"{r['V_ratio_outer']:.4f} | {b} |")
    L += ["", "E7d: e_C against τ1", "", "| τ1 (s) | e_C(0.01) | e_C(0.1) |", "|---|---|---|"]
    for r in d7:
        L.append(f"| {r['tau1']:g} | {r['eC_0.01']:.4f} | {r['eC_0.1']:.4f} |")
    L += ["", f"Integral of P on the grid: {rows[0]['P_integral']:.6f}. Time {out['seconds']:.0f} s."]
    (RES / "e40_e_exact.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
