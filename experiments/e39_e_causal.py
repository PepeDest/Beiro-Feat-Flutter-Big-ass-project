"""Niche E, part 2 (docs/E2.md): causal garblings of the E. coli pathway. Rules E4-E6 are fixed in docs/E2.md
before this run. Theorem 2 of docs/E2.md says that for an Ornstein-Uhlenbeck signal and a kernel with a positive
Laplace transform, H = 1 is the only causal garbling with |H| <= 1 that keeps the viability."""
import json, pathlib, sys, time
import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from e30_e_coli import P0, Grid, spectra, draw, G_MM, N_MC, LN2  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RES = ROOT / "results"
DELTAS = [1e-3, 1e-2, 0.05, 0.1, 0.2]
OMEGAS = [0.5, 1.0, 2.0, 5.0]
FEAS = 1e-9
LOGGRID = np.geomspace(1e-4, 1e3, 400)


def central():
    return {k: v for k, (v, s) in P0.items()}


def Khat(p, z):
    """Laplace transform of the kinase kernel at complex z (Re z > -1/tau2)."""
    return (p["G"] / p["tau1"]) / ((1 / p["tau2"] + z) * (1 / p["tau1"] + 1 / p["tau2"] + z))


class Problem:
    """Grid integrals for a signal spectrum S. I(H) in bits/s, V(H) = Cov(a, s)."""
    def __init__(self, p, grid, S=None):
        S0, K, N = spectra(grid.w, p)
        self.S = S0 if S is None else S
        self.K, self.N, self.q, self.w = K, N, grid.q, grid.w
        self.R = self.S * np.abs(K) ** 2 / N
        self.one = np.ones_like(grid.w)
        self.I_full = self.I(self.one)
        self.V1 = self.V(self.one)

    def I(self, H):
        return float((self.q * np.abs(H) ** 2 * self.R).sum() / (4 * np.pi) / LN2)

    def V(self, H):
        return float((self.q * np.real(self.K * H) * self.S).sum() / (2 * np.pi))

    def closed(self, cls, target):
        """Optimum of class A or Z (docs/E.md, E2) with V(H) >= target. Returns e."""
        K, N = self.K, self.N
        if cls == "A":
            Hm = lambda mu: np.minimum(1.0, mu * N / np.abs(K)) * np.exp(-1j * np.angle(K))
        else:
            Hm = lambda mu: np.clip(mu * N * np.real(K) / np.abs(K) ** 2, 0.0, 1.0)
        lo, hi = 0.0, 1.0
        while self.V(Hm(hi)) < target:
            hi *= 2.0
            if hi > 1e30:
                return float("nan")
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if self.V(Hm(mid)) < target else (lo, mid)
        return self.I(Hm(hi)) / self.I_full

    def families(self, target):
        """E5b: the minimum e over the three causal families with V(H) >= target. Returns (e, label)."""
        w = self.w
        best = (float("inf"), None)
        # pure gain
        if self.V1 > 0 and target <= self.V1:
            pg = target / self.V1
            best = min(best, (pg ** 2, "gain p=%.4g" % pg))
        for n in (1, 2, 3):
            for th in LOGGRID:
                base = 1.0 / (1 + 1j * w * th) ** n
                Vb = self.V(base)
                if Vb <= 0 or Vb < target:
                    continue
                pm = target / Vb
                best = min(best, (pm ** 2 * self.I(base) / self.I_full, "low-pass n=%d theta=%.3g p=%.4g" % (n, th, pm)))
        for a in LOGGRID:
            for b in LOGGRID:
                base = (1 + 1j * w * a) / (1 + 1j * w * b) / max(1.0, a / b)
                Vb = self.V(base)
                if Vb <= 0 or Vb < target:
                    continue
                c = target / Vb
                best = min(best, (c ** 2 * self.I(base) / self.I_full, "lead-lag a=%.3g b=%.3g c=%.4g" % (a, b, c)))
        return best


def random_filter(rng):
    """docs/E2.md, E4: a random stable causal rational filter with an optional delay.
    Returns (zeros, poles, delay, scale). H(s) = scale * prod(s - z) / prod(s - p) * exp(-s d), s = i w."""
    n = int(rng.integers(1, 5))

    def roots(sign_free):
        out = []
        while len(out) < n:
            re = 10 ** rng.uniform(-2, 2)
            re = re * (rng.choice([-1, 1]) if sign_free else -1)
            if len(out) <= n - 2 and rng.random() < 0.5:
                im = rng.uniform(0, 100)
                out += [complex(re, im), complex(re, -im)]
            else:
                out.append(complex(re, 0))
        return np.array(out)

    z, pl = roots(True), roots(False)
    d = rng.uniform(0, 2) if rng.random() < 0.5 else 0.0
    return z, pl, d


def H_of(z, pl, d, s):
    s = np.asarray(s, dtype=complex)
    num = np.prod(s[..., None] - z, axis=-1)
    den = np.prod(s[..., None] - pl, axis=-1)
    return num / den * np.exp(-s * d)


def max_abs(z, pl, d, w):
    """max over w >= 0 of |H(i w)|: the grid plus fine grids near each resonance."""
    pts = [w]
    for p_ in pl:
        c, r = abs(p_.imag), max(abs(p_.real), 1e-3)
        pts.append(np.linspace(max(c - 10 * r, 0), c + 10 * r, 401))
    ww = np.concatenate(pts)
    return float(np.abs(H_of(z, pl, 0.0, 1j * ww)).max())


def V_quad(p, z, pl, d, scale):
    """V(H) by adaptive quadrature on the half line (x2), for E4a."""
    S_ = lambda w: G_MM ** 2 * 2 * p["a_v"] * p["lam"] / (p["lam"] ** 2 + w ** 2)
    f = lambda w: float(np.real(spectra(np.array([w]), p)[1][0] * scale * H_of(z, pl, d, np.array([1j * w]))[0]) * S_(w))
    brk = sorted({0.0, 1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0, 1e3} | {abs(x.imag) for x in pl if abs(x.imag) > 0})
    tot = 0.0
    for a, b in zip(brk, brk[1:] + [np.inf]):
        tot += quad(f, a, b, limit=2000, epsabs=0, epsrel=1e-10)[0]
    return 2 * tot / (2 * np.pi)


def main():
    t0 = time.time()
    p = central()
    g = Grid()
    P = Problem(p, g)
    sigma2 = G_MM ** 2 * p["a_v"]
    out = {"V1_grid": P.V1, "V1_formula": sigma2 * Khat(p, p["lam"]).real}
    v = {}

    # E4a and E4b: random causal filters
    rng = np.random.default_rng(3901)
    n_a, n_b = 1000, 100_000
    rel, feas, near1, maxHratio = [], 0, 0, []
    for i in range(n_b):
        z, pl, d = random_filter(rng)
        c = rng.uniform(0, 1)
        if c == 0.0:
            continue
        m = max_abs(z, pl, d, g.w)
        scale = c / m
        Hhat_lam = (scale * H_of(z, pl, d, np.array([p["lam"] + 0j]))[0])
        Hg = scale * H_of(z, pl, d, 1j * g.w)
        Vg = P.V(Hg)
        if i < n_a:
            Vq = V_quad(p, z, pl, d, scale)
            Vf = sigma2 * (Khat(p, p["lam"]) * Hhat_lam).real
            rel.append(abs(Vq - Vf) / P.V1)
        maxHratio.append(float(np.abs(Hg).max()))
        if Vg >= P.V1 * (1 - FEAS):
            if float(np.abs(Hg - 1).max()) < 1e-6:
                near1 += 1
            else:
                feas += 1
    out["E4a_max_rel_diff"] = float(max(rel))
    out["E4a_median_rel_diff"] = float(np.median(rel))
    out["E4b_feasible"] = feas
    out["E4b_near_identity"] = near1
    out["E4b_max_abs_H_on_grid"] = float(max(maxHratio))
    v["E4a"] = "pass" if out["E4a_max_rel_diff"] < 1e-5 else "fail"
    v["E4b"] = "pass" if feas == 0 else "fail"

    # E4c: condition (ii) over the Monte Carlo draws of docs/E.md (E1)
    neg = {}
    for t1 in (0.05, 0.22):
        rng = np.random.default_rng(3002)
        bad = 0
        for _ in range(N_MC):
            q = draw(rng)
            q["tau1"] = t1
            if not Khat(q, q["lam"]).real > 0:
                bad += 1
        neg[str(t1)] = bad
    out["E4c_draws_with_Khat_le_0"] = neg
    v["E4c"] = "pass" if all(b == 0 for b in neg.values()) else "fail"

    # E5: tolerance
    e5 = []
    gain_ok = True
    for dl in DELTAS:
        tgt = (1 - dl) * P.V1
        eA, eZ = P.closed("A", tgt), P.closed("Z", tgt)
        eC, lab = P.families(tgt)
        eG = (1 - dl) ** 2
        gain_ok &= eG <= eC * 1.01
        e5.append(dict(delta=dl, eA=eA, eZ=eZ, eC=eC, best=lab, e_gain=eG))
    out["E5"] = e5
    v["E5c"] = "yes" if gain_ok else "no"

    # E6: an oscillating signal
    e6 = []
    for Om in OMEGAS:
        S6 = G_MM ** 2 * p["a_v"] * p["lam"] * (1 / (p["lam"] ** 2 + (g.w - Om) ** 2) + 1 / (p["lam"] ** 2 + (g.w + Om) ** 2))
        P6 = Problem(p, g, S6)
        Vf = G_MM ** 2 * p["a_v"] * Khat(p, p["lam"] + 1j * Om).real
        eC, lab = P6.families(P6.V1)
        e6.append(dict(Omega=Om, V1_grid=P6.V1, V1_formula=Vf,
                       arg_Khat=float(np.angle(Khat(p, p["lam"] + 1j * Om))),
                       eA=P6.closed("A", P6.V1), eZ=P6.closed("Z", P6.V1), eC=eC, best=lab))
    out["E6"] = e6
    v["E6a"] = "yes" if any(r["eC"] < 0.99 for r in e6) else "no"

    out["verdicts"] = v
    out["seconds"] = time.time() - t0
    (RES / "e39_e_causal.json").write_text(json.dumps(out, indent=1))
    L = ["# E39: causal garblings of the E. coli pathway (niche E, part 2)", "", "Rules: docs/E2.md.", "",
         f"V(1): grid {out['V1_grid']:.7e}, formula g² a_v K̂(λ) {out['V1_formula']:.7e}.", "",
         "| Rule | Value | Verdict |", "|---|---|---|",
         f"| E4a | max relative difference {out['E4a_max_rel_diff']:.2e} (median {out['E4a_median_rel_diff']:.2e}), 1000 filters | {v['E4a']} |",
         f"| E4b | feasible random causal filters: {feas} of {n_b} (near the identity: {near1}). Max abs(H) on the grid: {out['E4b_max_abs_H_on_grid']:.4f} | {v['E4b']} |",
         f"| E4c | draws with K̂(λ) ≤ 0: τ1 = 0.05 s: {neg['0.05']}, τ1 = 0.22 s: {neg['0.22']} (of {N_MC}) | {v['E4c']} |",
         f"| E5c | pure gain within 1 % of the best family member for all δ | {v['E5c']} |",
         f"| E6a | e_C < 0.99 for at least one Ω | {v['E6a']} |", "",
         "## E5: information needed for a drift loss δ", "",
         "| δ | e_A | e_Z | e_C (families) | best family member | (1 − δ)² |", "|---|---|---|---|---|---|"]
    for r in e5:
        L.append(f"| {r['delta']:g} | {r['eA']:.4f} | {r['eZ']:.4f} | {r['eC']:.4f} | {r['best']} | {r['e_gain']:.4f} |")
    L += ["", "## E6: oscillating signal C(τ) = e^{−λ|τ|} cos(Ωτ)", "",
          "| Ω (rad/s) | arg K̂(λ+iΩ) | V(1) grid / formula | e_A | e_Z | e_C (δ = 0) | best family member |",
          "|---|---|---|---|---|---|---|"]
    for r in e6:
        L.append(f"| {r['Omega']:g} | {r['arg_Khat']:.3f} | {r['V1_grid'] / r['V1_formula']:.6f} | {r['eA']:.4f} | "
                 f"{r['eZ']:.4f} | {r['eC']:.4f} | {r['best']} |")
    L += ["", f"Time {out['seconds']:.0f} s."]
    (RES / "e39_e_causal.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
