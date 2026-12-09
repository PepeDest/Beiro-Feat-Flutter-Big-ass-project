"""Numerical checks of the steps of Theorems 1 and 2 of paper E (see PROOFS.md). Needs numpy and scipy only.

    python check_proofs.py

Each check prints PASS or FAIL. The model is the E. coli chemotaxis pathway of Mattingly et al. (Nature Physics 2021),
Table S1, central values. Run time: about 3 minutes on a laptop."""
import sys
import numpy as np
from scipy.integrate import quad

P0 = dict(a_v=157.1, lam=0.862, G=1.73, tau2=9.9, tau1=0.05, D_n=7.2e-4, tau_n=11.75)
g2 = 1e-6                                   # g^2, with g = 1 mm^-1 in um^-1
results = []


def report(name, ok, detail):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def K_of(s, p=P0):
    """Transfer function of the kinase, at the complex Laplace variable s (s = i w on the axis)."""
    return (p["G"] / p["tau1"]) / ((1 / p["tau2"] + s) * (1 / p["tau1"] + 1 / p["tau2"] + s))


def S_of(w, p=P0):
    return g2 * 2 * p["a_v"] * p["lam"] / (p["lam"] ** 2 + w ** 2)


def N_of(w, p=P0):
    return 2 * p["D_n"] / (1 / p["tau_n"] ** 2 + w ** 2)


def rand_filter(rng):
    """A random stable causal rational filter H(s) = prod(s - z) / prod(s - p), scaled to max |H(iw)| = 1."""
    n = int(rng.integers(1, 5))
    zs = (rng.choice([-1, 1], n) * 10 ** rng.uniform(-2, 2, n)) + 1j * 0
    ps = -(10 ** rng.uniform(-2, 2, n)) + 1j * 0
    if n >= 2 and rng.random() < 0.5:        # one complex pair of poles and of zeros
        a, b = 10 ** rng.uniform(-2, 1), rng.uniform(0, 30)
        ps[:2] = [complex(-a, b), complex(-a, -b)]
        a, b = rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 1), rng.uniform(0, 30)
        zs[:2] = [complex(a, b), complex(a, -b)]
    H = lambda s: np.prod(np.asarray(s, complex)[..., None] - zs, -1) / np.prod(np.asarray(s, complex)[..., None] - ps, -1)
    w = np.concatenate([np.geomspace(1e-5, 1e5, 20001), np.abs(ps.imag)])
    m = np.abs(H(1j * w)).max()
    return lambda s: H(s) / m, ps


def V_freq(H, ps):
    """V(H) = (1/2pi) int Re[K H] S dw over the real line, by adaptive quadrature (2x the half line)."""
    f = lambda w: float(np.real(K_of(1j * w) * H(np.array([1j * w]))[0]) * S_of(w))
    brk = sorted({0.0, 1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0} | {abs(p.imag) for p in ps if abs(p.imag) > 0})
    tot = sum(quad(f, a, b, limit=500, epsabs=0, epsrel=1e-11)[0] for a, b in zip(brk, brk[1:] + [np.inf]))
    return 2 * tot / (2 * np.pi)


def main():
    rng = np.random.default_rng(20261209)
    lam = P0["lam"]
    sigma2 = g2 * P0["a_v"]

    # Theorem 1, steps 1-2: V(H) = sigma^2 K(lam) H(lam)
    devs = []
    for _ in range(30):
        H, ps = rand_filter(rng)
        Vf = V_freq(H, ps)
        Vl = sigma2 * float(np.real(K_of(lam) * H(np.array([lam + 0j]))[0]))
        devs.append(abs(Vf - Vl) / (sigma2 * K_of(lam).real))
    report("Thm 1, steps 1-2: V(H) equals sigma^2 K(lam) H(lam)", max(devs) < 1e-7,
           f"30 random causal filters, largest relative difference {max(devs):.1e}")

    # Theorem 1, step 3: |H(z)| <= 1 inside the half plane when |H(iw)| <= 1
    worst = 0.0
    for _ in range(2000):
        H, _ = rand_filter(rng)
        z = 10 ** rng.uniform(-3, 3, 20) + 1j * rng.uniform(-50, 50, 20)
        worst = max(worst, float(np.abs(H(z)).max()))
    report("Thm 1, step 3: max modulus in the right half plane is at most 1", worst <= 1 + 1e-9,
           f"2000 filters, 20 inner points each, largest |H(z)| = {worst:.6f}")

    # Theorem 1, claim: no random causal filter keeps V(1)
    feas = 0
    for _ in range(20000):
        H, _ = rand_filter(rng)
        c = rng.uniform(0, 1)
        if c * float(np.real(H(np.array([lam + 0j]))[0])) >= 1 - 1e-12:
            feas += 1
    report("Thm 1, claim: no causal filter with |H| <= 1 keeps V(1)", feas == 0,
           f"{feas} of 20000 random causal filters keep V(1)")

    # Theorem 2
    w = np.geomspace(1e-7, 1e5, 20000)
    q = np.zeros_like(w); dw = np.diff(w); q[:-1] += dw / 2; q[1:] += dw / 2; q *= 2.0     # full-line weights
    wt = S_of(w) * np.abs(K_of(1j * w)) ** 2 / N_of(w)
    P = lam / (np.pi * (lam ** 2 + w ** 2))

    def u_opt(delta):
        u_of = lambda nu: np.minimum(1.0, np.sqrt(nu * P / (2 * wt)))
        lo, hi = -300.0, 300.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if (q * P * np.log(u_of(np.exp(mid)))).sum() < np.log(1 - delta) else (lo, mid)
        return u_of(np.exp(hi))

    obj = lambda u: float((q * u ** 2 * wt).sum() / (q * wt).sum())
    for delta in (0.01, 0.1, 0.3):
        u = u_opt(delta)
        e = obj(u)
        # random perturbations that keep the constraint never do better
        best = np.inf
        for _ in range(300):
            r = np.interp(np.log(w), np.linspace(np.log(w[0]), np.log(w[-1]), 50), rng.normal(size=50))
            lu = np.log(u) + 0.2 * r
            lo, hi = -10.0, 10.0
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                val = (q * P * np.minimum(0.0, lu + mid)).sum()
                lo, hi = (mid, hi) if val < np.log(1 - delta) else (lo, mid)
            best = min(best, obj(np.exp(np.minimum(0.0, lu + hi))))
        report(f"Thm 2, step 4 (delta={delta}): perturbed feasible moduli are not better", best >= e * (1 - 1e-9),
               f"optimum e = {e:.5f}, best of 300 perturbations {best:.5f}")
        # random causal filters scaled to meet the constraint are not better
        bestf = np.inf
        for _ in range(3000):
            H, _ = rand_filter(rng)
            Hl = float(np.real(H(np.array([lam + 0j]))[0]))
            if Hl <= 0:
                continue
            c = (1 - delta) / Hl
            if c > 1:
                continue
            bestf = min(bestf, c ** 2 * obj(np.abs(H(1j * w))))
        report(f"Thm 2, claim (delta={delta}): random causal filters are not better", bestf >= e * (1 - 1e-9),
               f"optimum e = {e:.5f}, best random causal filter {bestf:.5f}, plain gain {(1 - delta) ** 2:.5f}")

    # Theorem 2, step 5: the outer function reaches the constraint (cepstrum on a uniform grid)
    M, W = 2 ** 20, 1e4
    k = np.fft.fftfreq(M, d=1.0 / M); dwu = 2 * W / M; wu = k * dwu; aw = np.abs(wu)
    Pu = lam / (np.pi * (lam ** 2 + aw ** 2))
    wtu = S_of(aw) * np.abs(K_of(1j * aw)) ** 2 / N_of(aw)
    for delta in (0.01, 0.1, 0.3):
        u_of = lambda nu: np.minimum(1.0, np.sqrt(nu * Pu / (2 * wtu)))
        lo, hi = -300.0, 300.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if (dwu * Pu * np.log(u_of(np.exp(mid)))).sum() < np.log(1 - delta) else (lo, mid)
        c = np.fft.ifft(np.log(u_of(np.exp(hi)))).real
        cm = np.zeros(M); cm[0] = c[0]; cm[1:M // 2] = 2 * c[1:M // 2]; cm[M // 2] = c[M // 2]
        H = np.exp(np.fft.fft(cm))
        Kw = K_of(1j * wu)
        ratio = float((np.real(Kw * H) * S_of(aw)).sum() / (np.real(Kw) * S_of(aw)).sum())
        report(f"Thm 2, step 5 (delta={delta}): the outer function gives V/V(1) = 1 - delta", abs(ratio - (1 - delta)) < 1e-3,
               f"V/V(1) = {ratio:.6f}")

    print(f"\n{sum(results)} PASS, {len(results) - sum(results)} FAIL")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
