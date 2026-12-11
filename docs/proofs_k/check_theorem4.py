"""Numerical checks of Theorem 4 and its corollaries (docs/proofs_k/PROOFS.md).

The checks do not replace the proofs. They catch an error in a formula, a sign or a factor. Each check prints PASS or
FAIL. Needs Python 3.9 or later, numpy and scipy. Run: python check_theorem4.py
"""
import sys
import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_continuous_lyapunov

FAILS = []
rng = np.random.default_rng(2026)


def report(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")
    if not ok:
        FAILS.append(name)


# ---------------------------------------------------------------- the objects of Theorem 4
def Phi(s, b, t):
    t = np.atleast_1d(np.asarray(t, float))
    return np.real(np.sum(b[None] * s[None] / (s[None] ** 2 + t[:, None] ** 2), axis=1))


def Psi(s, b):
    return float(np.real(np.sum(b * s)))


def L(s, b, g):
    """L(g) = Re sum_j b_j g(s_j), so V(H) - V(1) = -L(1 - H)."""
    return float(np.real(np.sum(b * g(s))))


def min_phi(s, b):
    S = np.max(np.abs(s))
    t = np.concatenate([[0.0], np.geomspace(1e-5, 1e5, 20001) * S])
    f = Phi(s, b, t) * (t ** 2 + S ** 2) / S
    i = int(np.argmin(f))
    return float(f[i]), float(t[i]), float(Psi(s, b) / S)


def conj_closed(rng, n_real, n_pairs, scale=1.0):
    s = list(scale * np.exp(rng.uniform(-2, 2, n_real)))
    for _ in range(n_pairs):
        z = scale * np.exp(rng.uniform(-2, 2)) * np.exp(1j * rng.uniform(-1.4, 1.4))
        z = complex(abs(z.real), z.imag)
        s += [z, np.conj(z)]
    return np.array(s, complex)


def weights(rng, s, positive=False):
    b = np.zeros(len(s), complex)
    i = 0
    while i < len(s):
        if abs(s[i].imag) < 1e-15:
            b[i] = abs(rng.normal()) if positive else rng.normal()
            i += 1
        else:
            w = rng.normal() + 1j * rng.normal()
            b[i], b[i + 1] = w, np.conj(w)
            i += 2
    return b


# ---------------------------------------------------------------- random real-symmetric Schur functions
def random_schur(rng):
    """A random H: analytic and bounded by 1 in Re s > 0, real on the real axis. A convex mix of Blaschke products
    times a real gain, and of first-order low-pass filters."""
    parts = []
    for _ in range(int(rng.integers(1, 4))):
        kind = rng.integers(0, 3)
        if kind == 0:
            zs = []
            for _ in range(int(rng.integers(0, 3))):
                zs.append(float(np.exp(rng.uniform(-2, 2))))
            for _ in range(int(rng.integers(0, 2))):
                z = np.exp(rng.uniform(-2, 2)) * np.exp(1j * rng.uniform(-1.4, 1.4))
                z = complex(abs(z.real), z.imag)
                zs += [z, np.conj(z)]
            c = rng.uniform(-1, 1)
            parts.append(lambda x, zs=zs, c=c: c * np.prod([(x - a) / (x + np.conj(a)) for a in zs], axis=0)
                         if zs else c * np.ones_like(x))
        elif kind == 1:
            p, th = rng.uniform(0, 1), np.exp(rng.uniform(-3, 3))
            parts.append(lambda x, p=p, th=th: p / (1 + th * x))
        else:
            t0, eps = np.exp(rng.uniform(-2, 2)), np.exp(rng.uniform(-3, 1))
            parts.append(lambda x, t0=t0, eps=eps: (x * x - eps * x + t0 * t0) / (x * x + eps * x + t0 * t0))
    w = rng.dirichlet(np.ones(len(parts)))
    return lambda x: sum(wi * f(np.asarray(x, complex)) for wi, f in zip(w, parts))


def H_allpass(t0, eps):
    if np.isinf(t0):
        return lambda x: (1 - eps * x) / (1 + eps * x)
    return lambda x: (x * x - eps * x + t0 * t0) / (x * x + eps * x + t0 * t0)


# ---------------------------------------------------------------- C1: steps 2 and 3 (Herglotz representation)
def check_herglotz():
    worst_g, worst_L = 0.0, 0.0
    for _ in range(40):
        H = random_schur(rng)
        g = lambda x, H=H: 1 - H(x)
        rho = lambda t, g=g: float(np.real(g(1j * t))) / np.pi            # Stieltjes inversion, c = 0
        for _ in range(3):
            x = complex(np.exp(rng.uniform(-1.5, 1.5)), rng.uniform(-3, 3))
            f_re = lambda t: float(np.real(2 * x / (x * x + t * t))) * rho(t)
            f_im = lambda t: float(np.imag(2 * x / (x * x + t * t))) * rho(t)
            rep = quad(f_re, 0, np.inf, limit=400)[0] + 1j * quad(f_im, 0, np.inf, limit=400)[0]
            worst_g = max(worst_g, abs(rep - g(x)) / max(abs(g(x)), 1e-3))
        s = conj_closed(rng, 2, 1)
        b = weights(rng, s)
        two_int = 2 * quad(lambda t: float(Phi(s, b, t)[0]) * rho(t), 0, np.inf, limit=400)[0]
        worst_L = max(worst_L, abs(two_int - L(s, b, g)) / max(np.sum(np.abs(b)), 1e-12))
    report("C1 g(s) = int 2s/(s^2+t^2) rho(dt), rho = Re g(it)/pi (bounded g, so c = 0)", worst_g < 1e-6,
           f"(largest relative error: {worst_g:.1e})")
    report("C1 L(g) = 2 int Phi(t) rho(dt)", worst_L < 1e-6, f"(largest error / sum|b|: {worst_L:.1e})")


# ---------------------------------------------------------------- C2: case (a), and the boundary case (a')
def check_case_a():
    worst, n_sets = np.inf, 0
    while n_sets < 60:
        s = conj_closed(rng, int(rng.integers(0, 3)), int(rng.integers(0, 3)))
        if len(s) == 0:
            continue
        b = weights(rng, s, positive=bool(rng.integers(0, 2)))
        m, _, _ = min_phi(s, b)
        if m <= 1e-6 * np.sum(np.abs(b)):
            continue
        n_sets += 1
        for _ in range(300):
            H = random_schur(rng)
            worst = min(worst, L(s, b, lambda x: 1 - H(x)) / np.sum(np.abs(b)))
    report("C2 case (a): L(1 - H) >= 0 for random Schur H (so V(H) <= V(1))", worst >= -1e-12,
           f"(60 sets, 18000 filters, smallest L / sum|b|: {worst:.2e})")
    # (a'): Phi >= 0 with a zero. One complex pair at the edge of Corollary 4.2: |phi| = pi/2 - theta.
    worst_b, ratio = np.inf, []
    for _ in range(40):
        th = rng.uniform(0.1, 1.4)
        z = np.exp(rng.uniform(-1, 1)) * np.exp(1j * th)
        phi = (np.pi / 2 - th) * (1 if rng.integers(0, 2) else -1)
        K = np.exp(1j * phi)
        s = np.array([z, np.conj(z)])
        b = np.array([K, np.conj(K)]) / 2
        for _ in range(300):
            H = random_schur(rng)
            worst_b = min(worst_b, L(s, b, lambda x: 1 - H(x)))
        # the all-pass near the zero of Phi: L is of order eps^2 and >= 0
        m, t0, _ = min_phi(s, b)
        t0 = np.inf if t0 > 1e4 * abs(z) else t0
        for eps in (1e-2, 1e-3):
            Hb = H_allpass(t0 if np.isfinite(t0) else np.inf, eps if np.isfinite(t0) else eps / abs(z))
            ratio.append(L(s, b, lambda x: 1 - Hb(x)) / eps ** 2)
    report("C2 boundary case (a'): Phi >= 0 with a zero, still L(1 - H) >= 0", worst_b >= -1e-12,
           f"(smallest L: {worst_b:.2e})")
    report("C2 boundary case (a'): the all-pass at the zero of Phi gives L = O(eps^2) >= 0", min(ratio) >= -1e-6,
           f"(smallest L / eps^2: {min(ratio):.2e})")


# ---------------------------------------------------------------- C3: case (b), the witness of step 4 and step 5
def check_case_b():
    n_sets, worst_sign, worst_ratio, worst_eta = 0, -np.inf, 0.0, -np.inf
    while n_sets < 60:
        s = conj_closed(rng, int(rng.integers(0, 3)), int(rng.integers(1, 3)))
        b = weights(rng, s)
        m, t0, psiS = min_phi(s, b)
        if m >= -1e-3 * np.sum(np.abs(b)):
            continue
        n_sets += 1
        if psiS < m:
            t0, ph = np.inf, Psi(s, b)
        else:
            ph = float(Phi(s, b, t0)[0])
        S = np.max(np.abs(s))
        e1 = 1e-6 * (t0 if np.isfinite(t0) and t0 > 0 else 1.0) if np.isfinite(t0) else 1e-6 / S
        if np.isfinite(t0) and t0 == 0.0:
            e1 = 1e-6 * np.min(np.abs(s))
        H = H_allpass(t0, e1)
        Lg = L(s, b, lambda x: 1 - H(x))
        worst_sign = max(worst_sign, Lg)                                  # must be < 0: V(H) > V(1)
        worst_ratio = max(worst_ratio, abs(Lg / (2 * e1 * ph) - 1))      # L = 2 eps Phi(t0) + O(eps^2)
        eta = 1e-3 * abs(Lg) / np.sum(np.abs(b))
        Lg2 = L(s, b, lambda x: 1 - (1 - eta) * H(x))
        worst_eta = max(worst_eta, Lg2)
    report("C3 case (b): the all-pass witness gives L < 0 (so V(H) > V(1))", worst_sign < 0,
           f"(largest L over 60 sets: {worst_sign:.2e})")
    report("C3 case (b): L = 2 eps Phi(t0) + O(eps^2) (or 2 eps Psi at t0 = inf)", worst_ratio < 1e-4,
           f"(largest relative error at eps = 1e-6 t0: {worst_ratio:.1e})")
    report("C3 step 5: (1 - eta) H_eps keeps L < 0, with |H| = 1 - eta < 1", worst_eta < 0,
           f"(largest L: {worst_eta:.2e})")


# ---------------------------------------------------------------- C4: Corollary 4.2
def check_cor42():
    bad = 0
    n = 0
    for _ in range(4000):
        th = rng.uniform(0.01, 1.55)
        phi = rng.uniform(-np.pi / 2 + 1e-3, np.pi / 2 - 1e-3)
        if abs(abs(phi) - (np.pi / 2 - th)) < 1e-6:
            continue
        z = np.exp(rng.uniform(-2, 2)) * np.exp(1j * th)
        K = np.exp(rng.uniform(-2, 2)) * np.exp(1j * phi)
        s = np.array([z, np.conj(z)])
        b = np.array([K, np.conj(K)]) / 2
        m, _, psiS = min_phi(s, b)
        every_bit = min(m, psiS) >= 0
        bad += int(every_bit != (abs(phi) < np.pi / 2 - th))
        n += 1
    report("C4 Corollary 4.2: Phi >= 0 on [0, inf] iff |phi| <= pi/2 - theta", bad == 0, f"({bad} of {n} disagree)")


# ---------------------------------------------------------------- C5: Corollary 4.1, the two-point construction
def check_cor41():
    bad = 0
    for _ in range(2000):
        l1, l2 = np.exp(rng.uniform(-3, 3, 2))
        if abs(l1 - l2) < 1e-3 * max(l1, l2):
            continue
        # K(l1) > 0 > K(l2). Weights: b1 = 1, b2 = -beta, with beta between the ratio and 1
        r = l1 / l2 if l1 < l2 else l2 / l1
        beta = 0.5 * (r + 1)
        s = np.array([l1, l2], complex)
        b = np.array([1.0, -beta], complex)
        V1 = float(np.real(np.sum(b)))                                     # V(1) up to a positive factor
        m, _, psiS = min_phi(s, b)
        bad += int(not (V1 > 0 and min(m, psiS) < 0))
    report("C5 Corollary 4.1: a sign change of K on (0, inf) gives a CM signal with V(1) > 0 and case (b)", bad == 0,
           f"({bad} failures in 2000 draws)")


# ---------------------------------------------------------------- C6: Corollary 4.3 against an exact Lyapunov solve
def residues(Bxx, bs, bp, lam, Dhh, iT):
    n = len(bs)
    mu, Rv = np.linalg.eig(Bxx)
    s = np.concatenate([[lam + 0j], mu])
    eT = np.zeros(n); eT[iT] = 1.0
    uT = lambda z: eT @ np.linalg.solve(z * np.eye(n) + Bxx, bs)
    vT = lambda z: eT @ np.linalg.solve(Bxx - z * np.eye(n), bp)
    r = np.zeros(len(s), complex)
    r[0] = 4 * Dhh * uT(lam) * vT(lam) * (-1.0 / (2 * lam))
    left, right = eT @ Rv, np.linalg.solve(Rv, bp)
    for k, m in enumerate(mu):
        r[k + 1] = 4 * Dhh / (lam ** 2 - m ** 2) * uT(m) * (-left[k] * right[k])
    return s, r


def var_target(Bxx, Dxx, bs, bp, lam, Dhh, iT, filt):
    """Var(x_T) of the intervened system, exact (Lyapunov). filt: ('gain', p) or ('allpass', t0, eps)."""
    n = len(bs)
    if filt[0] == "gain":
        p = filt[1]
        N = 2 + n
        M = np.zeros((N, N)); D = np.zeros((N, N))
        M[0, 0] = lam; D[0, 0] = Dhh
        M[1:1 + n, 1:1 + n] = Bxx; D[1:1 + n, 1:1 + n] = Dxx
        M[1:1 + n, 0] = -(p * bs + bp)
        M[N - 1, N - 1] = lam; D[N - 1, N - 1] = Dhh                    # an independent copy of h
        M[1:1 + n, N - 1] = -np.sqrt(1 - p * p) * bs
    else:
        _, t0, eps = filt
        if np.isinf(t0):                                                  # H = -1 + 2 / (1 + eps s): y' = (h - y)/eps
            N = 2 + n
            M = np.zeros((N, N)); D = np.zeros((N, N))
            M[0, 0] = lam; D[0, 0] = Dhh
            M[1:1 + n, 1:1 + n] = Bxx; D[1:1 + n, 1:1 + n] = Dxx
            iy = N - 1
            M[iy, iy] = 1 / eps; M[iy, 0] = -1 / eps
            M[1:1 + n, 0] = -(-bs + bp)
            M[1:1 + n, iy] = -2 * bs
        else:                                                             # H = 1 - 2 eps y2, y'' + eps y' + t0^2 y = h
            N = 3 + n
            M = np.zeros((N, N)); D = np.zeros((N, N))
            M[0, 0] = lam; D[0, 0] = Dhh
            M[1:1 + n, 1:1 + n] = Bxx; D[1:1 + n, 1:1 + n] = Dxx
            i1, i2 = N - 2, N - 1
            M[i1, i2] = -1.0                                              # y1' = y2
            M[i2, i1] = t0 * t0; M[i2, i2] = eps; M[i2, 0] = -1.0         # y2' = -t0^2 y1 - eps y2 + h
            M[1:1 + n, 0] = -(bs + bp)
            M[1:1 + n, i2] = 2 * eps * bs
    S = solve_continuous_lyapunov(-M, -2 * D)
    return float(S[1 + iT, 1 + iT])


def check_cor43():
    worst = 0.0
    for _ in range(200):
        n = int(rng.integers(2, 5))
        A = rng.normal(size=(n, n))
        Bxx = A - (np.min(np.real(np.linalg.eigvals(A))) - rng.uniform(0.2, 2)) * np.eye(n)
        G = rng.normal(size=(n, n)); Dxx = G @ G.T + 0.1 * np.eye(n)
        lam, Dhh = np.exp(rng.uniform(-1.5, 1.5)), np.exp(rng.uniform(-1, 1))
        bs, bp = rng.normal(size=n), np.zeros(n)
        iT = n - 1
        bs[iT] = 0.0; bp[iT] = rng.normal()                               # the push acts on the target only
        s, r = residues(Bxx, bs, bp, lam, Dhh, iT)
        v1 = var_target(Bxx, Dxx, bs, bp, lam, Dhh, iT, ("gain", 1.0))
        for filt in [("gain", rng.uniform()), ("allpass", np.exp(rng.uniform(-1, 1)), np.exp(rng.uniform(-2, 0))),
                     ("allpass", np.inf, np.exp(rng.uniform(-2, 0)))]:
            if filt[0] == "gain":
                Hs = filt[1] * np.ones_like(s)
            else:
                Hs = H_allpass(filt[1], filt[2])(s)
            dV_res = float(np.real(np.sum(r * (Hs - 1))))
            dV_lyap = -(var_target(Bxx, Dxx, bs, bp, lam, Dhh, iT, filt) - v1)
            worst = max(worst, abs(dV_res - dV_lyap) / v1)
    report("C6 Corollary 4.3: V(H) - V(1) = Re sum r_j (H(s_j) - 1), against an exact Lyapunov solve", worst < 1e-9,
           f"(200 systems, 600 filters, largest error / Var(target): {worst:.1e})")


if __name__ == "__main__":
    check_herglotz()
    check_case_a()
    check_case_b()
    check_cor42()
    check_cor41()
    check_cor43()
    print("\nAll checks pass." if not FAILS else f"\n{len(FAILS)} checks FAIL: {FAILS}")
    sys.exit(1 if FAILS else 0)
