"""Checks of the statements in PROOFS.md (paper: "Used information with a thermodynamic price").

    python check_proofs.py            # about 3 seconds. Needs Python 3.9 or later, numpy and scipy.

Part 1 checks the algebraic identities in EXACT rational arithmetic (fractions.Fraction). An identity passes only if the
difference is exactly 0. Part 2 checks the sign statements (inequalities) exactly. Part 3 checks the pointwise
frequency identities in exact complex rational arithmetic. Part 4 checks Lemma 1 (l(H) >= 0 for a causal filter)
numerically in floating point, with an exact Markov form of the filter. A check prints PASS or FAIL. The script ends
with exit code 1 if a check fails.

The random systems are not the systems of the paper. They are new random instances of the same assumptions:
z = (h, x), dz = -B z dt + sqrt(2 D) dW, h scalar and autonomous (B_hx = 0), no common noise of h and x (D_hx = 0),
B stable, D_xx positive definite.
"""
import random
import sys
from fractions import Fraction as Fr

import numpy as np
from scipy.linalg import solve_continuous_lyapunov

RNG = random.Random(20261210)
FAILS = []


def report(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")
    if not ok:
        FAILS.append(name)


# ---------------------------------------------------------------- exact linear algebra on lists of Fractions
def zeros(n, m):
    return [[Fr(0)] * m for _ in range(n)]


def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def tp(A):
    return [list(r) for r in zip(*A)]


def add(A, B, s=1):
    return [[a + s * b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def solve(A, b):
    """Gauss-Jordan elimination. A is n x n, b is a list of n values."""
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        inv = 1 / M[c][c]
        M[c] = [v * inv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * p for a, p in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def inv(A):
    n = len(A)
    cols = [solve(A, [Fr(int(i == c)) for i in range(n)]) for c in range(n)]
    return tp(cols)


def lyap(B, D):
    """S with B S + S B^T = 2 D, exactly."""
    n = len(B)
    A = zeros(n * n, n * n)
    rhs = [Fr(0)] * (n * n)
    for i in range(n):
        for j in range(n):
            r = i * n + j
            rhs[r] = 2 * D[i][j]
            for k in range(n):
                A[r][k * n + j] += B[i][k]
                A[r][i * n + k] += B[j][k]
    v = solve(A, rhs)
    return [[v[i * n + j] for j in range(n)] for i in range(n)]


def sub(A, I, J):
    return [[A[i][j] for j in J] for i in I]


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def rat(lo, hi, den=12):
    return Fr(RNG.randint(int(lo * den), int(hi * den)), den)


# ---------------------------------------------------------------- random systems
def draw(dx, block_noise):
    """Index 0 is h, indices 1..dx are the agent X."""
    n = dx + 1
    B = zeros(n, n)
    B[0][0] = rat(0.5, 3)
    for i in range(1, n):
        B[i][i] = rat(2, 5)
        B[i][0] = rat(-2, 2)
        for j in range(1, n):
            if j != i:
                B[i][j] = rat(-0.5, 0.5)
    D = zeros(n, n)
    D[0][0] = B[0][0] * rat(0.5, 2)
    if block_noise:
        L = [[rat(-1, 1) for _ in range(dx)] for _ in range(dx)]
        LL = mm(L, tp(L))
        for i in range(dx):
            for j in range(dx):
                D[i + 1][j + 1] = LL[i][j] + (Fr(1, 10) if i == j else 0)
    else:
        for i in range(1, n):
            D[i][i] = rat(0.1, 2)
    Bf = np.array([[float(v) for v in r] for r in B])
    assert np.min(np.linalg.eigvals(Bf).real) > 0          # B stable: dz = -B z dt + ...
    return B, D


def thermo(B, D, X):
    S = lyap(B, D)
    Si = inv(S)
    M = add(B, mm(D, Si), -1)                      # M = B - D S^-1
    return S, Si, M


# ---------------------------------------------------------------- part 1: exact identities
def part1():
    print("\nPart 1. Exact identities (the difference must be exactly 0)")
    worst = {}
    for t in range(12):
        dx = 2 + t % 3
        block = t % 2 == 1
        B, D = draw(dx, block)
        X = list(range(1, dx + 1))
        S, Si, M = thermo(B, D, X)
        res = add(add(mm(B, S), mm(S, tp(B))), [[2 * v for v in r] for r in D], -1)
        worst.setdefault("P1 Lyapunov residual B S + S B^T - 2D = 0", []).append(max(abs(v) for r in res for v in r))
        worst.setdefault("P2 tr M = 0", []).append(abs(trace(M)))
        MSMt = mm(mm(M, S), tp(M))
        BSMt = mm(mm(B, S), tp(M))
        if not block:
            # P3: q_i - sigma_i = M_ii for each coordinate (diagonal noise)
            d = max(abs((BSMt[i][i] - MSMt[i][i]) / D[i][i] - M[i][i]) for i in range(dx + 1))
            worst.setdefault("P3 q_i - sigma_i = M_ii (diagonal D)", []).append(d)
        # P4: block noise, q_X - sigma_X = tr M_XX
        DXi = inv(sub(D, X, X))
        qX = trace(mm(DXi, sub(BSMt, X, X)))
        sX = trace(mm(DXi, sub(MSMt, X, X)))
        worst.setdefault("P4 q_X - sigma_X = tr M_XX (block D_XX)", []).append(abs(qX - sX - trace(sub(M, X, X))))
        # P5: the learning rate d/dtau I(X_{t+tau}; h_t) at 0+ equals tr M_XX
        c = [S[i][0] for i in X]
        shh = S[0][0]
        BS = mm(B, S)
        cp = [-BS[i][0] for i in X]
        A = [[S[i][j] - c[a] * c[b] / shh for b, j in enumerate(X)] for a, i in enumerate(X)]
        y = solve(A, cp)
        l_deriv = sum(ci * yi for ci, yi in zip(c, y)) / shh
        worst.setdefault("P5 d/dtau I(X_{t+tau}; h_t) = tr M_XX", []).append(abs(l_deriv - trace(sub(M, X, X))))
        # P6: E[(M z)_i (S^-1 z)_i] = M_ii, the information flow of each coordinate
        MSSi = mm(mm(M, S), Si)
        worst.setdefault("P6 E[(Mz)_i (S^-1 z)_i] = M_ii", []).append(max(abs(MSSi[i][i] - M[i][i]) for i in range(dx + 1)))
    for k, v in worst.items():
        report(k, max(v) == 0, f"(largest difference over {len(v)} systems: {max(v)})")


# ---------------------------------------------------------------- part 2: exact inequalities
def part2():
    print("\nPart 2. Exact inequalities")
    n_ok = dict(sigma=0, second=0, cs=0, sig_block=0)
    N = 12
    for t in range(N):
        dx = 2 + t % 3
        for block in (False, True):
            B, D = draw(dx, block)
            X = list(range(1, dx + 1))
            S, Si, M = thermo(B, D, X)
            MSMt = mm(mm(M, S), tp(M))
            BSMt = mm(mm(B, S), tp(M))
            DXi = inv(sub(D, X, X))
            qX = trace(mm(DXi, sub(BSMt, X, X)))
            sX = trace(mm(DXi, sub(MSMt, X, X)))
            lX = trace(sub(M, X, X))
            if block:
                n_ok["sig_block"] += sX >= 0
            else:
                n_ok["sigma"] += all(MSMt[i][i] / D[i][i] >= 0 for i in range(dx + 1))
                n_ok["second"] += qX >= lX
                F = sum(D[i][i] * Si[i][i] for i in X)
                n_ok["cs"] += qX >= lX + lX * lX / F
    report("P7 sigma_i >= 0 for each coordinate (diagonal D)", n_ok["sigma"] == N, f"({n_ok['sigma']} of {N})")
    report("P8 q_X >= l_X, the second law of X (diagonal D)", n_ok["second"] == N, f"({n_ok['second']} of {N})")
    report("P9 q_X >= l_X + l_X^2 / sum_i D_ii (S^-1)_ii (diagonal D)", n_ok["cs"] == N, f"({n_ok['cs']} of {N})")
    report("P10 sigma_X >= 0 with block noise", n_ok["sig_block"] == N, f"({n_ok['sig_block']} of {N})")


# ---------------------------------------------------------------- part 3: exact complex identities, pointwise in omega
class C:
    """A complex number with Fraction parts."""
    def __init__(self, re, im=Fr(0)):
        self.re, self.im = Fr(re), Fr(im)

    def __add__(self, o):
        o = o if isinstance(o, C) else C(o)
        return C(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        o = o if isinstance(o, C) else C(o)
        return C(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        o = o if isinstance(o, C) else C(o)
        return C(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def conj(self):
        return C(self.re, -self.im)

    def abs2(self):
        return self.re * self.re + self.im * self.im

    def __truediv__(self, o):
        o = o if isinstance(o, C) else C(o)
        d = o.abs2()
        p = self * o.conj()
        return C(p.re / d, p.im / d)


def part3():
    print("\nPart 3. Exact pointwise identities in the frequency domain")
    worst_var, worst_sig, worst_law, worst_cl = 0, 0, 0, 0
    for t in range(200):
        Sh = rat(0.1, 3)                                      # S_h(omega) > 0 at this omega
        H = C(rat(-1, 1), rat(-1, 1))
        while H.abs2() > 1:
            H = C(rat(-1, 1), rat(-1, 1))
        n = 3
        u = [C(rat(-2, 2), rat(-2, 2)) for _ in range(n)]     # u = G b_s, the response to the channel
        w = [C(rat(-2, 2), rat(-2, 2)) for _ in range(n)]     # w = G b_p, the response to the push
        # spectral density of x at this omega: (u H + w)(u H + w)^* S_h + u u^* (1 - |H|^2) S_h (+ noise, no H)
        for i in range(n):
            for j in range(n):
                lhs = ((u[i] * H + w[i]) * (u[j] * H + w[j]).conj() + u[i] * u[j].conj() * (1 - H.abs2())) * Sh
                rhs = (u[i] * u[j].conj() + w[i] * w[j].conj() + H * u[i] * w[j].conj()
                       + H.conj() * w[i] * u[j].conj()) * Sh
                d = lhs - rhs
                worst_sig = max(worst_sig, abs(d.re), abs(d.im))
        # the target is coordinate 0: |u0 H + w0|^2 + |u0|^2 (1 - |H|^2) = |u0|^2 + |w0|^2 + 2 Re(u0 H conj(w0))
        d = ((u[0] * H + w[0]).abs2() + u[0].abs2() * (1 - H.abs2())) - (u[0].abs2() + w[0].abs2()
                                                                          + 2 * (u[0] * H * w[0].conj()).re)
        worst_var = max(worst_var, abs(d))
        # the law of h_hat: |H|^2 S_h + (1 - |H|^2) S_h = S_h
        worst_law = max(worst_law, abs(H.abs2() * Sh + (1 - H.abs2()) * Sh - Sh))
        # the causal filter of class C: |p / (1 + i omega theta)| <= 1 for p in [0, 1], theta >= 0
        p, th, om = rat(0, 1), rat(0, 5), rat(-10, 10)
        Hc = C(p) / C(1, om * th)
        worst_cl = max(worst_cl, max(Fr(0), Hc.abs2() - 1))
    report("P11 spectrum of x: the |H|^2 terms cancel, Sigma_X is linear in H", worst_sig == 0, f"(largest: {worst_sig})")
    report("P12 Var(x_T) is linear in H", worst_var == 0, f"(largest: {worst_var})")
    report("P13 h_hat = H*h + xi has the spectrum S_h", worst_law == 0, f"(largest: {worst_law})")
    report("P14 |p / (1 + i w theta)| <= 1", worst_cl == 0, f"(largest excess: {worst_cl})")


# ---------------------------------------------------------------- part 4: Lemma 1, numerically
def markov_form(B, D, p, th):
    """The intervened system as one linear Markov system.

    State: (h, x, y, e1, e2). y = H * h with H = p / (1 + i w th) (dy = (p h - y) / th dt). xi has the spectrum
    (1 - |H|^2) S_h = 2 D_hh (w^2 th^2 + 1 - p^2) / ((1 + w^2 th^2)(b^2 + w^2)), b = B_hh. xi = r e1 + th de1/dt-form:
    we write xi = a1 e1 + a2 e2, with e1 an OU of rate b and e2 an OU of rate 1/th, driven by the SAME white noise.
    The channel input of x is h_hat = y + xi in place of h. The push on the target (the last x) stays h. If th = 0, H = p is a constant and xi = sqrt(1 - p^2) e1.
    Returns (Bx, Dx, index of h, indices of x)."""
    n = len(B) - 1
    b, dh = B[0, 0], D[0, 0]
    ch = -B[1:, 0].copy()                      # the input of h into x
    push = np.zeros(n); push[-1] = ch[-1]      # the last coordinate is the target: its input of h is the push
    ch[-1] = 0.0                               # the other inputs form the channel, which the filter changes
    if th == 0:
        N = 1 + n + 1
        Bx = np.zeros((N, N)); Dx = np.zeros((N, N))
        Bx[0, 0] = b; Dx[0, 0] = dh
        Bx[1:n + 1, 1:n + 1] = B[1:, 1:]
        Bx[1:n + 1, 0] = -(p * ch + push)       # p h in the channel, h in the push
        e = n + 1
        Bx[e, e] = b; Dx[e, e] = dh             # e1: an independent copy of h
        Bx[1:n + 1, e] = -np.sqrt(1 - p * p) * ch
        return Bx, Dx, 0, list(range(1, n + 1))
    # th > 0: y, and xi from one white noise through (i w th + sqrt(1-p^2)) / ((1 + i w th)(b + i w))
    N = 1 + n + 3
    Bx = np.zeros((N, N)); Dx = np.zeros((N, N))
    Bx[0, 0] = b; Dx[0, 0] = dh
    Bx[1:n + 1, 1:n + 1] = B[1:, 1:]
    Bx[1:n + 1, 0] = -push
    iy, i1, i2 = n + 1, n + 2, n + 3
    Bx[iy, iy] = 1 / th; Bx[iy, 0] = -p / th   # dy = (p h - y)/th
    # f = e1 (rate b, white noise sqrt(2 dh)), g = filter 1/(1 + i w th) applied to f: dg = (f - g)/th
    # xi = sqrt(1-p^2) g + th * (b g' ...): use xi = c1 g + c2 f with c1, c2 from partial fractions:
    # (i w th + s) / ((1 + i w th)(b + i w)) = A / (b + i w) + Bc / (1 + i w th), s = sqrt(1 - p^2)
    s = np.sqrt(1 - p * p)
    den = 1 - b * th
    if abs(den) < 1e-9:
        th = th * (1 + 1e-6); den = 1 - b * th; Bx[iy, iy] = 1 / th; Bx[iy, 0] = -p / th
    Acoef = (s - b * th) / den
    Bcoef = th * (1 - s) / den
    # 1/(b + i w) applied to white noise -> e1 with de1 = -b e1 dt + dW (scaled), 1/(1 + i w th) -> e2 with
    # de2 = -(e2 / th) dt + dW / th. Both from the same dW, scale sqrt(2 dh).
    Bx[i1, i1] = b
    Bx[i2, i2] = 1 / th
    Lw = np.zeros(N); Lw[i1] = 1.0; Lw[i2] = 1.0 / th
    Dx[np.ix_([i1, i2], [i1, i2])] = dh * np.outer(Lw[[i1, i2]], Lw[[i1, i2]])
    Bx[1:n + 1, iy] = -ch
    Bx[1:n + 1, i1] = -Acoef * ch
    Bx[1:n + 1, i2] = -Bcoef * ch
    return Bx, Dx, 0, list(range(1, n + 1))


def learning_rate(Bx, Dx, h, X):
    S = solve_continuous_lyapunov(Bx, 2 * Dx)
    c = S[X, h]
    cp = -(Bx @ S)[X, h]
    A = S[np.ix_(X, X)] - np.outer(c, c) / S[h, h]
    return float(c @ np.linalg.solve(A, cp) / S[h, h]), S


def part4():
    print("\nPart 4. Lemma 1 (l(H) >= 0 for a causal H) and Proposition 2, numerically, floating point")
    rng = np.random.default_rng(7)
    lmin, n, law_err, lpos, l0max = np.inf, 0, 0.0, np.inf, np.inf
    static_err = 0.0
    for t in range(300):
        dx = int(rng.integers(2, 5))
        B, D = draw(dx, block_noise=bool(t % 2))
        Bf = np.array([[float(v) for v in r] for r in B]); Df = np.array([[float(v) for v in r] for r in D])
        for p, th in [(0.0, 0.0), (float(rng.uniform()), 0.0), (float(rng.uniform()), float(np.exp(rng.uniform(-4, 4))))]:
            Bx, Dx, h, X = markov_form(Bf, Df, p, th)
            l, S = learning_rate(Bx, Dx, h, X)
            lmin = min(lmin, l); n += 1
            # Proposition 2: l(H) = B_hh (e^{2 I_H(X;h)} - 1) = B_hh a / (S_hh - a), a = c^T S_XX^-1 c
            c = S[X, h]
            a = float(c @ np.linalg.solve(S[np.ix_(X, X)], c))
            l_static = Bx[h, h] * a / (S[h, h] - a)
            static_err = max(static_err, abs(l - l_static) / max(abs(l), Bx[h, h] * 1e-12))
            if p > 0:
                lpos = min(lpos, l)
            else:
                l0max = min(l0max, l)
            if th > 0:
                # the law of h_hat = y + xi must be the law of h: same variance (a check of the Markov form)
                N = Bx.shape[0]; iy, i1, i2 = N - 3, N - 2, N - 1
                s = np.sqrt(1 - p * p); b = Bx[0, 0]; den = 1 - b * th
                a = np.zeros(N); a[iy] = 1; a[i1] = (s - b * th) / den; a[i2] = th * (1 - s) / den
                law_err = max(law_err, abs(a @ S @ a - S[0, 0]) / S[0, 0])
    report("L1 l(H) >= 0 for causal H (p in [0,1], theta >= 0, and H = 0)", lmin >= -1e-12,
           f"(smallest l over {n} cases: {lmin:.3e}. Over the cases with p > 0: {lpos:.3e})")
    report("L2 l(0) >= 0: the channel scrambled, the push kept (the case of Theorem 1)", l0max >= -1e-12,
           f"(smallest l(0): {l0max:.3e})")
    report("L1 check of the Markov form: Var(h_hat) = Var(h)", law_err < 1e-9, f"(largest relative error: {law_err:.1e})")
    report("S1 Proposition 2: l(H) = B_hh (exp(2 I_H(X;h)) - 1) for causal H", static_err < 1e-6,
           f"(largest relative error over {n} cases: {static_err:.1e})")


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
    print("\nAll checks pass." if not FAILS else f"\n{len(FAILS)} checks FAIL: {FAILS}")
    sys.exit(1 if FAILS else 0)
