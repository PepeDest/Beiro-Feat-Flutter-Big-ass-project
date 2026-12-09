# Proofs of paper E: causal garblings of a linear pathway

This file gives the two theorems of paper E with each step. The numbers follow the paper. In `docs/E2.md` of the
repository the same theorems are numbered 2 and 3. The script `check_proofs.py` checks the steps numerically.
It runs in about 3 minutes on a laptop and needs only `numpy` and `scipy`.

## Setting

- The signal s(t) is stationary and Gaussian, with autocovariance C_s(τ).
- The response is a = k ∗ ŝ + n, with a causal kernel k (k(t) = 0 for t < 0) and a noise n independent of s.
- The garbling is ŝ = h ∗ s + ξ. Here h is a real, causal, stable filter (a finite measure on [0, ∞)) with frequency
  response H(ω) and |H(ω)| ≤ 1 for all real ω. ξ is a Gaussian noise independent of s, with spectrum
  (1 − |H|²) S_s(ω). So ŝ has the law of s.
- The viability is V(H) = Cov(a(t), s(t)) in the stationary state.
- Laplace transform: F̂(z) = ∫₀^∞ e^{−zt} f(t) dt. Fourier convention: H(ω) = Ĥ(iω).
- Information rate (shallow gradient): İ(H) = (1/4π) ∫ |H|² w dω, with w = S_s |K|² / N.

## Theorem 1

**Assumptions.**
(i) C_s(τ) = ∫ e^{−λ|τ|} μ(dλ), with μ a nonzero positive finite measure on (0, ∞).
(ii) K̂(λ) > 0 for μ-almost all λ.

**Claim.** V(H) = ∫ K̂(λ) Ĥ(λ) μ(dλ). If V(H) ≥ V(1), then H ≡ 1.

**Step 1.** a(t) = (k ∗ h ∗ s)(t) + (k ∗ ξ)(t) + n(t). The last two terms are independent of s, so
V(H) = Cov((k ∗ h ∗ s)(t), s(t)) = ∫ (k ∗ h)(τ) C_s(τ) dτ. The kernel k ∗ h is causal, so the integral runs over τ ≥ 0,
where |τ| = τ.

**Step 2.** Insert (i): V(H) = ∫₀^∞ (k ∗ h)(τ) ∫ e^{−λτ} μ(dλ) dτ. The double integral converges absolutely (k ∗ h is
integrable and μ is finite), so Fubini allows the exchange: V(H) = ∫ [∫₀^∞ (k ∗ h)(τ) e^{−λτ} dτ] μ(dλ). The inner
integral is the Laplace transform of a convolution, K̂(λ) Ĥ(λ).

**Step 3.** Ĥ is analytic and bounded in the open right half plane, continuous up to the imaginary axis, with boundary
values H(ω). By the Poisson representation of bounded analytic functions in a half plane,
|Ĥ(z)| ≤ sup_ω |H(ω)| ≤ 1 for Re z > 0. Because h is real, Ĥ(λ) is real for real λ > 0. So Ĥ(λ) ≤ 1.

**Step 4.** V(1) = ∫ K̂(λ) μ(dλ), so V(1) − V(H) = ∫ K̂(λ) (1 − Ĥ(λ)) μ(dλ). By (ii) and Step 3, the integrand is ≥ 0.
If V(H) ≥ V(1), the integral is ≤ 0, so it is 0, and Ĥ(λ) = 1 for μ-almost all λ. μ is not zero, so there is a
λ₀ > 0 with Ĥ(λ₀) = 1.

**Step 5.** |Ĥ| ≤ 1 in the open half plane, and |Ĥ(λ₀)| = 1 at an inner point. By the maximum modulus principle, Ĥ is
constant, and the constant is Ĥ(λ₀) = 1. ∎

**Point to check.** Step 3 needs h to be a finite measure (a stable filter). For a filter that is only bounded on the
axis (H in H∞), the same holds by the Poisson representation of H∞ functions.

**Corollary 1 (E. coli).** The velocity is an Ornstein–Uhlenbeck process: μ is a point mass at λ > 0. The kernel is
k(t) = G (1 − e^{−t/τ1}) e^{−t/τ2} ≥ 0 for t ≥ 0, so K̂(λ) = (G/τ1) / ((1/τ2 + λ)(1/τ1 + 1/τ2 + λ)) > 0. A further
causal stage with a kernel m ≥ 0 gives the kernel m ∗ k ≥ 0, with a positive Laplace transform.

## Theorem 2

**Assumptions.** One decay rate: C_s(τ) = σ² e^{−λ|τ|}, and K̂(λ) > 0. P(ω) = λ / (π (λ² + ω²)), so ∫ P dω = 1.

**Claim.** For 0 ≤ δ < 1, the minimum of İ(H) over causal H with |H| ≤ 1 and V(H) ≥ (1 − δ) V(1) is reached by the
outer function with modulus u(ω) = min(1, sqrt(ν P(ω) / (2 w(ω)))), where ν ≥ 0 solves ∫ P ln u dω = ln(1 − δ).

**Step 1.** By Theorem 1, V(H) = σ² K̂(λ) Ĥ(λ), so the constraint is Ĥ(λ) ≥ 1 − δ > 0.

**Step 2.** For H in H∞ of the right half plane, H = B · S_inner · O, with B a Blaschke product, S_inner a singular
inner function and O the outer function with |O| = |H| on the axis. |B| ≤ 1 and |S_inner| ≤ 1 inside, and
ln |O(λ)| = ∫ P ln |H| dω. So ln |Ĥ(λ)| ≤ ∫ P ln |H| dω, with equality for H = O.

**Step 3.** A feasible H has ln(1 − δ) ≤ ln Ĥ(λ) ≤ ln |Ĥ(λ)| ≤ ∫ P ln |H|. The objective depends only on |H|. So the
minimum over feasible H is at least the minimum of ∫ u² w over measurable u with 0 ≤ u ≤ 1 and ∫ P ln u ≥ ln(1 − δ).

**Step 4.** This problem is convex: the objective is convex in u, and the set {u : ∫ P ln u ≥ c} is convex because ln
is concave. Slater's condition holds (u = 1 is strictly feasible for δ > 0). The Lagrangian
∫ (u² w − ν P ln u) gives, at each ω, 2 u w = ν P / u where 0 < u < 1, and u = 1 where the cut binds. So
u = min(1, sqrt(ν P / (2 w))). The constraint is active at the optimum (else a smaller u would do better), which sets ν.

**Step 5.** The outer function O with |O| = u is causal and |O| ≤ 1. u is even in ω, so O(−ω) = conj(O(ω)), and its
impulse response is real. ln O(λ) = ∫ P ln u = ln(1 − δ), with a zero imaginary part at real λ (the Poisson integral
of an even function and the conjugate Poisson integral of an even function at a real point). So Ô(λ) = 1 − δ, and O is
feasible. It reaches the lower bound of Step 3. ∎

**Remark.** At δ = 0, Step 3 needs ∫ P ln u ≥ 0 with u ≤ 1, so u = 1 almost everywhere. This is Theorem 1 again for
one decay rate.

**Points to check.** Step 2 (the inner-outer factorization in the half plane), and that the outer function built from
a modulus u with ∫ |ln u| P dω < ∞ is in H∞ (it is, because u ≤ 1).
