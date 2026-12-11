# Proof of Theorem 4 and its corollaries (niche K)

Written 2026-12-11. This file gives Theorem 4 of `docs/K.md` with a full proof, and closes the "boundary" gap that
`docs/K.md` left open: the case where the smallest value of Φ is exactly 0. The new part is statement (a′) below. The
runs of K1 and K5 used the older form, and their labels and verdicts do not change (see the last section).

`check_theorem4.py` checks each step numerically (11 checks, about 1 minute). The checks do not replace the proofs. They
catch an error in a formula, a sign or a factor. No expert has checked this file yet.

**What we ask the reader to check.** For each statement: (1) Are the assumptions complete? (2) Is each step of the proof
correct? (3) Is the statement in the literature (we cite what we know)?

## 0. Setting

- h is the impulse response of a real, causal, stable garbling. H(iω) is its frequency response and Ĥ(s) its Laplace
  transform. The garbling keeps the law of the signal: |H(iω)| ≤ 1. Then Ĥ is analytic in Re s > 0, |Ĥ| ≤ 1 there,
  and Ĥ is real on the real axis (h is real). We call such an Ĥ a real Schur function.
- The viability is affine in H and reads Ĥ at a finite set of points of the open right half plane:

  V(H) − V(1) = Re Σ_j b_j (Ĥ(s_j) − 1),  Re s_j > 0,

  where the set {(s_j, b_j)} is closed under complex conjugation (if (s, b) is in it, so is (s̄, b̄)).
- Φ(t) = Re Σ_j b_j s_j / (s_j² + t²) for t ∈ [0, ∞), and Ψ = Re Σ_j b_j s_j. Because the set is closed under
  conjugation, Φ(t) is a real rational function of t². s_j² + t² ≠ 0, because s_j = ±it is not in Re s > 0. As
  t → ∞, Φ(t) = Ψ / t² + O(t⁻⁴).
- "Every bit counts" means: V(H) ≥ V(1) only for Ĥ ≡ 1. "Wasted bits" means: some Ĥ with |H(iω)| < 1 at all ω has
  V(H) > V(1). (With |H| < 1 the garbling noise is not zero at any frequency, so the channel carries less information.)

## 1. A lemma on bounded positive-real functions

**Lemma 1.** Let g be analytic in Re s > 0, with Re g ≥ 0 there, g real on the real axis, and g bounded. Then

  g(s) = ∫_{[0,∞)} 2s / (s² + t²) ρ(dt),

with ρ a positive measure on [0, ∞) with ∫ ρ(dt) / (1 + t²) < ∞, and ρ has no atoms (no point masses).

*Proof.* (i) Put F(w) = i g(−iw) for Im w > 0. Then −iw is in Re s > 0, and Im F(w) = Re g(−iw) ≥ 0. So F is a
Nevanlinna (Pick) function, and F(w) = α + βw + ∫_ℝ (1/(x − w) − x/(1 + x²)) μ(dx), with α real, β ≥ 0, μ ≥ 0 and
∫ μ(dx)/(1 + x²) < ∞.
(ii) Back to g: g(s) = −iF(is) = −iα + βs + ∫ −i (1/(x − is) − x/(1 + x²)) μ(dx). g is real on the real axis, so
α = 0 and μ is symmetric: μ(dx) = μ(−dx). For a pair x, −x: −i[1/(x − is) + 1/(−x − is)] = 2s / (s² + x²), and the
two terms −x/(1 + x²) cancel. So g(s) = βs + ∫_{[0,∞)} 2s/(s² + t²) ρ(dt), with ρ the measure μ folded on [0, ∞)
(the atom at 0, if any, counts once: −i/(−is) = 1/s = (1/2)(2s/s²)).
(iii) g is bounded: g(σ)/σ → β as σ → ∞ on the real axis, and each term of the integral has a real part ≥ 0. So
β = 0.
(iv) An atom ρ({t₀}) = m > 0 with t₀ > 0: at s = σ + i t₀, the term m · 2s/(s² + t₀²) has a real part of about m/σ
as σ → 0⁺, and all other terms have a real part ≥ 0. So Re g(σ + i t₀) → ∞, which is not bounded. An atom at t₀ = 0
gives the term 2m/s, and Re g(σ) ≥ 2m/σ → ∞. So ρ has no atoms. ∎

Check C1: for random real Schur Ĥ and g = 1 − Ĥ, the representation holds with ρ(dt) = Re g(it) dt / π (the
Stieltjes inversion), to 4 × 10⁻¹².

## 2. Theorem 4

**Theorem 4.**
(a′) If Φ(t) ≥ 0 for all t ∈ [0, ∞) and Φ is not identically 0, then V(H) ≥ V(1) gives Ĥ ≡ 1. Every bit counts.
(b) If Φ(t₀) < 0 for some t₀ ∈ [0, ∞), then there is a real Schur Ĥ with |H(iω)| < 1 at all ω and V(H) > V(1).
The channel carries wasted bits. (Ψ < 0 is a special case: then Φ(t) < 0 for all large t.)
(c) If Φ ≡ 0, then V(H) = V(1) for every Ĥ. The viability does not use the channel at all.

The three cases cover all sets {(s_j, b_j)}. In `docs/K.md`, case (a) needed Φ > 0 and Ψ > 0. (a′) is stronger: it
also covers a Φ ≥ 0 with zeros, which `docs/K.md` called "boundary".

*Proof of (a′).* Put g = 1 − Ĥ. |Ĥ| ≤ 1 gives Re g ≥ 0 and |g| ≤ 2, and g is real on the real axis. By Lemma 1,
g(s) = ∫ 2s/(s² + t²) ρ(dt) with no atoms. The set {s_j} is finite, so the sum and the integral change order, and

  L(g) := Re Σ_j b_j g(s_j) = 2 ∫ Φ(t) ρ(dt).

V(H) − V(1) = −L(g). If V(H) ≥ V(1), then L(g) ≤ 0. But Φ ≥ 0, so L(g) ≥ 0. Thus L(g) = 0, and ρ puts no mass where
Φ > 0. Φ is a nonzero rational function of t², so its zero set in [0, ∞) is finite. A measure with no atoms on a finite
set is 0. So ρ = 0, g ≡ 0 and Ĥ ≡ 1. ∎

*Proof of (b).* Take t₀ with Φ(t₀) < 0 and put g₀(s) = s/(s² + t₀²) (for t₀ = 0, g₀(s) = 1/s). For ε > 0 let

  Ĥ_ε(s) = (1 − εg₀(s)) / (1 + εg₀(s)) = (s² − εs + t₀²) / (s² + εs + t₀²)  (for t₀ = 0: (s − ε)/(s + ε)).

Its poles are the roots of s² + εs + t₀², with real part −ε/2 (or real and negative), so Ĥ_ε is causal and stable. On
the imaginary axis g₀(iω) is purely imaginary, so |Ĥ_ε(iω)| = 1: an all-pass filter. 1 − Ĥ_ε = 2εg₀/(1 + εg₀), so
L(1 − Ĥ_ε) = 2εL(g₀) + O(ε²) = 2εΦ(t₀) + O(ε²) < 0 for a small ε, and V(Ĥ_ε) > V(1). Now take (1 − η)Ĥ_ε with a small
η > 0. V is affine in Ĥ, so V((1 − η)Ĥ_ε) − V(Ĥ_ε) = −η Re Σ_j b_j Ĥ_ε(s_j) → 0 as η → 0, and V((1 − η)Ĥ_ε) > V(1) for
a small η. Its modulus on the imaginary axis is 1 − η < 1. ∎
(For Ψ < 0 the witness g₀(s) = s, Ĥ_ε = (1 − εs)/(1 + εs), also works: L(1 − Ĥ_ε) = 2εΨ + O(ε²).)

*Proof of (c).* If Φ ≡ 0, then L(g) = 2 ∫ Φ ρ = 0 for every g = 1 − Ĥ, so V(H) = V(1). ∎

**What the witness means.** The all-pass Ĥ_ε changes only the timing of the signal, not its content. If a pure change of
timing raises the viability, the system reads the signal at the wrong time. Then a small loss of content does not lower
the viability below V(1).

**Points to check.**
1. Lemma 1 (ii): the folding of μ on [0, ∞) and the atom at 0.
2. Lemma 1 (iv): the argument that a bounded g has no atoms. (a′) rests on it.
3. (a′): the exchange of the finite sum and the integral. Each integral converges, because |2s/(s² + t²)| ≤ C/(1 + t²)
   for a fixed s in Re s > 0.

Checks: C2 (case (a) and the boundary case (a′), with 18 000 random real Schur functions), C3 (the witness of (b), its
first-order slope 2εΦ(t₀), and the step with 1 − η).

## 3. Corollary 4.1: a calm world (completely monotone signals)

Take V(H) = Cov((k ∗ h ∗ s)(t), s(t)) with a completely monotone signal: C_s(τ) = ∫ e^{−λ|τ|} μ(dλ), μ ≥ 0. For a
discrete μ = Σ c_j δ_{λ_j}, the points are s_j = λ_j (real) and b_j = c_j K̂(λ_j) times a positive constant, so
V(1) is Σ_j b_j times that constant.

**Corollary 4.1.** There is a completely monotone signal with V(1) > 0 for which the pathway k carries wasted bits if
and only if K̂(λ) changes sign on (0, ∞).

*Proof.* If K̂ ≥ 0 on (0, ∞) (or ≤ 0, then multiply by −1), every b_j ≥ 0, and Φ(t) = Σ_j b_j λ_j/(λ_j² + t²) ≥ 0.
If V(1) > 0, some b_j > 0, so Φ is not 0, and (a′) gives "every bit counts". (For a μ that is not discrete, the same
holds by Theorem 2 of `docs/E2.md`.) If K̂(λ₁) > 0 > K̂(λ₂), take two point masses. Put b₁ = 1 and b₂ = −β:
- for λ₁ < λ₂, take λ₁/λ₂ < β < 1. Then V(1) ∝ 1 − β > 0 and Ψ = λ₁ − βλ₂ < 0;
- for λ₁ > λ₂, take λ₂/λ₁ < β < 1. Then V(1) > 0 and Φ(0) = 1/λ₁ − β/λ₂ < 0.

The weights c₁ = b₁/K̂(λ₁) and c₂ = b₂/K̂(λ₂) are both positive, so the signal is completely monotone. (b) gives wasted
bits. ∎

Check: C5 (2000 random pairs λ₁, λ₂).

## 4. Corollary 4.2: one oscillating mode

Take C_s(τ) = σ² e^{−λ|τ|} cos(Ωτ), with z = λ + iΩ. Then V(H) = σ² Re[K̂(z) Ĥ(z)], so the set is {(z, σ²K̂(z)/2),
(z̄, σ²K̂(z̄)/2)}. Put θ = arctan(Ω/λ) ∈ (0, π/2), and let φ be the phase of K̂(z), with the sign of K̂ chosen so that
V(1) > 0 (|φ| < π/2).

**Corollary 4.2.** Every bit counts if and only if |φ| ≤ π/2 − θ. Otherwise the channel carries wasted bits.

*Proof.* Φ(t) = σ² Re[K̂(z) z / (z² + t²)] = σ² (Re[K̂ z z̄²] + t² Re[K̂ z]) / |z² + t²|². The numerator is linear in
t², so Φ ≥ 0 on [0, ∞) if and only if Re[K̂ z̄] ≥ 0 (t = 0, after division by |z|²) and Re[K̂ z] ≥ 0 (t → ∞). With
K̂ = |K̂|e^{iφ} and z = |z|e^{iθ}, these are cos(φ − θ) ≥ 0 and cos(φ + θ) ≥ 0, that is |φ| + θ ≤ π/2. At equality
only one of the two is 0 (θ > 0), so Φ is not identically 0, and (a′) applies. If |φ| + θ > π/2, Φ < 0 at t = 0 or
for large t, and (b) applies. ∎

`docs/K.md` stated the condition with a strict inequality and called the equality "boundary". By (a′), the equality is
"every bit counts".

Check: C4 (4000 random φ, θ).

## 5. Corollary 4.3: the linear systems of niche J

The setting of `docs/J.md` (J1): h is a scalar Ornstein–Uhlenbeck process with rate λ and noise D_hh, the agent is
dx = (−B_XX x + b_s ĥ + b_p h) dt + noise, the garbling acts on the channel b_s, and the viability is −Var(x_T).

**Corollary 4.3.** V(H) − V(1) = Re Σ_j r_j (Ĥ(s_j) − 1), with s_j ∈ {λ} ∪ eig(B_XX), r_j = Res(F, s_j) and

  F(s) = 4 D_hh / (λ² − s²) · u_T(s) · ṽ_T(s),  u_T(s) = e_Tᵀ (sI + B_XX)⁻¹ b_s,  ṽ_T(s) = e_Tᵀ (B_XX − sI)⁻¹ b_p,

if all these poles are simple.

*Proof.* (i) By Proposition 3 of `paper_j/proofs/PROOFS.md`, the part of the spectral density of x_T that depends on
H is S_h · 2 Re[H u_T(iω) conj(w_T(iω))], with S_h(ω) = 2D_hh/(λ² + ω²) and w_T(iω) = e_Tᵀ (iω + B_XX)⁻¹ b_p. B_XX
and b_p are real, so conj(w_T(iω)) = ṽ_T(iω).
(ii) So Var(x_T)(H) − Var(x_T)(1) = (1/2π) ∫ 2 Re[(H − 1) S_h u_T ṽ_T] dω = 2 Re (1/2πi) ∫_{iℝ} F₀(s)(Ĥ(s) − 1) ds,
with F₀(s) = 2D_hh/(λ² − s²) · u_T(s) ṽ_T(s).
(iii) F₀(s) = O(|s|⁻⁴) and Ĥ − 1 is bounded, so the contour closes in Re s > 0. The path runs clockwise around that
half plane, so (1/2πi) ∫_{iℝ} = −Σ Res over Re s > 0. The poles of F₀ there are s = λ (from 1/(λ² − s²)) and the
eigenvalues of B_XX (from ṽ_T). The poles of u_T are at −eig(B_XX), in Re s < 0. Ĥ is analytic in Re s > 0.
(iv) V = −Var(x_T). So V(H) − V(1) = 2 Re Σ_j Res(F₀, s_j)(Ĥ(s_j) − 1) = Re Σ_j r_j (Ĥ(s_j) − 1), with F = 2F₀. ∎

Check: C6 compares the formula with an exact Lyapunov solve of the garbled system (a constant gain with the noise that
keeps the law of h, and all-pass filters, which need no noise), on 200 random systems. The largest error is 6 × 10⁻¹⁴
of Var(x_T). This is a check after the K5 run. It is stronger than the rule K5a (which failed because of the frequency
grid of J, see `docs/K.md`).

## 6. What changes for the runs of K1 and K5

Nothing in the verdicts. The rules of K1 and K5 were fixed before their runs, and they stay as they are. Two remarks:
- K5 counted 73 J3 networks as "boundary" (|min Φ̃| ≤ 10⁻⁹ Σ|r_j|). By (a′), a network with Φ ≥ 0 exactly and a zero is
  in case (a). A tolerance band cannot tell an exact zero from a small negative value, so the 73 stay "boundary" in the
  counts. An exact test (the sign of a polynomial in t², see `docs/ROADMAP_NEXT.md`, step T2) can decide them.
- K1 called a point z with |Re K̂(z)| ≤ 10⁻¹² |K̂(z)| "boundary". By Corollary 4.2, the exact equality is "every bit
  counts".

## 7. Literature that we know

- The representation of Lemma 1 (i)-(ii) is the Nevanlinna (or Herglotz) representation of a function with a
  nonnegative imaginary part in the upper half plane, written for the right half plane. In circuit theory these are the
  positive-real functions.
- An all-pass filter that improves a viability by a change of timing only is, as far as we know, a new use. We have not
  found Theorem 4 (a′)/(b) in the literature. This is the result of a search, not a proof.
