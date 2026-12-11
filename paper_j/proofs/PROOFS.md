# Proofs of the paper "Used information with a thermodynamic price"

This file gives each mathematical statement of the paper with its full proof. `check_proofs.py` checks each algebraic
step in exact rational arithmetic on random systems, and checks Lemma 1 numerically. The checks do not replace the
proofs. They catch an error in a formula or a sign.

**What we ask the reader to check.** For each statement: (1) Are the assumptions complete? (2) Is each step of the proof
correct? (3) Is the statement new, as far as you know, or is it in the literature (we cite what we know)?

Run the checks: `python check_proofs.py` (Python 3.9 or later, numpy, scipy). It needs about 3 seconds and prints
PASS or FAIL for each check.

**The numbers in this file and in the paper.** This file numbers some statements in another way than the paper:

| Paper | This file |
|---|---|
| Proposition 1 (a), (b): q_X − σ_X = l_X, σ_X ≥ 0 | Proposition 1 (c), (d), (e) |
| Proposition 1 (c): l_X is the learning rate and the information flow | Proposition 2 |
| (not numbered) the intervention keeps the law of h, and Var(target) is affine in H | Proposition 3 |
| Lemma 1 | Lemma 1 |
| Theorem 1 | Theorem 1 |
| Proposition 2: the learning rate is a function of the static information | Proposition 4 (Section 3b) |

## 0. Setting and notation

- z = (h, x) ∈ ℝ^{1+n}. h is the environment (a scalar), x = (x_1, …, x_n) is the agent X.
- dz = −B z dt + √(2D) dW. B is stable (all eigenvalues have a positive real part). D is symmetric positive
  semidefinite, with D_hh > 0 and D_XX positive definite.
- **Autonomous environment:** B_hx = 0. **No common noise:** D_hx = 0. (Then the system is bipartite between h and X.
  Inside X, the noise can be correlated: D_XX need not be diagonal. We call this "block noise".)
- S is the stationary covariance: B S + S Bᵀ = 2D (the Lyapunov equation). S is positive definite.
- M = B − D S⁻¹. The stationary probability current is J(z) = −M z p(z), with p the Gaussian density N(0, S).
- Each coordinate i has mobility 1 and temperature D_ii. This is a modelling choice. It gives the word "heat" its
  meaning. In the chemical networks of the paper, B and D come from the linear noise approximation, and the "heat" is
  the heat of this linear description, not the entropy production of the chemistry.

## 1. Thermodynamics of the agent (the second law of X)

**Definitions.** For a diagonal D:
- partial entropy production of coordinate i: σ_i = (M S Mᵀ)_ii / D_ii,
- heat rate of coordinate i (entropy given to its bath per unit time, in units of k_B): q_i = (B S Mᵀ)_ii / D_ii,
- learning rate (information flow) of X: l_X = Σ_{i∈X} M_ii.

For block noise (D_XX not diagonal): σ_X = tr(D_XX⁻¹ (M S Mᵀ)_XX), q_X = tr(D_XX⁻¹ (B S Mᵀ)_XX), l_X = tr(M_XX).
With a diagonal D_XX these are the sums of σ_i, q_i and M_ii over X.

**Proposition 1.** (a) tr M = 0. (b) q_i − σ_i = M_ii (diagonal D). (c) q_X − σ_X = l_X (block noise). (d) σ_i ≥ 0 and
σ_X ≥ 0. (e) So q_X ≥ l_X.

*Proof.* (a) Multiply the Lyapunov equation by S⁻¹ on the right: B + S Bᵀ S⁻¹ = 2 D S⁻¹. Take the trace:
2 tr B = 2 tr(D S⁻¹). So tr M = tr B − tr(D S⁻¹) = 0.

(b) and (c) B = M + D S⁻¹, so B S Mᵀ = M S Mᵀ + D Mᵀ. With D_hx = 0, the block (D Mᵀ)_XX equals D_XX (Mᵀ)_XX. So
D_XX⁻¹ (B S Mᵀ)_XX − D_XX⁻¹ (M S Mᵀ)_XX = (Mᵀ)_XX, and the trace is tr M_XX = l_X. This is (c). For a diagonal D, the
same computation on the entry (i, i) gives (b).

(d) M S Mᵀ is positive semidefinite (S is positive definite), so its principal block (M S Mᵀ)_XX is positive
semidefinite. D_XX⁻¹ is positive definite. The trace of the product of a positive definite matrix and a positive
semidefinite matrix is ≥ 0 (write D_XX⁻¹ = L Lᵀ, then tr(L Lᵀ P) = tr(Lᵀ P L) ≥ 0). For a diagonal D, σ_i is a diagonal
entry of a positive semidefinite matrix divided by D_ii > 0.

(e) follows from (c) and (d). ∎

Checks: P1, P2, P3, P4 (exact identities), P7, P8, P10 (exact signs).

**Proposition 2 (l_X is the learning rate).** Under the assumptions of Section 0,
l_X = d/dτ `I(X_{t+τ}; h_t)` at τ = 0⁺, and l_X equals the information flow of HorowitzEsposito14.

*Proof.* (i) Information flow. With J = −M z p and ∇ ln p = −S⁻¹ z:
∫ J_X · ∇_X ln p dz = E[(M z)_X · (S⁻¹ z)_X] = Σ_{i∈X} (M S S⁻¹)_ii = Σ_{i∈X} M_ii.
The flow of HorowitzEsposito14 is ∫ J_X · ∇_X ln [p(x, h) / p(x)] dz. The term with ln p(x) is zero in the steady
state: integrate by parts, and use ∇_X · ∫ J_X dh = 0, which follows from ∇ · J = 0 and ∫ ∂_h J_h dh = 0.

(ii) Learning rate. The lagged cross-covariance is C(τ) = Cov(x_{t+τ}, h_t) = [e^{−Bτ} S]_{X,h}, so
c = C(0) = S_{X,h} and c' = dC/dτ(0⁺) = −[B S]_{X,h}. For jointly Gaussian variables,
`I(X_{t+τ}; h_t)` = ½ ln det S_XX − ½ ln det(S_XX − C(τ) C(τ)ᵀ / S_hh). The derivative at τ = 0 is
cᵀ A⁻¹ c' / S_hh, with A = S_XX − c cᵀ / S_hh.

(iii) The identity cᵀ A⁻¹ c' / S_hh = tr M_XX holds for every stable B with B_hx = 0 and D_hx = 0. We verify it in
exact arithmetic (check P5), and we give the algebra here. The (X, h) block of the Lyapunov
equation, with B_hx = 0 and D_hx = 0, reads B_XX c + B_Xh S_hh + c B_hh = 0. So c' = −B_XX c − B_Xh S_hh = c B_hh.
Then cᵀ A⁻¹ c' / S_hh = B_hh cᵀ A⁻¹ c / S_hh. On the other side, the Schur complement gives
(S⁻¹)_hh = 1 / (S_hh − cᵀ S_XX⁻¹ c), and tr M_XX = −tr M_hh = −(B_hh − D_hh (S⁻¹)_hh) by (a).
The h-row of the Lyapunov equation gives 2 B_hh S_hh = 2 D_hh, so D_hh = B_hh S_hh, and
tr M_XX = B_hh (S_hh (S⁻¹)_hh − 1) = B_hh cᵀ S_XX⁻¹ c / (S_hh − cᵀ S_XX⁻¹ c).
By the Sherman–Morrison formula, cᵀ A⁻¹ c / S_hh = cᵀ S_XX⁻¹ c / (S_hh − cᵀ S_XX⁻¹ c). So both sides are equal. ∎

Checks: P5, P6.

**Remark (a tighter form, the linear case of MatsumotoSasaDechant25, Eq. (49)).** For a diagonal D, by the
Cauchy–Schwarz inequality, l_X² ≤ σ_X · Σ_{i∈X} D_ii (S⁻¹)_ii, so q_X ≥ l_X + l_X² / Σ_{i∈X} D_ii (S⁻¹)_ii.
Check: P9. The paper does not use this form for its results.

## 2. The intervention on the channel

The agent gets the environment in two ways: the **channel** (the input b_s h into the sensor coordinates) and the
**push** (the input b_p h into the target coordinate T). The intervention changes only the channel. The sensor gets
ĥ = H ∗ h + ξ in place of h. H(ω) is a linear filter with |H(ω)| ≤ 1. ξ is a stationary Gaussian noise, independent of
h and of all the noises of the system, with spectrum (1 − |H|²) S_h, where S_h(ω) = 2 D_hh / (B_hh² + ω²).

**Proposition 3.** (a) ĥ has the law of h (the same spectrum S_h). (b) The stationary covariance Σ_X(H), the
cross-covariance c(H) = Cov(x, h) and κ(H) = Cov(ĥ, h) are affine in H (the terms in |H|² cancel). (c) The target
variance Var(x_T)(H) is affine in H.

*Proof.* (a) S_ĥ = |H|² S_h + (1 − |H|²) S_h = S_h. (b) With G(ω) = (iω + B_XX)⁻¹, u = G b_s and w = G b_p, the
part of the spectral density of x that comes from h and ξ is
S_h [(u H + w)(u H + w)* + u u* (1 − |H|²)] = S_h [u u* + w w* + H u w* + conj(H) w u*].
The noise of the agent adds a term that does not depend on H. Integrate over ω: Σ_X(H) is affine in H. The same holds
for c(H) = (1/2π) ∫ S_h (u H + w) dω and for κ(H) = (1/2π) ∫ S_h H dω. (c) Var(x_T) is the (T, T) entry of Σ_X. ∎

Checks: P11, P12, P13 (exact, pointwise in ω).

**Consequence.** For each H, the learning rate l(H) = d/dτ `I(X_{t+τ}; h_t)` at 0⁺ of the intervened process has the
form of Proposition 2 (ii), with c(H), c'(H) = −B_XX c(H) + b_s κ(H) + b_p S_hh, and A(H) = Σ_X(H) − c cᵀ / S_hh.
The code computes these integrals on a frequency grid. Its check J1a compares it with an exact Markov form of the
filter (below), to 7 × 10⁻⁶ relative.

**The causal class C.** H(ω) = p / (1 + iωθ), p ∈ [0, 1], θ ≥ 0. |H| ≤ 1 (check P14), and H is the transfer function of
a causal first-order low-pass filter. H = 1 (p = 1, θ = 0) is the actual system. H = 0 (p = 0) is the full scrambling
of the channel.

## 3. Lemma 1: l(H) ≥ 0 for a causal H

**Lemma 1.** If H is causal (in particular every H of class C, and H = 0), then l(H) ≥ 0.

*Proof.* h is an autonomous Markov process. With a causal H, x_t is a function of the past of h (up to t), of ξ, and of
the noises of the agent. ξ and the noises of the agent are independent of h. The new noise of h after t is independent
of all of these. So X_t → h_t → h_{t+τ} is a Markov chain for τ > 0. By the data processing inequality,
`I(X_t; h_{t+τ})` ≤ `I(X_t; h_t)`.
In the steady state, f(τ) = `I(X_{t+τ}; h_{t+τ})` does not depend on τ. Write `I(X_{t+a}; h_{t+b})` = g(a, b). The function g
is differentiable in each argument at (0, 0⁺), because the Gaussian mutual information is a smooth function of the
cross-covariance Cov(x_{t+a}, h_{t+b}), and this cross-covariance is differentiable in a and in b for a, b ≥ 0 near 0.
Then 0 = f'(0) = ∂_a g(0, 0) + ∂_b g(0, 0). The first term is l(H) by definition. The second term is ≤ 0, by the data
processing inequality above. So l(H) ≥ 0. ∎

**Remark.** A non-causal H (complex H with a phase lead, or a real H that is not constant) can give l(H) < 0, because
then X_t can carry information about the future of h. In the paper, the classes A (complex) and Z (real) give U < 0 in
1386 and 378 of 1388 helpful systems.

**Point to check.** The step "f'(0) = ∂_a g + ∂_b g" needs g to be differentiable at (0, 0) from the side a ≥ 0, b ≥ 0.
For an Ornstein–Uhlenbeck process, the covariance e^{−B|τ|} S has a kink at τ = 0, but each one-sided derivative exists.
We use only one-sided derivatives with a ≥ 0 and b ≥ 0, and both are taken from the right.

Checks: L1 and L2 (numerical, 900 random cases, with an exact Markov form of the filter, and a push on the target).
The Markov form: y = H ∗ h is the state dy = (p h − y)/θ dt. ξ is one white noise through the filter
(iωθ + √(1−p²)) / ((1 + iωθ)(B_hh + iω)), written as two Ornstein–Uhlenbeck states driven by the same noise. The check
"Var(ĥ) = Var(h)" tests this construction.

## 3b. Proposition 4 (Proposition 2 of the paper): the learning rate and the static information

An anonymous referee pointed out this identity (2026-12-09).

**Proposition 4.** If H is causal and h is a scalar Ornstein–Uhlenbeck process (B_hx = 0, D_hx = 0, as in Section 0),
then l(H) = B_hh (e^{2 I_H(X;h)} − 1), with I_H(X;h) the stationary mutual information between X_t and h_t, in nats.

*Proof.* (i) With a causal H, X_t is a function of the past of h (up to t), of ξ, and of the noises of the agent, and
these noises are independent of h. h is Markov: h_{t+τ} = e^{−B_hh τ} h_t + ζ, with ζ independent of the past of h and
of all the other noises. So for τ ≥ 0, Cov(X_t, h_{t+τ}) = e^{−B_hh τ} c, with c = Cov(X_t, h_t).
(ii) For jointly Gaussian X (a vector) and h (a scalar), I(X; h) = −½ ln(1 − cᵀ Σ_X⁻¹ c / S_hh), with Σ_X the
stationary covariance of X. With (i), I(X_t; h_{t+τ}) = −½ ln(1 − e^{−2 B_hh τ} a / S_hh), a = cᵀ Σ_X⁻¹ c.
Its derivative at τ = 0⁺ is −B_hh a / (S_hh − a).
(iii) In the proof of Lemma 1, 0 = ∂_a g + ∂_b g at (0, 0⁺), and ∂_a g = l(H). The derivative in (ii) is ∂_b g. So
l(H) = B_hh a / (S_hh − a).
(iv) From (ii) at τ = 0, e^{2 I_H} = S_hh / (S_hh − a), so e^{2 I_H} − 1 = a / (S_hh − a). This gives the claim. ∎

**Consequences.** Lemma 1 follows at once (a ≥ 0 because Σ_X is positive definite). With H = 1 this is step (iii) of
Proposition 2. The used flow is U_C = B_hh (e^{2 I_{H*}} − e^{2 I_0}), a difference of static informations at the best
feasible filter H* and at H = 0. With an environment that is not scalar or not Markov, step (i) fails, and the learning
rate and the static information differ.

Check: S1 (numerical, floating point, the same 900 cases as L1, with the exact Markov form of the filter).

## 4. Theorem 1: the used flow has a thermodynamic price

**Definition (the used flow).** For a class K of filters that contains H = 1,

  U_K = min over H ∈ K with V(H) ≥ V(1) of [ l(H) − l(0) ],   V(H) = −Var(x_T)(H).

**Theorem 1.** U_K ≤ l(1) − l(0) ≤ q_X − l(0) ≤ q_X.

*Proof.* H = 1 is in K and satisfies V(1) ≥ V(1), so it is feasible: U_K ≤ l(1) − l(0). l(1) = l_X ≤ q_X by
Propositions 1 and 2. l(0) ≥ 0 by Lemma 1 (H = 0 is causal). ∎

**What the theorem does not say.** It does not say U_K ≥ 0. In the paper, U_C < 0 in 48 of 1388 helpful linear
systems, because l(0) > l(1) there. The theorem is an upper bound only. It is loose: the median U_C / q_X is 0.002 and
0.007 in the two families of linear systems.

## 5. Statements in the paper that are NOT proofs

- "The observed semantic information S_Z can exceed the heat by a factor of 500" is a numerical search result (niche H,
  H3), confirmed on a fine grid. It is a counterexample, so it needs no proof, but it can be checked by running
  `experiments/e31b_h3_search.py`.
- All statements about the random chemical networks and about evolution are numerical results with pre-registered
  rules. Their reliability rests on the checks of the code (rules J3a to J3e and J4a, J4c-a), not on proofs.
- In the chemical networks, the check of l(1) against tr M_XX in floating point fails in 270 of 10⁶ networks. Exact
  rational arithmetic on the 16 worst cases shows that the code value of l(1) is right and the floating-point value of
  tr(B − D S⁻¹) is wrong (S is badly conditioned). See `experiments/e38_j_posthoc.py`.
