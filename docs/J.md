# Niche J: the used flow U, a measure of used information with a thermodynamic price

This file starts on 2026-12-01. The plan is in `ROADMAP_J.md`. Each step writes its rules before its runs, and the
results come after.

## J0. Literature check (2026-12-01)

| Source | What it gives us |
|---|---|
| KolchinskyWolpert18 | Semantic information by interventions that keep the viability. The thermodynamic multiplier compares the value of information with the syntactic information, not with a heat |
| BaratoHartichSeifert14, HorowitzEsposito14 | The learning rate l_X. In the steady state, the heat rate of X is at least l_X |
| HartichBaratoSeifert14 | l_X ≤ Ṫ (the transfer entropy rate) |
| BrittainJonesOuldridge17 (J. Stat. Mech. 063502) | The learning rate is not a good measure of the quality of a sensor by itself. It can be large for a poor sensor and small for a good one |
| MatsumotoSasaDechant25 | A bound tighter than the second law. Its linear form is our Cauchy–Schwarz form of H1 |
| Our niche H | The observed semantic information of a channel (S_Z, S_A) can exceed the heat of the agent by 500 times (H3). It is a part of the transfer entropy, which the second law does not price |

**Search for prior work (2026-12-01).** We know of no paper that defines a semantic information as a learning rate
under interventions, or that proves a thermodynamic bound for a semantic information. This is a search result, not a
proof.

## J1. Definitions (ours, written 2026-12-01, before the runs)

**Systems.** As in docs/H.md (H1): z = (h, x), dz = −B z dt + √(2D) dW, D diagonal, B_hx = 0 (the agent does not act
on h), Var(h) = 1. The sensor s gets the input b_s h. The other agent coordinates get the push b_p h (b_p,s = 0). The
families H (400 organisms of S3) and R (2000 random agents) of H1, the same draws.

**Intervention on the channel (as in niches E and H).** The sensor gets ĥ = H ∗ h + ξ instead of h. H(ω) is a filter
with |H| ≤ 1, and ξ is a Gaussian noise independent of h, with spectrum (1 − |H|²) S_h. So ĥ has the law of h. The push
does not change. H = 1 is the actual system. H = 0 is the full scrambling of the channel.

**Classes of interventions.**
- Class A: H complex, |H| ≤ 1 (it can shift the signal in time, and it is not causal).
- Class Z: H real, 0 ≤ H ≤ 1 (no shift in time, but not causal unless H is constant).
- Class C (new, causal): H(ω) = p / (1 + iωθ), with p in [0, 1] and θ ≥ 0. ĥ uses only the past of h.

**The learning rate under an intervention.** l(H) = d/dτ I(X_{t+τ}; h_t) at τ = 0⁺ in the stationary intervened
process. Closed form (ours): with G(ω) = (iω + B_xx)⁻¹, u = G b_s, w = G b_p,
- Σ_X(H) = Σ_X(1) + (1/π) ∫₀^∞ S_h Re[(H − 1) u w* + conj(H − 1) w u*] dω. The terms in |H|² cancel, so Σ_X is
  linear in H. Σ_X(1) is the exact stationary covariance.
- c(H) = Cov(x_t, h_t) = c(1) + (1/π) ∫₀^∞ S_h Re[(H − 1) u] dω.
- κ(H) = Cov(ĥ_t, h_t) = 1 + (1/π) ∫₀^∞ S_h Re(H − 1) dω.
- c' = d/dτ Cov(x_{t+τ}, h_t) at 0⁺ = −B_xx c + b_s κ + b_p.
- A = Σ_X − c cᵀ, and l(H) = cᵀ A⁻¹ c'.
At H = 1 this must equal l_X = Σ_{i∈X} M_ii of docs/H.md.

**Viability.** V(H) = −Var(x_T), as in H. V is linear in H.

**The used flow.** For each class K:

  U_K = min over H in K with V(H) ≥ V(1) of [ l(H) − l(0) ].

U_K is the smallest extra learning rate, above the learning rate with the channel scrambled, that keeps the
viability. If the sensor does not help (V(0) ≥ V(1)), then H = 0 is feasible and U_K ≤ 0.

**Lemma 1 (ours).** If H is causal (class C, and H = 0 and H = 1 in particular), then l(H) ≥ 0.
Proof. h is an autonomous Markov process, and its new noise is independent of everything at time t. With a causal H,
X_t depends only on the past of h and on noises independent of h. So X_t → h_t → h_{t+τ} is a Markov chain, and
I(X_t; h_{t+τ}) ≤ I(X_t; h_t). In the steady state, I(X_{t+τ}; h_{t+τ}) = I(X_t; h_t). The cross-covariance of x and h
is differentiable in each time argument at 0⁺. So, to first order in τ, the total change (zero) is the change from the
motion of X plus the change from the motion of h. The second is ≤ 0. So the first, τ l(H), is ≥ 0. ∎
A non-causal H (classes A and Z) can give l(H) < 0, because X_t can then carry information about the future of h.

**Theorem 1 (ours).** For every class K that contains H = 1: U_K ≤ l(1) − l(0) ≤ q_X − l(0) ≤ q_X, with q_X the heat
rate of the agent in the actual system.
Proof. H = 1 is feasible, so U_K ≤ l(1) − l(0). The second law of the subsystem (docs/H.md, H1) gives l(1) ≤ q_X.
Lemma 1 gives l(0) ≥ 0. ∎

The theorem is simple, but it is the point. The observed semantic information S_Z of niche H has no such bound (H3).
U has one by construction. J1 asks how tight the bound is, and what U says about the systems.

## J1. Computation (fixed 2026-12-01)
- Classes A and Z: H on K = 64 knots, log-spaced on [10⁻⁴, 10⁴], linear interpolation in log ω, constant outside.
  All the quantities are linear in the knot values, so the objective l(H) − l(0) is a smooth function of 64 (Z) or 128
  (A) numbers. SLSQP with the exact gradient, 8 starts (H = 1, H = 0 where feasible, 6 random), at most 500
  iterations each. Grid: 20 000 log-spaced frequencies on [10⁻⁶, 10⁵], as in H.
- Class C: a grid of 51 values of p on [0, 1] and 61 values of θ on [10⁻³, 10³] (log), plus θ = 0. The best feasible
  point, then Nelder–Mead on (p, log θ) with the constraint as a penalty.
- The heat q_X, the learning rate l_X and S_Z come from `results/e31_h_energy.json`.

**Changes after the smoke test (2026-12-02, before the full run).** A smoke test of the code on 6 systems showed two
faults of the code. We fixed them before the full run. The rules do not change.
1. The grid of H stops at ω = 10⁵. The integral of S_h (H − 1) beyond it is about 10⁻⁶ of κ, and it moved l(H) by
   up to 1.6e-5 relative against the exact Markov form (J1a asks for 10⁻⁵). The grid now has 28 000 points on
   [10⁻⁶, 10⁹], with the same density per decade. The difference falls to about 10⁻⁷.
2. SLSQP can end a little outside the constraint. Then the code rejected the point, and in some systems no start was
   left (U = ∞). Now the code projects each end point into the box and mixes it with the most feasible knot vector, so
   that the affine constraint holds exactly. H = 1 is always a candidate.
The smoke output is not kept.

## J1. Rules (fixed 2026-12-01, before the runs)

Checks of the code. If a check fails, we stop and look for the error before any result.

| Rule | Question | Verdict |
|---|---|---|
| J1a | Is the closed form of l(H) right? | "pass" if both hold. (1) At H = 1, l equals Σ_{i∈X} M_ii to 10⁻⁶ relative in all 2400 systems. (2) In class C, l equals the value from an exact Markov form of the intervention, to 10⁻⁵ relative. The Markov form adds linear states for the filter and the noise, and takes l from d/dτ of the lagged covariance. We test 3 random (p, θ) in each of the first 50 systems of each family |
| J1b | Does Lemma 1 hold in the code? | "pass" if l(H) ≥ −10⁻⁹ at every class C point that we evaluate, in all systems |
| J1c | Does Theorem 1 hold in the code? | "pass" if U_K ≤ q_X − l(0) + 10⁻⁹ for each class in all systems |
| J1d | Is the optimum of classes A and Z stable? | On the first 20 systems of each family where the sensor helps: 32 and 128 knots change U by less than 10⁻³ relative (or 10⁻⁶ absolute), and 200 random feasible knot vectors never give a value below the optimum |

Questions (verdict for each family separately).

| Rule | Question | Verdict |
|---|---|---|
| J1e | Is U ≥ 0 in the causal class? | "yes" if U_C ≥ −10⁻⁹ in all systems where the sensor helps, else "no", with the count |
| J1f | Is the bound of Theorem 1 tight? | Descriptive: median and 10–90 % of U_K / q_X and of U_K / (l(1) − l(0)) for each class |
| J1g | Does U see something that S_Z does not? | Descriptive: Spearman ρ(U_C, S_Z), and the fraction of systems with U_C > 0 but S_Z = 0, or the reverse |
| J1h | The H3 counterexample | U_K and q_X at the best point of H3a (`results/e31b_h3_search.json`). By Theorem 1, U_K ≤ q_X there |
| J1i | Family H only: does U rank the S3 organisms by the simulated VoI? | Descriptive: Spearman ρ(U_C, VoI) on the 395 organisms, against ρ(S_Z, VoI) = +0.57 of H2e |

**Expectations.** J1a to J1d "pass". J1e "yes": causal garblings that keep the viability should not lower the learning
rate below the scrambled value, but we have no proof. U_A and U_Z can be negative, because those classes are not
causal. J1f: the bound is loose in family H (q_X is large there, as in H2). J1g to J1i: no firm expectation.

**Where it runs.** This PC, `experiments/e33_j1_used_flow.py`.
