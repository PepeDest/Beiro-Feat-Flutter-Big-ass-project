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

## J1. Results (run 2026-12-02, 5.1 hours on this PC)

Output: `results/e33_j1_used_flow.{json,md}`.

### Checks of the code

| Rule | Value | Verdict |
|---|---|---|
| J1a | H = 1 against Σ M_ii: 1.4e-10. Class C against the Markov form: 7.2e-6 | pass |
| J1b | Smallest l in class C: 0.00127 | pass |
| J1c | Smallest margin q_X − l(0) − U: 0.209 | pass |
| J1d | U changes with the number of knots (largest relative change 14.2). In class Z, a random feasible point is below the SLSQP optimum in 7 of 40 systems | **fail** |

**What we found when we looked for the error of J1d.** The formulas are correct (J1a, J1b and J1c pass). The fault is in
the optimization of classes A and Z:
1. The problem is not convex. SLSQP with 8 starts stops in local minima. In class Z, 200 random feasible points find a
   lower value in 7 of the 40 test systems. In class A, U with 128 knots is higher than U with 64 knots in 3 systems,
   which is not possible at the true minimum if the optimizer finds it.
2. The knots limit the filter. U_A falls by 5 to 30 % from 32 to 128 knots, and it does not settle. So the values on
   64 knots are only upper bounds of U_A and U_Z, and we do not know how far they are from the true minimum.

So we do not report U_A and U_Z as results. J1d does not apply to class C. Class C has 2 parameters and a full grid,
and J1a and J1b check it directly. We report class C below.

### Class C (causal)

**The causal optimum is the actual system.** In 400 of 400 helpful systems of family H and in 976 of 988 helpful
systems of family R, the only point of class C that keeps the viability is H = 1. So U_C = l(1) − l(0) in these
systems. A causal low-pass filter or a weaker gain always lowers the viability. In the other 12 systems of R, a delay
(θ from 0.009 to 70) keeps the viability and gives U_C below l(1) − l(0).

| Rule | Family H | Family R |
|---|---|---|
| J1e: U_C ≥ 0 | **no**, U_C < 0 in 6 of 400 | **no**, U_C < 0 in 42 of 988 |
| J1f: U_C / q_X, median [10 %, 90 %] | 0.0023 [5e-5, 0.026] | 0.0074 [7e-5, 0.10] |
| J1f: U_C / (l(1) − l(0)) | 1.0 [1.0, 1.0] | 1.0 [1.0, 1.0] |
| J1g: Spearman ρ(U_C, S_Z) | +0.91 | +0.80 |
| J1g: U_C > 0 and S_Z = 0 | 0 | 0 |
| J1g: S_Z > 0 and U_C ≤ 0 | 6 | 42 |

**J1e.** In 48 helpful systems, the learning rate with the scrambled channel is higher than the learning rate of the
actual system (l(0) > l(1)). Lemma 1 gives l(0) ≥ 0, but not l(1) ≥ l(0). In these systems, the sensor helps the
viability (S_Z from 0.0001 to 0.33), but U_C is negative. So U_C misses some used information. This agrees with
BrittainJonesOuldridge17: the learning rate is not a monotone measure of the quality of a sensor.

**J1f.** The bound of Theorem 1 is very loose. In family H, the median of U_C is 0.23 % of the heat of the agent. In
family R it is 0.74 %.

**J1h (the H3 point).** q_X = 0.00100, S_Z = 0.499, U_C = 0.000997, l(0) = 1.0e-9. S_Z is 500 times the heat, and U_C
is below the heat, as Theorem 1 says.

**J1i (family H, 395 organisms).** ρ(U_C, VoI) = +0.54. ρ(S_Z, VoI) = +0.57 (as in H2e). U_C does not rank the
organisms better than S_Z.

### Against the expectations
- J1a to J1c "pass", as expected. J1d "fail", against the expectation.
- J1e "no", against the expectation. The causal used flow is negative in 3.5 % of the helpful systems (48 of 1388).
- J1f: the bound is loose in both families, not only in H.

### What J1 shows
1. In the causal class, the used flow is almost always the plain difference l(1) − l(0). The minimum over causal
   interventions adds nothing in 1376 of 1388 helpful systems.
2. U_C has a proved thermodynamic price, and it stays below the heat at the H3 point, where S_Z is 500 times the heat.
3. U_C is not a better measure than S_Z. It ranks the organisms by value of information a little worse, and it is
   negative in 48 systems where the sensor helps.
4. The classes A and Z need a global optimizer before they give results. This is open.

## J1-r. Classes A and Z again (rules written 2026-12-03, after the J1 results, before the new run)

This step is post-hoc: we chose the new method after J1d failed. The definition of U and the classes do not change.

**The new method.** `experiments/e33b_j1_fw.py`.
- No knots. H has a free value at each of the 28 000 frequencies of the grid. So the only limit on H is the grid.
- l(H) depends on H only through a few linear functionals (Σ_X, c and κ: at most 35 numbers). The feasible set (the
  class with V(H) ≥ V(1)) is convex.
- A fully corrective Frank–Wolfe method finds a point where no feasible direction lowers l to first order. The linear
  step has an exact solution at each frequency (|H| = 1 or H in {0, 1}), with a bisection on the multiplier of the
  viability constraint.
- Starts for each class: H = 1, H = 1 with the most feasible point, H = 0 if it is feasible, and 16 random extreme
  points. We keep the lowest value.

- The viability constraint is exact: R_TT(H) ≤ 0 with the sum on the grid, with no tolerance. A tolerance of 10⁻¹²
  (as in class C) frees the frequencies where the constraint weight is almost zero, and this changes U by much more
  than the tolerance.

**Development (not results).** We tried the code on 3 test systems of J1d (H 0, H 4 and R 22) and on the 6 smoke
systems. The values of these tries are not kept. The tries showed two faults, which we fixed:
1. The linear step had an error in the search for the multiplier. We replaced the search with a bisection.
2. In system R 2, class Z, the old value is below the new value. In this system, every frequency weight of the
   constraint is negative. So in class Z, only H = 1 is feasible. The old repair put its points on the boundary
   of the constraint, and round-off made them look feasible. In exact arithmetic on our grid, all 204 old points of
   this system are not feasible. Rule J1d-r (1) below now takes this into account.

**Rules.**

| Rule | Question | Verdict |
|---|---|---|
| J1d-r | Is the new optimum reliable? | "pass" if all hold. (1) In all 2400 systems and both classes, U is not above the old U on 64 knots (+10⁻⁹). In the 40 test systems of J1d, U is also not above the old values on 32 and 128 knots and the old best random point. If U is above an old value, we make the old points again (same code, same seeds) and keep only those that are feasible in exact arithmetic. (1) fails if one of these points gives a value below U − 10⁻⁹. (2) The Frank–Wolfe gap at the answer is ≤ 10⁻⁶ relative. (3) In the 40 test systems, a grid with half the density per decade changes U by less than 10⁻³ relative (or 10⁻⁶ absolute). (4) In the 40 test systems, 1000 new random feasible points never give a value below U. (5) The answers are feasible: V(H) ≥ V(1), \|H\| ≤ 1, and 0 ≤ H in class Z |
| J1c-r | Does Theorem 1 hold for A and Z? | "pass" if U ≤ q_X − l(0) + 10⁻⁹ for both classes in all systems |
| J1e-r to J1i-r | As J1e to J1i, for U_A and U_Z | Descriptive, as in J1. We also count the systems where only H = 1 is feasible in class Z |

If J1d-r fails, we report U_A and U_Z only as upper bounds, and we stop the work on these classes.

**Expectations.** J1d-r and J1c-r "pass". U_A < 0 in almost all helpful systems (a non-causal filter can lower the
learning rate below the scrambled value). U_Z is lower than the old values, because the knots could not make a sharp
step in frequency.

## J1-r. Results (run 2026-12-03 23:05 to 2026-12-04 19:36, 20.5 hours on this PC)

`results/e33b_j1_fw.{json,md}`. For about 9 hours, the run had only 2 of the 4 cores.

### Checks

| Rule | Value | Verdict |
|---|---|---|
| J1d-r (1) | U is above an old value in 412 (system, class) pairs: 410 in class Z and 2 in class A, all in family R. In 411 of these pairs, no old point is feasible in exact arithmetic. In system R 1038, class A, all 204 old points are feasible, and the old point on 128 knots gives U = −2.047. The new U is −1.910 | **fail** |
| J1d-r (2) | Largest relative Frank–Wolfe gap: 1.2e-9 | pass |
| J1d-r (3) | Largest change with the half grid: 4.4e-6 | pass |
| J1d-r (4) | The 1000 random points are never below U (40 systems, both classes) | pass |
| J1d-r (5) | \|H\| ≤ 1 and 0 ≤ H hold. But 126 answers (108 in class A, 18 in class Z) have R_TT from 1.6e-17 to 1.5e-15, above 0 | **fail** |
| J1c-r | Smallest margin q_X − l(0) − U: 0.213 | pass |

So J1d-r fails. As the rule says, we report U_A and U_Z only as upper bounds, and we stop the work on these classes.

**What we found when we looked for the cause (post-hoc, after the verdict).**
1. Part (1), system R 1038, class A. Frank–Wolfe from the old point on 128 knots goes to U = −2.059. This value is
   below the old value and below the new value. In this system, only 2 of the 19 starts reach the new value. The
   problem in class A is not convex, and the 19 starts can miss the global minimum. The starts agree less often in
   class A: half of the starts or fewer reach the best value in 49 of 400 helpful systems of H and in 76 of 988 of R.
   In class Z, this occurs in 5 and 4 systems.
2. Part (5). The mix of feasible atoms adds round-off to R_TT. We solved the 126 (system, class) pairs again with the
   same seeds and moved each answer into the feasible set with the repair of the code (`FW.fix`).
   `experiments/e33c_j1_fix_check.py`, `results/e33c_j1_fix_check.json`, 73 minutes. The new solves give the same U.
   After the repair, R_TT ≤ 0 exactly, \|H\| ≤ 1, and 0 ≤ H in class Z. U changes by at most 2.0e-13 (relative
   2.8e-12), and no sign of U changes. So all values of U_A and U_Z come from points that are feasible in exact
   arithmetic, to 2e-13. The first summary of this check tested 0 ≤ Re H also in class A, which is wrong. We made the
   summary again from the stored rows with the correct test.

**A negative upper bound is a proof.** U is a minimum over the class. So a feasible point with a negative value
shows that U < 0, even if the optimizer misses the true minimum.

### Classes A and Z (upper bounds, helpful systems)

| Value | Family H, A | Family H, Z | Family R, A | Family R, Z |
|---|---|---|---|---|
| U < 0 | 400 of 400 | 85 of 400 | 986 of 988 | 293 of 988 |
| U / q_X, median [10 %, 90 %] | −0.0030 [−0.028, −0.0001] | 0.0003 [−0.0001, 0.0024] | −0.015 [−0.15, −0.0004] | 0.0008 [−0.0011, 0.077] |
| U / (l(1) − l(0)) | −1.18 [−3.08, −0.70] | 0.18 [−0.11, 0.61] | −1.54 [−4.55, −0.76] | 0.43 [−0.20, 1.0] |
| U − old U (64 knots) | −0.011 [−0.059, −0.002] | −0.012 [−0.035, −0.003] | −0.006 [−0.039, −0.0006] | −0.003 [−0.039, +0.002] |
| Spearman ρ(U, S_Z) | −0.91 | +0.38 | −0.80 | +0.67 |
| Only H = 1 is feasible in class Z | | 0 | | 420 of 988 |

**J1h-r (the H3 point).** q_X = 0.00100, U_A = −0.00103, U_Z = 0.00099999700.

**J1i-r (family H, 395 organisms).** ρ(U_A, VoI) = −0.41. ρ(U_Z, VoI) = +0.66. For comparison, ρ(S_Z, VoI) = +0.57
and ρ(U_C, VoI) = +0.54. U_Z is only an upper bound, and we did not expect this result. So we do not claim that U_Z
ranks the organisms better than S_Z.

### Against the expectations
- J1d-r "fail", against the expectation. J1c-r "pass", as expected.
- U_A < 0 in almost all helpful systems (1386 of 1388), as expected.
- U_Z is lower than the old values in most systems, as expected. It is higher only where the old points are not
  feasible in exact arithmetic.

### What J1-r shows
1. Class A is too large to give a useful measure. A non-causal filter with |H| ≤ 1 almost always keeps the viability and
   pushes the learning rate below the scrambled value. U_A < 0 in 1386 of 1388 helpful systems.
2. In class Z, U_Z < 0 in 378 of 1388 helpful systems. In 420 helpful systems of family R, only H = 1 is feasible in
   class Z.
3. The optimizer for class A needs more starts or a global method. We stop here, as the rule says. Class C stays the
   result of J1.

## J2. U on the controls of semcontrols (rules written 2026-12-05, before the code and the runs)

**Scope.** J2 uses only class C. The rule of J1-r stops the work on classes A and Z. J2 asks if U_C passes the
negative controls of `semcontrols` (docs/I.md), and it adds U_C to the package.

**The score.** `semcontrols.scores.used_flow(system)`: U_C of J1 for a `LinearSystem`. It is a new copy of the J1
code (`Spec` and `class_C` of `experiments/e33_j1_used_flow.py`), with no imports from this project. Same grid (28 000
log-spaced frequencies on [10⁻⁶, 10⁹]), same (p, θ) grid, same Nelder–Mead step, same tolerance.
- The environment h is the one coordinate in `env`. The channel is the input of h into the agent coordinates that are
  not in `target`. The push is the input of h into the `target` coordinates. The intervention changes the channel
  only, as in J1. The viability is V = −Var(target), with one target coordinate.
- If the channel is zero, the intervention does not change the law of the process. Then l(H) = l(0) for every H, and
  U_C = 0 exactly. The code returns 0 in this case.
- Otherwise the code needs h to be autonomous (no input from the agent into h). Else it raises an error.

**The controls.**
- Homeostat, intact and without feedback (`controls.homeostat`). The intact homeostats are the systems of family H of
  J1 (the same draws). Without feedback, the actuator reads nothing. Then V does not depend on H, every H is feasible,
  and U_C ≤ 0 because H = 0 is in class C.
- Reader (`controls.reader`). The environment reads the agent, and h has no input into the agent. So the channel is
  zero, and U_C = 0 by construction. `reader_zero` passes by construction. We say this before the run.
- Units (`controls.units`). The units are nonlinear and have no environment. U needs an environment channel and a
  linear Gaussian law. So `rocks_order` does not apply to U.

**Rules.** Checks of the code first. If a check fails, we stop and look for the error before any result.

| Rule | Question | Verdict |
|---|---|---|
| J2a | Does the package give the J1 value? | "pass" if both hold. (1) On the 400 intact homeostats, U_C of the package equals U_C of `results/e33_j1_used_flow.json` to 10⁻⁹ (1 + \|U_C\|). (2) In the 800 homeostats (both versions), l(1) equals Σ_{i∈X} M_ii to 10⁻⁶ relative |
| J2b | Does Lemma 1 hold? | "pass" if l ≥ −10⁻⁹ at every class C point that the code evaluates, in the 800 homeostats |
| J2c | Does Theorem 1 hold? | "pass" if U_C ≤ q_X − l(0) + 10⁻⁹ in the 800 homeostats (q_X as in docs/H.md, H1) |
| J2d | `homeostat_zero`: is U_C = 0 without feedback? | The verdict of `check` with tol = 10⁻⁹, on the 400 organisms |
| J2e | `homeostat_order`: is U_C(intact) > U_C(no feedback)? | The verdict of `check` on the 395 organisms of C1, as in niche I. We also give the fraction on the 400 organisms |
| J2f | `reader_zero` | The verdict of `check` on the 200 readers (a pass by construction) |
| J2g | Do the tests of the package pass? | "pass" if `pytest semcontrols/tests` passes, with new tests for `used_flow` |

Descriptive, without a verdict:
- J2h. Without feedback: the number of organisms with U_C < −10⁻⁹, the median and range of U_C / l(0), and the (p, θ) of
  the minimum. Also the number of organisms with l(1) − l(0) > 10⁻⁹. This difference ignores the viability, and it
  shows what the minimum over the feasible filters removes.
- J2i. The row of U_C in the table of scores of the README, next to ΔV_KW and CLD.

**Expectations.** J2a, J2b, J2c, J2f and J2g "pass". J2d "pass", but we have no proof: U_C ≤ 0 holds without feedback,
and U_C = 0 needs that no causal filter lowers the learning rate below l(0). J1e shows that l(0) > l(1) can occur
in intact systems, so a fail is possible. J2e "pass": J1 gives U_C > 0 in 394 of 400 intact organisms. In J2h we
expect l(1) − l(0) > 0 in most organisms without feedback, because the sensor still holds information about h.

**Where it runs.** This PC, `experiments/e34_j2_semcontrols.py`, with 2 workers. A smoke test on 6 systems checks the
code first, and its output is not kept.

## J2. Results (run 2026-12-05, 3.5 minutes on this PC, 2 workers)

`results/e34_j2_semcontrols.{json,md}`.

**Development (not results).** The first try of the tests showed one fault: the readers have 1 to 3 target
coordinates, and the code asked for one target coordinate before it looked at the channel. Now the code looks at the
channel first. The rule does not change: a zero channel gives U_C = 0, and a channel that is not zero needs one target
coordinate. The smoke output is not kept.

| Rule | Value | Verdict |
|---|---|---|
| J2a | U_C of the package minus U_C of J1: 0 in all 400 intact organisms. l(1) against Σ M_ii: 1.2e-12 relative | pass |
| J2b | Smallest l seen: 0.021 | pass |
| J2c | Smallest margin q_X − l(0) − U_C: 6.2 | pass |
| J2d | `homeostat_zero`: U_C = 0 exactly in 400 of 400 organisms without feedback | pass |
| J2e | `homeostat_order`: fraction 0.985 [0.972, 0.995] on the 395 organisms of C1. 0.985 [0.972, 0.995] on 400 | pass |
| J2f | `reader_zero`: U_C = 0 in 200 of 200 readers (the channel is zero in all 200, a pass by construction) | pass |
| J2g | `pytest semcontrols/tests`: 18 tests pass | pass |

**J2h (without feedback).** U_C = 0 in all 400 organisms, and the minimum is at p = 0 (H = 0) in all 400. But the plain
difference l(1) − l(0) is above 0 in all 400: median 0.117, range [0.0013, 3.9]. So the sensor of these organisms
holds information about h, and the agent learns about h. The minimum over the filters that keep the viability
removes all of this information, because the organism does not use it. No causal filter lowers the learning rate
below l(0) in these organisms.

**J2i (the table of the README).**

| Score | `homeostat_zero` | `homeostat_order` | `reader_zero` | `rocks_order` |
|---|---|---|---|---|
| ΔV_KW | fail (negative, F6) | pass (0.787) | pass | — |
| CLD χ₁ | fail | pass (0.600) | fail | fail (AUC 0.711, χ₃) |
| flux ratio | — | — | — | pass (AUC 0) |
| U_C (J1) | pass (0 exactly) | pass (0.985) | pass (by construction) | — (no environment) |

### Against the expectations
- J2a to J2g "pass", as expected. J2d "pass", as expected, but we had no proof before the run.
- J2h: l(1) − l(0) > 0 in all organisms without feedback, as expected.

### What J2 shows
1. U_C is the first score in our table that passes the three tests of the linear controls. ΔV_KW is negative without
   feedback, and CLD sees the correlation that a reader builds.
2. The minimum over the filters that keep the viability is the important part. Without feedback, the learning rate
   l(1) − l(0) is above 0 in all 400 organisms, and U_C is exactly 0.
3. Limits. `reader_zero` passes by construction. U_C needs a linear Gaussian system with one autonomous environment
   coordinate, so it does not apply to the units and the rock test. U_C ≤ 0 without feedback holds by the definition.
   The result is U_C = 0, not U_C < 0, and we have no proof of it for other systems.
4. With J1 (U_C ≤ the heat of the agent, Theorem 1), U_C is a score of used information that has a thermodynamic
   price and passes the linear controls.

## J3 and J4. One cluster run (rules written 2026-12-05, before the cluster run)

**Why one run.** The two external machines (2 × 8 cores) are free for two weeks. J3, J4 and J4c go in one zip and one
run. (The first version of these rules said one week. On 2026-12-05, before the run, the time became two weeks. Then we
made j3s larger and added J4c.)
J3 and J4 use only class C, as J2. The roadmap asks that J1 and J2 pass before J3 and J4. J1 passes for class C, J1-r
stops classes A and Z, and J2 passes. So J3 and J4 start, for class C only.

**What we did before these rules (development, not results).** We wrote `experiments/e35_j3_crn.py` and
`experiments/e36_j4_evolve.py`. We ran them on a few systems only for the speed and for the code checks. The checks
were l(1) against tr(M_XX), Lemma 1, the steady states, and the variance of the simulation against the LNA in 9
networks. The first simulation code was too slow, and we wrote it again. A smoke run of the cluster code (6 tasks) and
of the two analyses ran from start to end. We did not keep or read any result values of these tries.

For J4c we wrote `experiments/e37_j4c_chem.py` in the same way. We ran one smoke lineage (10 generations) and 7
timing lineages. The smoke run printed the records of one lineage. We used them only to check that the code runs. The
first timing showed the problem of the speed limit (J4c, below). We did not run the J4c analysis on these lineages.

### Theorem 1 with block noise (ours)

In J3 one reaction can change two species, so the noise matrix D of the agent is not diagonal. The environment keeps its
own noise (D_hx = 0). Let M = B − D S⁻¹, l_X = tr(M_XX), q_X = tr(D_XX⁻¹ (B S Mᵀ)_XX) and σ_X = tr(D_XX⁻¹ (M S Mᵀ)_XX).
Then M S Mᵀ = B S Mᵀ − D Mᵀ, so σ_X = q_X − l_X. σ_X ≥ 0, because it is the trace of a positive definite matrix
times a positive semidefinite one. So l_X ≤ q_X, and Theorem 1 holds with this q_X. With a diagonal D, these are the
formulas of docs/H.md. That l_X is the learning rate d/dτ I(X_{t+τ}; h_t) is a check of the code (J3a), as in J1a.

q_X is the heat rate of the linear (LNA) description. It is not the entropy production of the chemistry, σ_chem =
Ω Σ_ρ (J⁺_ρ − J⁻_ρ) ln(J⁺_ρ / J⁻_ρ). We give both.

### J3. Random chemical reaction networks

**Model** (`experiments/e35_j3_crn.py`, network k from the seed [3500, k]).
- The environment h is an Ornstein–Uhlenbeck process with Var(h) = 1 and time τ_E ~ logU(1, 20). The environment
  concentration is E = exp(ε h − ε²/2), ε ~ U(0.2, 1). E is a chemostat: no reaction changes it.
- n ~ U{2, …, 6} internal species. X_1 is the sensor (E ⇌ X_1). X_n is the target. The environment acts on X_n
  directly: supply (E ⇌ X_n) or toxin (X_n + E ⇌ W + E), each with probability 1/2. Each species exchanges with a
  bath (0 ⇌ X_i).
- m ~ U{0, …, 3n} random reversible internal reactions. There are 3 types, each with probability 1/3: X_i ⇌ X_j,
  X_i + X_j ⇌ X_k, and X_i + X_j ⇌ X_i + X_k (catalysis). The rate constants are log-uniform (ranges in the code).
- Mass action with system size Ω ~ logU(10², 10⁴). The steady state at E = 1 comes from the ODE and a root search. We
  keep the network if the steady state is positive and stable. The linear noise approximation (LNA) gives
  dz = −B z dt + √(2D) dW with z = (h, x). U_C, l(0), l(1) come from `semcontrols.scores.used_flow`.
- "Path": a chain of internal reactions links X_1 to X_n. Without a path, the sensor cannot act on the target.
- Survival (job j3s, the networks 0 to 499 999). We solve the chemical Langevin equation by Euler–Maruyama, with
  dt = 0.05 / (the largest rate of B). Each run has K = 64 trajectories and lasts 20 τ_E. The start is the LNA law at
  the steady state. Each network gets two runs with the same random numbers. In the intact run, all reactions see E.
  In the scrambled run, the sensor reaction sees an independent copy E′, and the push still sees E. The survival is the
  mean time until |ln(x_n / x_n*)| > 2 sd (the LNA sd), capped at the end of the run.
  VoI_sim = ln(survival intact / survival scrambled). We skip and count the networks that need more than 10⁵ steps.

**Sizes.** 1 000 000 networks (j3n) and 500 000 simulated networks (j3s). The first version of these rules had
60 000 simulated networks. We changed the size on 2026-12-05, before the cluster run, because the machines are free
for two weeks. More simulations make J3h and the small groups of J3e stronger.

**Rules.** Checks first. If a check fails, we stop and look for the error before any result.

| Rule | Question | Verdict |
|---|---|---|
| J3a | Is l the learning rate, and does Theorem 1 with block noise hold? | "pass" if l(1) of the closed form equals tr(M_XX) to 10⁻⁶ relative, and σ_X ≥ −10⁻⁹, in all networks with a steady state |
| J3b | Lemma 1 | "pass" if l ≥ −10⁻⁹ at every class C point that the code evaluates |
| J3c | Theorem 1 | "pass" if U_C ≤ q_X − l(0) + 10⁻⁹ in all networks |
| J3d | Does the simulation agree with the LNA? | "pass" if the median of Var(ln x_n) in the simulation over the LNA value is in [0.9, 1.1], over the simulated networks with Ω ≥ 1000 |
| J3e | Control: no path from the sensor to the target | "pass" if \|U_C\| ≤ 10⁻⁹ in all networks without a path, and VoI_sim = 0 (≤ 10⁻¹²) in all simulated ones. The second part follows from the common random numbers: without a path, the target sees the same numbers in both runs |
| J3f | When does chemistry start to use information? | The fraction of networks with U_C > 10⁻⁹, for each m and each n. Let ρ be the Spearman ρ between m and (U_C > 10⁻⁹). Verdict "rises with m" if the 95 % bootstrap CI of ρ lies above 0. "falls with m" if it lies below 0. Else "no trend" |
| J3g | The price | Descriptive: median [10 %, 90 %] of U_C / q_X and of U_C / σ_chem, for U_C > 10⁻⁹ |
| J3h | Does U_C predict the survival gain? | On the simulated networks with a path. "yes" if the 95 % bootstrap CI of ρ(U_C, VoI_sim) lies above 0. We compare U_C with l(1) − l(0) and with I(X; h). "U_C better" if the CI of the difference of the two ρ lies above 0. "U_C worse" if it lies below 0. Else "no difference". 2000 resamples |

We also give the counts of networks with VoI_sim > 2 se and U_C ≤ 10⁻⁹, and the reverse.

**Expectations.** J3a to J3e "pass". J3f "rises with m": more reactions make more paths. J3g: U_C is a very small part
of σ_chem. J3h "yes", and "U_C better" than l(1) − l(0). The reason: l(1) − l(0) also counts the information that the
network does not use (J2h). No firm expectation against I(X; h).

### J4. Agents that evolve

**Model** (`experiments/e36_j4_evolve.py`, lineage j from the seed [3700, j]).
- z = (h, s, m, T). The environment h (OU, Var 1, τ_E ~ logU(1, 20)) pushes the target T (B_Th = −1). The sensor s
  follows h with its own noise (σ_s ~ logU(0.1, 1)). The genome has 6 numbers: log k_s, log k_m, log k_T, and the
  couplings s → m, m → T, s → T. The start has no couplings, so T does not read the sensor and U_C = 0.
- Fitness F = −ln Var(T) − λ q_X, with λ ~ logU(10⁻³, 1), the price of the heat. A population of 64, truncation
  selection (the best 16 are the parents, the best one stays), Gaussian mutations (sd 0.1), 500 generations.
- Every 10 generations, we record the best genome: F, U_C, l(0), l(1), I(X; h), q_X.
- At the end, we put the best genome and the start genome into 6 new environments. Four change τ_E (× 0.25, 0.5, 2,
  4), and two change the push (× 0.5, 2).

**Sizes.** 20 000 lineages.

| Rule | Question | Verdict |
|---|---|---|
| J4a | Checks | "pass" if, at every record, l(1) equals tr(M_XX) to 10⁻⁶ relative, l ≥ −10⁻⁹ (Lemma 1), and U_C ≤ q_X − l(0) + 10⁻⁹ (Theorem 1). If J4a fails, we stop and look for the error |
| J4b | Does U_C rise before F? | Lineages where F rises by more than 0.1 and U_C by more than 10⁻³. g50 is the first record where a value makes half of its total change. Δ = g50(U_C) − g50(F). "U before F" if the 95 % bootstrap CI of the median Δ lies below 0. "U after F" if it lies above 0. Else "same time" |
| J4c | Does U_C predict the fitness in new environments? | y = the mean over the 6 new environments of F(final genome) − F(start genome). Control: the gain of F in the training environment. "yes" if the 95 % bootstrap CI of the partial Spearman ρ(U_C, y | gain) lies above 0. We also give the partial ρ of l(1) − l(0) and of I(X; h) |
| J4d | The price of the heat | Descriptive: ρ(λ, final U_C), the fraction of lineages with final U_C > 10⁻⁹, and U_C / q_X |

**Expectations.** J4a "pass". J4d: ρ(λ, U_C) < 0, because heat costs fitness. No firm expectation for J4b and J4c.

### J4c. Chemical networks that evolve (the nonlinear version of J4, added 2026-12-05, before the cluster run)

**Why.** The J4 agent is linear and small. U_C is exact only for linear systems, so J4 uses a linear agent. J4c asks the
same questions for the J3 chemical networks. These networks are nonlinear: the steady state moves nonlinearly with the
genome, and the simulation at the end has no linear approximation. The fitness and U_C still come from the LNA around
the steady state.

**Model** (`experiments/e37_j4c_chem.py`, lineage j from the seed [3800, j]).
- Lineage j takes the first J3 network k ≥ 10 000 000 + 50 j that has a path, at least one internal reaction, and a
  start genome with a finite F (see below). These networks are not in the J3 list.
- The genes are ln k⁺ and ln k⁻ of all reactions except the push. The push belongs to the environment.
- The start genome is the drawn network, with the sensor reaction slower by the factor e⁵ in both directions. So at the
  start the sensor reads the environment only weakly, as in J4.
- Fitness F = −ln(Var(x_n) / x_n*²) − λ q_X, with λ ~ logU(10⁻³, 1). q_X is the heat rate of the LNA agent
  (Theorem 1 with block noise, above).
- F = −∞ if a gene is outside [ln 10⁻⁴, ln 10⁴], if there is no stable steady state, or if a species has fewer than
  10 molecules (Ω x_i < 10). F = −∞ also if τ_E times the largest rate of B is above 2500 (the speed limit). The
  steady state of a child starts from the steady state of its parent.
- The selection is as in J4: 64 genomes, the best 16 are the parents, the best one stays, Gaussian mutations with
  sd 0.1 on each gene, 500 generations, a record every 10 generations.
- At the end, the best genome and the start genome go into the 6 new environments of J4. There is no speed limit in
  the new environments.
- At the end, we also simulate the start network and the final network with the chemical Langevin equation of J3. The
  band is the same for the two networks: 2 sd of ln x_n of the start network (LNA). The cap is 10⁶ steps. With the
  speed limit, each allowed genome needs at most 10⁶ steps (20 τ_E × 2500 / 0.05).

**Why the speed limit.** In the first timing, evolution made the reactions much faster. One final network needed
about 2 × 10⁹ simulation steps. Without a limit, the simulation of the final networks is not possible. A real cell
also has a top speed for its reactions.

**Sizes.** 10 000 lineages.

| Rule | Question | Verdict |
|---|---|---|
| J4c-a | Checks | As J4a, at every record. If J4c-a fails, we stop and look for the error |
| J4c-b | Does U_C rise before F? | As J4b |
| J4c-c | Does U_C predict the fitness in new environments? | As J4c |
| J4c-d | The price of the heat | Descriptive: as J4d, and also U_C / σ_chem |
| J4c-e | Does the simulation agree with the LNA fitness? | Lineages where both simulations run. The survival gain is ln(survival of the final network / survival of the start network), intact runs. "agree" if the 95 % bootstrap CI of ρ(gain of F, survival gain) lies above 0. Else "no agreement" |
| J4c-f | Does U_C predict the value of the sensor in the simulation? | The same lineages. "yes" if the 95 % bootstrap CI of ρ(final U_C, VoI_sim of the final network) lies above 0. Else "no". We also give the ρ of I(X; h) and of l(1) − l(0) |

We also give the number of lineages without a start network, and the number of simulations that we skip (too stiff).

**Expectations.** J4c-a "pass". J4c-e "agree". J4c-d: ρ(λ, U_C) < 0. No firm expectation for J4c-b, J4c-c and J4c-f.

### Sizes and time (fixed 2026-12-05 from the timing on this PC)

| Job | Tasks | Time on one core of this PC | Total |
|---|---|---|---|
| j3n | 2000 tasks of 500 networks | 1.05 s per network | about 290 core-hours |
| j3s | 25 000 tasks of 20 networks | about 6 s per network | about 830 core-hours |
| j4 | 2000 tasks of 10 lineages | about 27 s per lineage | about 150 core-hours |
| j4c | 2000 tasks of 5 lineages | about 200 s per lineage (130 to 270 s in 4 lineages) | about 550 core-hours |

The total is about 1800 core-hours. The task costs in the code add a margin (about 2100 core-hours), so the runner
shows about 135 hours (5.6 days) on each machine at the start, if a core is as fast as a core of this PC. The two weeks
have about 5400 core-hours. There is time for slower cores, and for a second run if a machine stops.

**Change of machines (2026-12-06, before the run).** Four nodes of a PBS cluster, with 72 cores each, became free. The
run goes on these nodes in place of the 2 machines. One PBS job takes one node and one slice: `--part 1/8` to
`--part 8/8`. Each slice has about 265 core-hours by the task costs, so a job needs about 4 hours. Nothing else
changes: the tasks, the seeds and the rules are the same. The seeds come from the network or lineage number, so the
results do not depend on the machines.

**Where it runs.** `cluster/run_cluster.py --jobs j3n,j3s,j4,j4c --out cluster_out_j` (these were the default jobs at the time of the J run), started by
`cluster/pbs_job.sh` in 8 jobs with `--part 1/8` to `--part 8/8`. Analysis on this PC: `python experiments/e35_j3_crn.py cluster_out_j`,
`python experiments/e36_j4_evolve.py cluster_out_j` and `python experiments/e37_j4c_chem.py cluster_out_j`.

## J3, J4 and J4c. Results (cluster run 2026-12-09, analysis on this PC)

**The run.** 8 PBS jobs, each on one node of 72 cores, about 4 hours each. All 31 000 tasks are present, and the runner
writes a task file only for a task without an error. The cluster had Python 3.9.25, and this PC has Python 3.14. The 8
jobs wrote to one `progress.log` at the same time, so the log lost lines (`DATA.md`). Output:
`results/e35_j3_crn.{json,md}`, `results/e36_j4_evolve.{json,md}` and `results/e37_j4c_chem.{json,md}`.

**Checks after the data (not pre-registered).** Three checks failed or gave no value: J3a, J3d and J4c-a. The rules say:
stop and look for the error. `experiments/e38_j_posthoc.py` does this, and writes `results/e38_j_posthoc.{json,md}`.
All values in this section that come from E38 are checks after the data. The verdicts in the tables are the verdicts
of the pre-registered rules. We do not change them.

### The checks J3a and J4c-a: the check value is wrong, not l(1)

The check compares l(1) of `used_flow` with l_M = tr(M_XX), where M = B − D inv(S) in floating point.

| | J3a (999 998 networks) | J4c-a (510 000 records) |
|---|---|---|
| Relative difference above 10⁻⁶ | 270 networks | 41 173 records, in 1833 of 10 000 lineages |
| Largest relative difference | 2.6 | 8 × 10²⁸⁷ (l_M = 0 exactly) |
| σ_X ≥ 0, Lemma 1, Theorem 1 | pass | pass |

E38 computes tr(M_XX) and q_X again with exact fractions, for the 8 worst networks of J3a and the 8 worst final
networks of J4c-a (the final genome is in the output). In all 16, l(1) of the code equals the exact tr(M_XX) to
3 × 10⁻⁷ or better. The check value l_M is the wrong one. S is badly conditioned in these networks (condition number
7 × 10⁵ to 8 × 10¹³), and l_M is a small difference of two large numbers. In one J3 network, l_M was 976 on the cluster and 1287
on this PC, against the exact value 12.2. q_X agrees with the exact value to 10⁻⁶ or better in 15 of the 16 networks.
In the worst J3 network (condition number 8 × 10¹³), q_X is 15 % too large.

So the code of l(1) is correct, and the check had a weak reference value. The verdicts stay "fail", because the rule
said 10⁻⁶ relative. A better check is an exact or scaled tr(M_XX), or an absolute tolerance relative to tr|B_XX|.

### The check J3d: NaN in 26 simulations

The median of Var(ln x_n) (simulation over LNA) is NaN, so the verdict is "fail". In 26 of 201 198 simulations with
Ω ≥ 1000, a trajectory reached x_n ≤ 0, and ln x_n is NaN. Without these 26 (E38), the median is 0.94, with
10 % and 90 % quantiles 0.79 and 1.04. 0.94 is in [0.9, 1.1]. Also, 97 311 of the 500 000 networks (19 %) were too
stiff for the simulation and were skipped, as the rules said.

### J3. Results

| Rule | Value | Verdict |
|---|---|---|
| J3a | See above. σ_X ≥ 1.5 × 10⁻⁵ in all networks | fail (the check value, see above) |
| J3b | Smallest l: 2.5 × 10⁻¹³ | pass |
| J3c | Smallest margin q_X − l(0) − U_C: 1.9 × 10⁻⁵ | pass |
| J3d | Median NaN. Without the 26 NaN (E38): 0.94 | fail (NaN, see above) |
| J3e | 151 118 networks without a path: largest \|U_C\| 7.2 × 10⁻¹². 74 320 simulated: VoI_sim = 0 exactly | pass |
| J3f | ρ(m, U_C > 10⁻⁹) = 0.186 [0.184, 0.187] | rises with m |
| J3g | U_C / q_X: median 0.034 [0.0013, 0.25]. U_C / σ_chem: median 5.0 × 10⁻⁵ [1.8 × 10⁻⁶, 6.9 × 10⁻⁴]. 381 778 networks | descriptive |
| J3h | ρ(U_C, VoI_sim) = 0.70 [0.700, 0.704], 328 368 networks | yes |
| J3h, against l(1) − l(0) | ρ = 0.080. Difference 0.62 [0.620, 0.626] | U_C better |
| J3h, against I(X; h) | ρ = 0.043. Difference 0.66 [0.656, 0.663] | U_C better |

J3f in detail: the fraction of networks with U_C > 10⁻⁹ is 0 for m = 0, 0.26 for m = 1, 0.37 for m = 2 and 0.42 for
m = 3. From m = 4 to m = 18 it stays between 0.43 and 0.46. It does not depend on n (0.38 for each n from 2 to 6). The
fraction of helpful networks follows the same curve, at 0.43 in all.

J3h counts: 12 007 networks have VoI_sim > 2 se and U_C ≤ 10⁻⁹. 41 690 networks have U_C > 10⁻⁹ and VoI_sim ≤ 2 se.

### J4. Results

| Rule | Value | Verdict |
|---|---|---|
| J4a | 1 020 000 records. Largest relative difference of l: 4.4 × 10⁻¹¹. Smallest l: 0.0025. Smallest margin: 0.0027 | pass |
| J4b | 11 897 lineages where F and U_C rise. Median Δ = 0 [−10, 0] generations. U_C first in 49 %, same record in 26 % | same time |
| J4c | Partial ρ(U_C, y \| gain) = −0.43 [−0.445, −0.417], 20 000 lineages. l(1) − l(0): −0.45. I(X; h): −0.43 | no |
| J4d | ρ(λ, final U_C) = −0.77 [−0.778, −0.768]. Final U_C > 10⁻⁹ in 90 %. U_C / q_X: median 0.11 [0.003, 0.76] | descriptive |

The J4c verdict is "no", and the partial ρ is negative, with its CI below 0. With the same gain in the training
environment, a lineage with a larger final U_C does worse in the new environments. The two other scores show the same.

### J4c. Results

| Rule | Value | Verdict |
|---|---|---|
| J4c-a | See above | fail (the check value, see above) |
| J4c-b | 4418 lineages where F and U_C rise. Median Δ = −20 [−20, −20] generations. U_C first in 65 %, same record in 10 % | U before F |
| J4c-c | Partial ρ(U_C, y \| gain) = −0.18 [−0.217, −0.141], 9889 lineages. l(1) − l(0): −0.16. I(X; h): −0.14 | no |
| J4c-d | ρ(λ, final U_C) = −0.020 [−0.039, 0.0001]. Final U_C > 10⁻⁹ in 12 %. U_C / q_X: median 0.15 [3.4 × 10⁻⁷, 0.59]. U_C / σ_chem: median 2.1 × 10⁻⁹ [1.6 × 10⁻¹⁵, 2.4 × 10⁻⁷] | descriptive |
| J4c-e | ρ(gain of F, survival gain) = −0.46 [−0.470, −0.440], 10 000 lineages. The survival gain is above 0 in 99.99 % | no agreement |
| J4c-f | ρ(final U_C, VoI_sim) = 0.29 [0.27, 0.31]. I(X; h): 0.28. l(1) − l(0): 0.29 | yes |

All 10 000 lineages found a start network. No simulation was too stiff.

**The band of the simulation (E38, after the data).** In 99.7 % of the final networks, no trajectory leaves the band,
so the survival of the final network is the full run. In the start networks, the median fraction of trajectories that
leave the band is 0.98. So the survival gain depends almost only on the start network, and VoI_sim of the final
network is 0 in 95 % of the lineages. J4c-e and J4c-f cannot separate the final networks. The "yes" of J4c-f comes
from the 5 % of lineages with VoI_sim ≠ 0. The design used a band of 2 sd of the start network. Evolution lowered the
variance far below that.

**The speed limit (E38, after the data).** 80 % of the final networks need at least 90 % of the step cap (10⁶ steps),
and 47 % need at least 99 %. So the speed limit binds in most lineages. Without it, evolution makes the reactions
faster. The J4c results hold for evolution with this limit.

### Against the expectations
- J3a, J3d and J4c-a: expected "pass". They fail as written. In J3a and J4c-a the cause is the check value (exact
  arithmetic, E38). In J3d the cause is 26 NaN values, and the median without them is in the range.
- J3b, J3c, J3e, J4a: "pass", as expected.
- J3f "rises with m", as expected. The rise stops at about m = 4.
- J3g: U_C is a very small part of σ_chem (median 5 × 10⁻⁵), as expected.
- J3h "yes" and "U_C better" than l(1) − l(0), as expected. Also "U_C better" than I(X; h), with no firm expectation.
- J4d: ρ(λ, U_C) < 0, as expected. J4c-d: expected ρ < 0. The CI includes 0, so this expectation fails.
- J4c-e: expected "agree". The verdict is "no agreement", and the band problem above makes the test weak.

### What J3, J4 and J4c show
1. In random chemical networks, U_C predicts the survival value of the sensor (ρ = 0.70 over 328 368 networks). The
   learning rate l(1) − l(0) and the mutual information I(X; h) almost do not predict it (ρ = 0.08 and 0.04). This is
   the main result: U_C separates the information that the network uses from the information that it only holds.
2. The use of information starts with the first internal reaction. About 44 % of the networks with 4 or more reactions
   use information. U_C costs a small part of the heat: about 3 % of q_X and 0.005 % of σ_chem (medians).
3. In evolution, U_C does not predict the fitness in new environments. With the same training gain, the partial ρ is
   below 0, in the linear agents (J4) and in the chemical networks (J4c). The other scores show the same.
4. In the linear agents, U_C rises with F (same time). In the chemical networks, U_C rises 20 generations before F in
   the lineages where both rise, but U_C rises in only 44 % of the lineages, and the final U_C is above 0 in only 12 %.
5. Limits. The check of l(1) in floats fails in badly conditioned networks, and q_X can be wrong there (15 % in the
   worst of 16 networks). The J4c simulation test is weak (the band), and the speed limit binds in most J4c lineages.

## J3-tol. The tolerance of used_flow (rule written 2026-12-11, before its run)

**Why.** A check after the data (`docs/K.md`, K5f) found that the feasibility test of `semcontrols.used_flow`
accepts a filter if Var(target) rises by at most 10⁻¹² (1 + Var(target at H = 1)). This tolerance is absolute when
Var(target) is small. In 101 J3 networks the optimizer used it, and U_C is too small there.

**The fix.** The tolerance becomes relative: 10⁻¹² · |Var(target at H = 1)|. Nothing else in `used_flow` changes.
A smaller tolerance only removes filters from the feasible set. So U_C can only rise, and only in a network whose old
optimum is no longer feasible.

**What runs.** For each J3 network with ok = true in j3n and an old optimum (p, θ) that is not H = 1:
1. The screen: Var(target) at the old (p, θ), with the frequency grid of `used_flow` (the same test as the fix). If
   its rise is at most 10⁻¹² · Var(target at H = 1), the old optimum is still feasible and the minimum over a smaller
   set, so U_C does not change.
2. Otherwise, `used_flow` runs again with the fix, and the new U_C, p and θ replace the old ones.

The same for the 2400 J1 systems of e33. The outputs go to new folders (`cluster_out_j/j3n_tolfix/`,
`results/e33_j1_used_flow_tolfix.json`). The old outputs stay as they are. Then the analysis of J3 (`e35_j3_crn.py`)
runs on the new j3n folder, with the same j3s simulations, and writes `results/e35_j3_crn_tolfix.json`.

**What we report.** The number of networks whose U_C changes, the largest change, and the J3 values of the table above
(J3c, J3e, J3f, J3g, J3h) before and after. J4 and J4c (evolution) use U_C as a score inside the evolution, and a rerun
needs the cluster. They are not part of this step.

**Expectations.** U_C changes in about 100 networks (the K5f networks) and in few others. No verdict of J3 changes,
and the values of J3f, J3g and J3h change in the third digit at most.

**Smoke test and one change before the run (2026-12-11).** On the first 4 output files (2000 networks), U_C changed in
39 networks (37 helpful), much more than the expectation above: the networks of case (b) also used the tolerance,
not only the K5f networks. The largest rise of U_C was 3.2 × 10⁻⁴. These outputs were deleted, and the full run starts
again from zero. The grid screen needs about 10 hours on 4 cores. So we add a pre-screen before it: the exact rise of
Var(target) from the residues of Corollary 4.3 (`docs/proofs_k/PROOFS.md`). If it is below −10⁻³ · Var(target), the
old optimum is feasible, because the error of the grid is below 7 × 10⁻⁴ · Var(target) in all filters of K5a. Two
thirds of the networks pass the pre-screen. The others get the grid screen as above. The expectations above stay as
they are.

### J3-tol. Results (run 2026-12-11 on this PC, 2 to 4 cores)

Output: `cluster_out_j/j3n_tolfix/`, `results/e44_j3_tolfix_summary.json`, `results/e35_j3_crn_tolfix.json`,
`results/e33_j1_used_flow_tolfix.json`.

| What | Value |
|---|---|
| J1: systems with a new U_C | 15 of 2400. Largest relative change 1.0 × 10⁻⁵ |
| J3: networks with a new U_C | 20 234 of 999 998 (2.0 %), 19 487 of them helpful |
| J3: relative change of U_C | median 2 × 10⁻⁸. Above 1 %: 381 networks. Above 10 %: 120 networks |
| J3: U_C ≤ 10⁻⁹ before, above it now | 4 networks. The other way: 0 |
| J3: U_C lower now | 234 networks, by 16 % at most |
| J3 verdicts | all the same |
| J3 values of the table above | all the same at the precision of the table. J3g: n = 381 782 (was 381 778) |
| K5f networks | 99 of 104 have H* = 1 now. 4 have a coupling below 10⁻¹² Var(target) (Φ ≡ 0 up to rounding). 1 (k = 264497) has p = 1 and θ = 0.0025 |

**Against the expectations.** U_C changes in 2 % of the networks, not in about 100. The networks of case (b) used the
margin too. The changes are small, and no J3 value changes, as expected.

**A side finding: the optimizer is not global.** In 234 networks the new U_C is lower than the old one, although the
feasible set is smaller. The stricter test changes the best grid point, so Nelder-Mead starts at another point and finds
a better local minimum. So U_C from `used_flow` is an upper bound on the true minimum over class C, in J3 as in
classes A and Z of J1. We did not measure this gap in the other networks.

