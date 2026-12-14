# K1-o: the curated models that oscillate

Written 2026-12-14, before the run. Step K1-o of `docs/ROADMAP_NEXT.md` (phase 4).

## Why

K1 excluded 185 curated models of BioModels as "unstable" (rule 4: the steady state has an eigenvalue with a
positive real part). Many of them are oscillators (circadian clocks, the cell cycle, calcium). K1-o asks two things:
1. How many of the 185 models go to a limit cycle?
2. For the limit cycles: is "calm B" as common in family I as in K1n (25.9 %, F = 10)?

## Theory: the mean kernel of an oscillator

Near a limit cycle with period P, a small input u gives the linear periodic system dp/dt = A(t) p + B(t) u,
y = C p. The input does not know the phase of the cycle. So we take the phase as uniform and independent of the
input. Then the covariance of y with u (the viability of K1) depends only on the mean kernel Kbar(t), the mean over
the phase of the impulse response. Theorem 4 applies to Kbar, and the calm test of K1n uses its Laplace transform at
real λ > 0:

    H0(λ) = mean over one period of C p(t),   with p periodic and dp/dt = (A(t) − λ) p + B(t).

(The input e^{λt} gives the state e^{λt} p(t).) For λ > 0 this periodic solution exists and is unique, because the
Floquet multipliers of a stable cycle have |μ| ≤ 1 (one of them is 1, the phase), and then |e^{−λP} μ| < 1.

**Limit of the theory.** Kbar has a part that does not decay (the phase drift). Its Laplace transform exists for
λ > 0, and the calm test uses only λ > 0. The kernel is not integrable, so the statements of Theorem 4 for
oscillating worlds (Corollary 4.2) are not tested here.

## Method

Code: `experiments/e61_k1o.py`. The loader of K1-e (`e60.load_model`, the same as K1 for these models) with the new
option `keep_unstable=True`. It gives the unstable steady state, Q, the inputs and the eigenvalues.

**1. Classification.** P0 = 2π/|Im μ| for the eigenvalue μ with the largest real part (1/Re μ if μ is real).
roadrunner simulates from the initial state of the model, in up to 3 parts of length 200 P0 (20 001 points each,
tolerances 1e-9 and 1e-12). After each part, on its second half:
- "diverges": a value that is not finite or above 1e12 (1 + max |x(0)|).
- "other_steady": every variable changes by at most 1e-6 of its maximum (a stable point).
- a cycle candidate: the variable with the largest relative range crosses its mid value upward at least 6 times, and
  the last 5 periods agree within 1 %. A fine simulation finds the next crossing and the period P. The state at the
  crossing is a simulated state. The candidate is a "limit_cycle" if the orbit from this state closes after P within
  1e-4 of the largest value (max norm). If not, the next part continues the simulation.
- After 3 parts: "other_not_closed" (a candidate that did not close, for example a slow approach, a torus or chaos)
  or "other".

A limit cycle with a value below −1e-9 times the largest value is "limit_cycle_negative". A limit cycle with more
than 100 states after the reduction is "limit_cycle_too_big". Only "limit_cycle" models get labels.

**2. Kernels.** The orbit at 4 × 1600 + 1 points (tolerances 1e-10 and 1e-14). N = 1600 steps of length h = P/N.
In each step, A = Qᵀ J Q and B are held at the midpoint (J and the family I inputs from central differences with the
step of K1). The step map is exact for the homogeneous part (the matrix exponential). The input term uses
I0 = ∫₀ʰ e^{Av} dv and I1 = ∫₀ʰ v e^{Av} dv, with ∫₀ʰ e^{−λv} e^{Av} dv B ≈ (I0 − λ I1) B. Families I and II as in K1:
family I are the boundary species (B(t) along the orbit), family II the reaction fluxes (B = Qᵀ N, constant). The
outputs are all species.

**Grid.** λ = (2π/P) 10^x, x from −2 to 1 in 61 steps (from 1/100 to 10 times the cycle frequency).

**Noise floor (as K1n).** H0 three times: a (N = 1600, step 1e-6), b (N = 3200, step 1e-6), c (N = 1600, step
1e-5). δ = F max(|H0a − H0b|, |H0a − H0c|). A grid point is resolved if |H0a| > δ and |H0a| > 1e-8 max |H0a|. "calm
B" if the resolved points of a pathway do not all have the same sign. "noise" if a pathway has no resolved point.
F = 10 is the main value. A pathway is coupled as in K1, with the norm of the mean B(t) for family I.

Each model runs in its own process, with a limit of 3600 s ("timeout"). 2 workers.

## Checks

**K1o-s** (all three parts must pass):
- (a) The Stuart–Landau oscillator dz/dt = (1 + iω) z − |z|² z + u, input on x, output x, P = 1. The exact mean
  kernel is H0(s) = ½ [(s + 2)/((s + 2)² + ω²) + s/(s² + ω²)]. "pass" if the maximum relative error on the grid is at
  most 1e-3.
- (b) A = diag(−1, −3) and the periodic input B(t) = (1 + 0.8 cos ωt, 1 + 0.8 sin ωt), output x1 − 2 x2. The exact
  H0 is 1/(s + 1) − 2/(s + 3), with a zero at s = 1. "pass" if the error is at most 1e-3 (relative, with a floor of
  1e-3 of the maximum) and the sign change is in the grid interval that holds s = 1.
- (c) 5 random K1n models with a stable steady state (seed 20261214). With the steady state as a constant "orbit"
  (P = 2π/r), H0 must equal K of K1 (maximum relative error at most 1e-3 over the points with |K| above 1e-6 of the
  maximum, family I or else II, up to 8 inputs).

A test before this text gave errors of 2.6e-4 in (a), (b) and (c), and the classification on 3 models. These are
code tests: no label was looked at.

If K1o-s fails, K1o-1 and K1o-2 are "invalid".

## Rules (fixed before the run)

| # | Question | Rule |
|---|---|---|
| K1o-1 | How many oscillate? | Descriptive: the classification of the 185 models. The number of models and pathways in families I and II, and the number of "noise" pathways |
| K1o-2 | Is "calm B" as common as in K1n? | Family I, F = 10, resolved pathways of the "limit_cycle" models. d = (fraction in K1-o) − (fraction in K1n, 25.9 %). 95 % bootstrap CI of d, 2000 resamples of the models in each set (seed 20261214). "higher" if the CI is above 0, "lower" if below 0, "no difference" otherwise. Fewer than 2 models: "too few models" |

## Expectation (before the run)

The roadmap says that BioModels has 75 circadian, 199 cell-cycle and 126 calcium models. We expect that about half
of the 185 models are limit cycles. Most of these models have no boundary species, so family I is small (in K1-e,
12 of 75 models). Our guess for K1o-2 is "too few models" or "no difference".

## Results

Run of 2026-12-14, 14:05 to 14:12, 2 workers. Output `cluster_out_k/k1o/` (not in git), verdicts
`results/e61_k1o.json`, log `results/e61_k1o_run.log`. After the run, one error in `analyze()` was fixed: the family
II count used a function of K1-x that reads only the status "ok", so it gave 0 pathways. The fix changes only that
descriptive count.

### K1o-s: pass

(a) Stuart–Landau: maximum relative error 2.6e-4. (b) Periodic input: error 2.6e-4, the sign change is at s = 1.
(c) 5 of 5 K1n models: error 2.6e-4 in each.

### K1o-1: how many oscillate (descriptive)

| Class | Models |
|---|---|
| limit_cycle | **67** |
| other_steady (a stable point) | 65 |
| other (no cycle found in 3 parts) | 33 |
| other_not_closed | 8 |
| sim_error (roadrunner stops) | 10 |
| diverges | 2 |
| timeout | 0 |

36 % of the "unstable" models of K1 are limit cycles. 35 % go from their initial state to a stable point: the
unstable steady state of K1 is then not the state that the model reaches. The limit cycles are small (median 5
states, maximum 24). The longest model took 103 s.

- Family I: 16 of the 67 limit cycles have boundary species. 10 have coupled pathways (185 pathways), 9 have resolved
  pathways (183 resolved, 2 "noise").
- Family II: 67 models, 9542 pathways, 6 "noise", **26.3 % "calm B"** among the resolved ones.

### K1o-2: calm B in family I

| | Fraction "calm B" | Models |
|---|---|---|
| K1-o | 23.0 % (42 of 183) | 9 |
| K1n | 25.9 % | 86 |
| d | −3.0 points, 95 % CI [−14.6, +14.1] | |

**Verdict: "no difference".** The CI is wide, because only 9 models have resolved family I pathways.

### What K1-o shows

1. About one third of the "unstable" models of K1 are oscillators with a closed orbit. A second third goes to
   another stable point.
2. For the mean response of an oscillator, wasted bits are as common as in the stable models: 23 % in family I
   (9 models) and 26 % in family II (67 models), against 25.9 % in K1n. The phase average does not remove the sign
   changes.
3. The answer for family I comes from 9 models only.

**Post hoc (not a verdict):** 3 of the 10 "sim_error" models stop with "mxstep 20000". The code sets `max_steps` to
1e6, but roadrunner did not use this value. A second run with the right setting could move some of these models to
another class.
