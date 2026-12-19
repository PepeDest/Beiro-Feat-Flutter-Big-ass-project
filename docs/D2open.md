# D2: the open choices of the Rochester models

This file starts on 2026-12-19. It is step D2 of phase 5 in `ROADMAP_NEXT.md`, and point 1b of referee D: "no sweep
over the open choices". The rules come before the run.

## Why

In `docs/D.md` we rebuilt two models of the Rochester group from the text: the foraging agent (Sowinski 2023) and the
Kuramoto agent (Sowinski, Frank and Ghoshal 2024). Some numbers differ from the papers:
- Forager: the threshold η̂_c is 0.0713, 11 % below Eq. (4) (0.0804), at v = 20 and R = 4.
- Kuramoto: the shift of the critical coupling is 0.80, about twice the paper value (0.39). The efficacy in the
  synchronised range is 0.09, about half the paper value (about 0.2).

The papers do not state some details, so we made choices (D.md, D0). D2 changes these choices one at a time and in
all combinations. Two questions:
1. Does one choice explain a difference?
2. Do the zero-information controls (D3, the main new result of paper D) stay the same?

We did not get an answer from the authors (email 3 is not sent). An answer can make this sweep smaller. Without it, we
sweep all the choices below.

## The choices

**Forager (v = 20, R = 4, and v = 5 for the control).** Three choices, 2 × 2 × 2 = 8 variants.

| Code | Base (D.md) | Other choice |
|---|---|---|
| W, wall | reflect: x ↦ 2L − x | periodic: x ↦ x − L, with distances on the torus |
| F, fuel | a cap: s ↦ min(s + ε, 1) | no cap. A run that reaches 10⁴ time units is censored and counts with T = 10⁴ |
| A, aim | lock: one noise draw at a detection, the heading stays until a harvest | re-aim: at each step with a resource within R, aim at the nearest resource with a new noise draw |

**Kuramoto, fully connected (N = 1024).** Two choices, 2 × 2 = 4 variants.

| Code | Base (D.md) | Other choice |
|---|---|---|
| I, integrator | RK4, the kicks between the steps | Euler, the kicks between the steps |
| J, jumps | a Poisson number with mean βNΔt in each step | an even rate: a counter adds βNΔt in each step, and the agent jumps once for each whole unit |

**Kuramoto, scale-free graph (N = 1000).** One choice, 2 variants, with the base integrator and jumps.

| Code | Base (D.md) | Other choice |
|---|---|---|
| G, graph | configuration model, P(k) ∝ k^−2.5, 2 ≤ k ≤ 100 | Barabási–Albert, m = 2 (⟨k⟩ ≈ 4, P(k) ∝ k^−3) |

## The runs

All the other parameters are the D.md values. The base variant uses a new seed set, so it is a new run of the D.md
model at a lower precision.

- Forager, v = 20, R = 4: η on the 50 values 0, 0.003, …, 0.147 (every second value of the D.md grid on [0, 0.15))
  and η = 1. 2000 runs for each η, and 10⁴ runs at η = 0 and η = 1.
- Forager, v = 5, R = 4: η = 0 and η = 1, 10⁴ runs each (for the control only).
- Kuramoto, fully connected: 32 values of K on [0, 4]. η = 0 and η = 1, 64 runs with the agent for each (K, η).
  128 runs without the agent for each K and each integrator.
- Kuramoto, scale-free: 32 values of σ on [0, 1]. η = 0 and η = 1, 32 runs with the agent for each (σ, η). 64 runs
  without the agent for each σ and each graph law. Each run draws a new graph.

Estimators: as in D.md. η̂_c is the break of a continuous two-segment fit on η in [0, 0.15), with a CI from 500
bootstrap copies of the runs at each η. F_free (forager) = (V(η = 1) − s0) / (V(η = 0) − s0). K_c from the fit
r = A √(K − K_c) on the points with 0.25 < r < 0.7. E_sync = the mean efficacy on K in [2.5, 4]. F_free (Kuramoto)
= V(η = 1) / V(η = 0) with a uniform ρ over the sweep.

**Cost test (2026-12-19, before the run, not a result).** 100 runs of each forager variant at v = 20, η = 0.05,
to set the run counts. The periodic wall with no cap gives long lives: a mean of 110 time units with the lock and
1011 with the re-aim rule (8 of 100 runs censored). These two variants cost 0.08 and 0.74 s for each run, against
0.01 to 0.02 s for the others. So the two "periodic, no cap" variants get 500 runs for each η and 2000 runs at η = 0
and η = 1. The other variants keep the counts above. Their CIs are wider.

The run uses 3 cores on the PC.

## Rules

| Rule | Question | Test and verdict |
|---|---|---|
| D2-0 | Is the base variant the D.md code? | The base forager on 30 seeds (v = 20, η = 0.05) and two base Kuramoto runs (fully connected K = 2, η = 0.3, and scale-free σ = 0.5, η = 0.3) give the same numbers as `vlife.rochester`. "pass" if all are equal. If "fail", we fix the code before the main run |
| D2-1 | Does an open choice explain the forager threshold? | η̂_c with its 95 % CI for each of the 8 variants. "not testable" if the CI of the base variant contains 0.0804. Else "explained" if the CI of at least one other variant contains 0.0804, and "not explained" if none does |
| D2-2 | Does the forager control stay the same? | F_free at v = 20 for each of the 8 variants. "robust" if all 8 values are below 0.1, else "not robust". At v = 5, descriptive |
| D2-3 | Does an open choice explain the Kuramoto numbers? | For each of the 4 fully connected variants: the shift K_c^A − K_c and E_sync at η = 0. "not testable" if the base variant meets both parts below. Else "explained" if one other variant has the shift within 0.393 ± 0.1 and E_sync in [0.15, 0.25]. "explains the shift only" or "explains the efficacy only" if a variant meets one part. Else "not explained" |
| D2-4 | Does the Kuramoto control stay the same? | F_free (uniform ρ) for the 4 fully connected variants and the 2 scale-free graph laws. "robust" if all 6 values are below 0.3, else "not robust" |
| D2-5 | How large is each choice? | For each choice, the mean over the variants with the other choice minus the mean over the variants with the base choice, for η̂_c, V(η = 1)/Eq. (11) and F_free (forager), and for the shift, E_sync and F_free (Kuramoto). Descriptive |

**The claim for paper D.** "The zero-information controls do not depend on the open choices" needs D2-0 "pass", D2-2
"robust" and D2-4 "robust". "An open choice explains a difference from the papers" needs D2-1 or D2-3 "explained".

**Expectations (written before the run).**
- D2-0: pass.
- D2-1: not explained, with low confidence. D3dt showed that the time step is not the cause. The aim rule can move
  the threshold.
- D2-2: robust, with high confidence.
- D2-3: not explained, with low confidence.
- D2-4: robust, with medium confidence.

## Limits

- The sweep covers only the choices in the tables. The authors can use another choice that we did not think of.
- The runs are fewer than in D.md, so the CIs are wider. A wide CI makes "explained" easier. The "not testable" rule
  protects against the worst case.
- The no-cap forager can live long. At v = 20 the D.md test gave a mean of 24.8 time units at η = 0, far from the
  limit of 10⁴. We report the number of censored runs.
