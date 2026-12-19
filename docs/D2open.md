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

## Run log (2026-12-19)

D2-0: **pass** (`results/e81_d2_check.json`). The main run went from 12:02 to 14:50 on 3 cores: 936 tasks, 0 errors
(`results/e81_d2_run.log`). Analysis: `--analyze`, `results/e81_d2_open_choices.json`.

## Results

**Base variant against D.md.** The new base run gives η̂_c = 0.0723 [0.0710, 0.0737] (D.md: 0.0713), K_c = 1.564
(D.md: 1.564) and E_sync = 0.091 (D.md: 0.091). So the base variant repeats D.md.

| Rule | Verdict |
|---|---|
| D2-0 | pass |
| D2-1 | **explained** (by the rule, but only through wide CIs, see below) |
| D2-2 | **robust** |
| D2-3 | **explained** (Euler integrator, Poisson jumps) |
| D2-4 | **robust** |

**The claims.** "The zero-information controls do not depend on the open choices": **met** (D2-0 pass, D2-2 and D2-4
robust). "An open choice explains a difference from the papers": **met** by the rules. The post hoc checks below show
that only one part of it is firm: the integrator explains the Kuramoto efficacy.

### Forager (v = 20, R = 4)

| Variant (wall, fuel, aim) | η̂_c [95 % CI] | V(η = 0) | V(η = 1) / Eq. (11) | F_free v = 20 | F_free v = 5 | Censored runs |
|---|---|---|---|---|---|---|
| reflect, cap, lock (base) | 0.0723 [0.0710, 0.0737] | 13.0 | 1.052 | 0.030 | 0.297 | 0 |
| reflect, cap, re-aim | 0.0391 [0.0166, 0.1284] | 14.3 | 0.782 | 0.011 | 0.175 | 0 |
| reflect, no cap, lock | 0.0673 [0.0647, 0.0688] | 22.8 | 1.053 | 0.017 | 0.295 | 0 |
| reflect, no cap, re-aim | 0.0425 [0.0299, 0.0704] | 27.6 | 0.781 | 0.006 | 0.172 | 0 |
| periodic, cap, lock | 0.0673 [0.0651, 0.0692] | 17.4 | 1.055 | 0.022 | 0.288 | 0 |
| periodic, cap, re-aim | 0.0765 [0.0500, 0.1076] | 20.7 | 0.781 | 0.007 | 0.170 | 0 |
| periodic, no cap, lock | 0.1097 [0.1044, 0.1135] | 172 | 1.044 | 0.002 | 0.294 | 1 |
| periodic, no cap, re-aim | 0.0939 [0.0904, 0.0995] | 1768 | 0.775 | 0.000 | 0.168 | 1452 |

- D2-1: two CIs contain 0.0804: "reflect, cap, re-aim" and "periodic, cap, re-aim". Both CIs are very wide (0.11 and
  0.06). No variant with a narrow CI contains 0.0804. With the lock, the threshold goes from 0.067 to 0.110.
- D2-2: F_free at v = 20 is 0.000 to 0.030 in all 8 variants (rule: below 0.1). At v = 5 it is 0.17 to 0.30.

### Kuramoto

| Variant (integrator, jumps) | K_c | K_c^A | Shift | E_sync (η = 0) | F_free [95 % CI] |
|---|---|---|---|---|---|
| RK4, Poisson (base) | 1.564 | 2.397 | 0.833 | 0.091 | 0.046 [0.034, 0.056] |
| RK4, even | 1.564 | no fit | — | 0.094 | 0.037 [0.026, 0.048] |
| Euler, Poisson | 1.591 | 2.056 | 0.464 | 0.194 | 0.032 [0.021, 0.042] |
| Euler, even | 1.591 | 2.454 | 0.862 | 0.204 | 0.042 [0.031, 0.052] |

| Scale-free graph | V(η = 0) | F_free [95 % CI] |
|---|---|---|
| configuration model, k^−2.5 (base) | 0.190 | 0.149 [0.092, 0.196] |
| Barabási–Albert, m = 2 | 0.210 | 0.172 [0.135, 0.212] |

- D2-3: "Euler, Poisson" meets both parts (shift 0.464 in 0.393 ± 0.1, E_sync 0.194 in [0.15, 0.25]).
- D2-4: F_free is 0.032 to 0.172 in all 6 variants (rule: below 0.3).

**D2-5 (the size of each choice).** Forager: the re-aim rule lowers V(η = 1)/Eq. (11) by 0.27, and changes η̂_c by
−0.016. The periodic wall raises η̂_c by 0.032 and the no-cap rule by 0.015 (both mostly through the "periodic, no
cap" variants). All three choices change F_free by less than 0.012. Kuramoto: the Euler integrator raises E_sync by
0.107. The jump rule changes E_sync by 0.006. The graph law changes F_free by 0.023.

**Expectations against results.** D2-0 pass: met. D2-1 "not explained": not met by the rule. D2-2 robust: met. D2-3
"not explained": not met. D2-4 robust: met.

### Post hoc checks (not pre-registered)

`experiments/e81_d2_posthoc.py`, `results/e81_d2_posthoc.txt`.

1. **The shift is not stable.** With 32 values of K, only 2 to 4 points fall in the fit window 0.25 < r < 0.7. In 200
   bootstrap copies, the fit fails in 1 to 149 copies. The 95 % CI of the shift is [−2.43, 1.06] for "Euler,
   Poisson", [0.66, 0.85] for the base and [0.31, 0.92] for "Euler, even". So the shift part of D2-3 is not firm.
2. **The efficacy is stable.** The 95 % CI of E_sync is [0.077, 0.108] (RK4, Poisson), [0.080, 0.109] (RK4, even),
   [0.174, 0.212] (Euler, Poisson) and [0.184, 0.225] (Euler, even). Both Euler variants are in the paper range, and
   both RK4 variants are below it. Also, Euler gives K_c = 1.591 without the agent, near the paper value 1.595 (RK4:
   1.564). This is the firm finding: **the Euler integrator explains the Kuramoto efficacy and K_c.**
3. **The re-aim rule does not fit the paper.** It gives V(η = 1) at 0.78 of Eq. (11), and the lock gives 1.04 to 1.06.
   Eq. (11) is a result of the paper, so the lock is the better reading, as Fig. 1 of the paper also shows. With the
   lock, no variant gives a CI that contains 0.0804. So we do not think that the forager threshold is explained.
4. **The "periodic, no cap, re-aim" forager is censored.** 1452 of its runs reach 10⁴ time units. Its V and η̂_c are
   lower bounds, not estimates.

**Summary.**
1. The zero-information controls stay the same in all 14 variants: the blind forager keeps at most 3 % of the gain at
   v = 20, and the blind Kuramoto agent keeps at most 17 %. This supports the main result of paper D.
2. The Kuramoto difference has a likely cause: an Euler integrator in place of RK4. With Euler the efficacy (0.19 to
   0.20) and K_c (1.591) match the paper. The shift is too noisy in this run to judge.
3. The forager threshold stays below Eq. (4) with the lock. No open choice in this sweep explains it.
