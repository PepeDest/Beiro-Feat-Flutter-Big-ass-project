# K1-v: a second viability for the sieve of K1 (a variance, as in paper J)

Written 2026-12-14, before the run. Step K1-v of `docs/ROADMAP_NEXT.md` (phase 4).

## Why

K1 uses the viability V = Cov(y, s): the output y should follow the signal s. `docs/K.md` says: "Another viability can
give another answer." Paper J uses V = −Var(target), where the signal pushes the target directly and the agent must
cancel the push. K1-v asks if this second viability changes the labels of K1.

## Remark (ours): with one input, a variance gives the labels of K1 again

Take one input i, the garbling of `docs/K.md` (ĥ = H ∗ s + ξ, with the noise that keeps the law of s), and the
output y = K_i ∗ ĥ. Then Var(y) does not depend on H, because y sees only ĥ, and ĥ has the law of s. For any
viability of the form −E[(y − g s)²], V(H) − V(1) = 2g (Cov(y_H, s) − Cov(y_1, s)). This is g times the viability of
K1. The labels "calm A" and "calm B" do not change when the viability changes sign. So a variance viability can change
the answer only if the signal has a second route to the output that the garbling does not touch.

## The test: two inputs (a channel and a push)

- Triples (i, j, o) of family I: i is the channel (garbled), j is the push (not garbled), o is the output. The same
  signal s enters at the boundary species i and j. i ≠ j, and both pathways i → o and j → o are coupled in K1n.
- V = −Var(y_o). With the noise that keeps the law of the channel input, Var(y_o) is linear in H − 1 (as in J1).
- Residue form (ours, the method of Corollary 4.3). With S(s) = Σ_m c_m 2λ_m / (λ_m² − s²) and
  G(s) = K_i(s) K_j(−s) S(s): V(H) − V(1) = Re Σ_k b_k (Ĥ(s_k) − 1), with b_k = 2 Res(G, s_k). The points s_k are the
  rates λ_m of the signal and the relaxation rates −p of the model (p an eigenvalue of A).
- For one rate λ (c = 1): Res at λ = −K_i(λ) K_j(−λ). Res at −p_m = −α_m K_i(−p_m) 2λ / (λ² − p_m²), with
  K_j(s) = Σ_m α_m / (s − p_m) from the eigenvectors of A.
- The channel helps if v(λ) = V(1) − V(0) = Re Σ_k b_k > 0. Theorem 4 uses Φ(t; λ) = Re Σ_k b_k s_k / (s_k² + t²).
- A calm signal is a mixture with c_m ≥ 0. v and Φ are linear in the mixture. So **"calm B (variance)"** means: for
  some t, a mixture of the points (v(λ), Φ(t; λ)) has v > 0 and Φ < 0. In two dimensions this is a test on the angles
  of the points: their cone must meet the open quadrant {v > 0, Φ < 0}. "calm A (variance)": not calm B, and v > 0 for
  some λ. "not helpful": v ≤ 0 for every λ.

## Grids and data

- The models of K1n with two or more coupled inputs of family I. A, the input columns and Q come from
  `e42_k1_biomodels.load_model` (the method of K1, central differences).
- Noise floor (as in K1n): the run computes every label twice, with the Jacobian steps 10⁻⁶ and 10⁻⁵. The label of a
  triple is the common label if the two agree, and "unresolved" if not. Unresolved triples stay out of K1v-1 to K1v-3,
  and the counts give their number.
- λ = r × 10^x and t = r × 10^x, with x from −4 to 4 (401 values for λ, 201 for t), plus t = 0 and t = ∞ (Ψ).
- A triple is "degenerate" if the condition number of the eigenvectors of A is above 10⁸, or two eigenvalues are closer
  than 10⁻⁹ r. Degenerate triples stay out of the counts, and the counts give their number.
- The cone test drops points with a norm below 10⁻⁸ (after we divide v and Φ by their largest absolute value for that
  t). The open quadrant shrinks by 10⁻⁶ rad on each side.

## Rules (fixed before the run)

| # | Question | Rule |
|---|---|---|
| K1v-c | Is the residue form right? | For 3 random triples in each model (all if fewer), 2 random λ and 2 filters (Ĥ = p / (1 + sθ) and the all-pass (1 − sθ) / (1 + sθ), random p and θ), compare the residue form with a direct frequency integral (adaptive, on a log grid). "pass" if the difference is at most 10⁻⁶ of Var(y) in ≥ 95 % of the cases |
| K1v-1 | How common is "calm B (variance)"? | Descriptive: the counts of calm A, calm B, not helpful and degenerate. The fraction of calm B among the helpful triples, pooled and as the median over the models |
| K1v-2 | Does the viability change the answer? | Compare the label of each helpful triple with the K1n label (F = 10) of its channel pathway i → o. Triples whose channel pathway is "noise" in K1n stay out. "same answer" if they agree in ≥ 90 % of the helpful triples (pooled), "different answer" otherwise |
| K1v-3 | Is the push the reason? | Descriptive: the fraction of calm B among the triples whose K1n channel label is calm A, and among those with calm B |

If K1v-c fails, the K1v-1 to K1v-3 results are "invalid", and we look for the error first.

## Expectation (before the run)

The push adds the relaxation rates of the model as new points s_k, and their weights can have any sign. So we expect
more calm B than in K1, and K1v-2 "different answer". This is a guess, not a prediction from a theorem.

## Results (run 2026-12-14, `experiments/e58_k1v.py`, `results/e58_k1v.json`, `cluster_out_k/k1v/`)

57 models enter (all load). 2 models are degenerate (38 triples). 40 724 triples in total.

| Rule | Result | Verdict |
|---|---|---|
| K1v-c | 656 of 660 cases (99.4 %) agree to 10⁻⁶ of Var(y) | pass |
| K1v-1 | 22 142 calm B, 2214 calm A, 16 268 not helpful, 62 unresolved, 38 degenerate. Calm B among the helpful triples: 90.9 % pooled, median over the 46 models 80 %. All 46 models with a helpful triple have calm B | descriptive |
| K1v-2 | The label agrees with the K1n label of the channel pathway in 9789 of 24 327 triples (40 %). K1n A → K1-v B: 13 714. K1n B → K1-v A: 824 | **different answer** |
| K1v-3 | Calm B: 90.9 % where the channel pathway is calm A in K1n, 91.1 % where it is calm B | descriptive |

**Post hoc (not rules).**
- The 4 failed cases of K1v-c are all in BIOMD0000000576, where Var(y) is 3 × 10⁻²⁴ to 2 × 10⁻²¹. The absolute
  differences (10⁻²⁸ to 2 × 10⁻²²) are rounding at that scale.
- One model, BIOMD0000000503, gives 15 528 of the 24 356 helpful triples. Without it, calm B is 86 % pooled.

**Against the expectation.** We expected more calm B than in K1, and K1v-2 "different answer". Both are true, but the
size is larger than we thought: with a push, calm B is the rule (80 % to 91 %), not the exception (26 % in K1n). The
K1n label of the channel does not predict the K1-v label (K1v-3: 91 % in both groups).

**What this means.**
- The answer of K depends on the viability. With "follow the signal" (Cov), most pathways use every bit in a calm
  world. With "cancel a push of the same signal" (−Var), almost every helpful triple has wasted bits in some calm
  world.
- The reason is in the residue form. The push adds the relaxation rates of the model as points s_k, and their weights
  have both signs. A mixture of calm signals can then make Φ negative at some t while the channel still helps.
- The two-input setting is ours. A real cell does not always get the same signal at two boundary species. So K1-v is a
  statement about these models under this viability, as `docs/K.md` says for K1.
