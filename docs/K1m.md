# K1-m: which circuits make the "calm B" pathways of K1

K1 (docs/K.md) found "calm B" in 1290 of the 4778 coupled pathways of family I (signals: a boundary species in, a state
species out), in 55 of 87 models. "Calm B" means that K(λ) changes sign on the real grid, so a causal filter of the
signal can keep more viability in some calm world. K1-m asks what circuits these pathways are. No new data: the models
are the files of K1 (`cluster/data/biomodels_curated`, with the SHA-256 list of K1).

## A lemma: what a sign change needs (written before the run)

Take the full Jacobian J of the state species at the steady state and the input column b = ∂f/∂B (both from the
code of K1). For λ > 0 the pathway kernel is K(λ) = e_yᵀ(λI − J)⁻¹ b. The eigenvalues of J are the eigenvalues of
the stable reduced matrix A and m zeros (one for each conservation law), so det(λI − J) > 0 for every λ > 0. The
Coates (Mason) formula gives

  K(λ) det(λI − J) = N(λ) = Σ_i b_i Σ_{P: i → y} w(P) det(λI − J_P̄),

with the sum over the simple paths P from an input node i (b_i ≠ 0) to y in the signed graph of J (an edge u → v if
J_vu ≠ 0, u ≠ v). w(P) is the product of the entries of J along P, and J_P̄ is J without the rows and columns of
the nodes of P. The trivial path (i = y) has w = 1.

**Consequence.** If all products b_i w(P) have the same sign, and det(λI − J_P̄) > 0 on the grid for every path,
then N has one sign and the pathway is "calm A". So a "calm B" pathway needs at least one of:
- **(I) incoherent paths:** two paths from the input to the output with opposite signs (an incoherent feed-forward
  structure in the broad sense);
- **(II) an unstable part off a path:** for some path P, J_P̄ has an odd number of real eigenvalues above λ, for
  some λ of the grid. This needs a positive feedback loop that is unstable on its own when the path is cut.

Negative feedback alone never gives "calm B". A loop through the path drops out of J_P̄. A stable loop off the path
keeps det(λI − J_P̄) > 0. Example: the integral feedback adapter has K(s) = s/(s² + s + 1), a zero at s = 0, so it is
"calm A". An incoherent feed-forward loop with an undershoot has a zero at s > 0, so it is "calm B".

## Method

Code: `experiments/e51_k1m.py`. For each of the 87 models of family I:
1. The steady state, J and the input columns again, with `load_model` of `experiments/e42_k1_biomodels.py`. (The
   only change to that file: `load_model` also returns J, the raw input columns and their names. No K1 result
   changes.)
2. The calm labels again: from the reduced system as in K1, and from the full J with the raw input column.
3. The signed graph of J, with all nonzero entries (the central differences of K1 give exact zeros where no reaction
   links two species).
4. **Path signs.** Stage 1: a depth-first search over all simple paths from the input nodes of one input, up to
   300 000 steps. Stage 2, for an output with one sign only when stage 1 stops at the cap: first a balance test (signs
   σ on the nodes that the input reaches and that reach y, with sign(u → v) = σ_u σ_v on every edge among them; if it
   holds, all paths have the same sign). Otherwise a search over the paths to y only, up to 300 000 steps, that stops
   when it finds both signs. An output that is not resolved after stage 2 is "unresolved".
5. **Off-path test (K1m-b).** For a coherent "calm B" pathway: the simple paths to y (at most 10 000), and for each
   path the real eigenvalues of J_P̄ (a real eigenvalue: |Im μ| ≤ 10⁻⁹ |μ|). The pathway is "explained" if some path
   gives an odd number of real eigenvalues above some grid λ. If no path does, and the path list is complete, the
   pathway is "unexplained". If the list stops at 10 000 paths with no such path, it is "unresolved".
6. **Shape**, from K on the real grid of K1 (the reduced system), with the points |K| > 10⁻⁸ max |K| as in K1:
   - "reversal" if the sign at the smallest such λ (the slow, late part of the response) is not the sign at the
     largest such λ (the fast, early part). The step response then starts in one direction and ends in the other.
   - "dip" if the two signs are the same (an even number of sign changes).
   - "adapter" if |K| at the first grid point (λ = 10⁻⁴ r, close to the steady-state gain) is ≤ 0.1 max |K|.
7. **Early sign (K1m-4).** A breadth-first search gives the shortest paths and their signs (exact). For large λ,
   K(λ) ≈ (Σ over the shortest paths of b_i w(P)) / λ^(L+1). So the sign at the largest grid point is the sign of
   the shortest paths when they all have the same sign. We test this where the grid end is ≥ 10 times the spectral
   radius of A.
8. **Sensitivity (descriptive).** The incoherent "calm B" pathways again, with the edges below 10⁻¹⁰ max |J| (and
   input entries below 10⁻¹⁰ max |b|) dropped. How many stay incoherent?

**Synthetic circuits (part of K1m-a).** Three 3-node circuits with a known answer: an incoherent feed-forward loop
(K = (s − 1.8)/((s + 1)²(s + 0.2)), "calm B", incoherent), an integral-type negative feedback (one path, "calm A",
no off-path instability) and a self-activating node off the path ("calm B", coherent, off-path instability).

**Smoke test (2026-12-13, not a rule).** The code ran on the three synthetic circuits (all right) and printed the graph
sizes and the times of the path search for the 87 models, with no labels. Stage 1 stopped at the cap for some inputs
of the larger models (BIOMD0000000070, 093, 094, 392, 503, 574 and others). This is why stage 2 is in the method.
With stage 2, about 150 outputs (over all outputs with one sign after stage 1, coupled or not) stay at the cap: 52 in
BIOMD0000000574 (194 species), 46 in BIOMD0000000635 and 636, and about 50 in the other models. That is about 3 % of
the 4778 coupled pathways. The path search of all 87 models took less than 10 minutes.

## Rules

| Rule | Question | Verdict |
|---|---|---|
| K1m-a | Is the code right? | "pass" if (i) the three synthetic circuits give the known answers, (ii) the reduced labels are the same as the stored K1 labels in ≥ 99.9 % of the coupled pathways (and ≤ 0.1 % of the pathways are not in the stored set), and (iii) the full-J labels agree with the reduced labels in ≥ 99 % |
| K1m-b | Does the lemma hold on the data? | On the "calm B" pathways (reduced and full labels both "calm B"): "pass" if no coherent pathway is "unexplained", and the coherent pathways that are "unresolved" in step 5 are ≤ 5 % of the "calm B" pathways |
| K1m-1 | Incoherent paths or feedback? | Among the "calm B" pathways with resolved path signs: "incoherent paths dominate" if ≥ 90 % are incoherent, "feedback has a real share" if < 90 %. "Not testable" if > 20 % of the "calm B" pathways are unresolved |
| K1m-2 | Is incoherence nearly enough? | Among the coupled pathways with resolved signs that are incoherent (and with reduced and full labels that agree): "incoherence is almost enough" if ≥ 50 % are "calm B", "incoherence is common, calm B is not" if < 50 %. "Not testable" if > 20 % of these pathways are unresolved |
| K1m-3 | What shape? (descriptive) | The counts of "reversal", "dip" and "adapter" among the "calm B" pathways, and the fraction of "adapter" among the "calm A" pathways |
| K1m-4 | Is the early sign the sign of the shortest paths? | "pass" if they agree in ≥ 95 % of the pathways where the shortest paths have one sign and the grid end is ≥ 10 times the spectral radius |

**What we report (descriptive).** The table of the models with "calm B", with the counts of incoherent, reversal and
adapter pathways. The sensitivity check of step 8. Our reading of what the top models are (metabolism, signalling,
and so on). This reading is not a rule.

**Expectations.** K1m-a, K1m-b and K1m-4 "pass" (they test the code and the lemma). K1m-1: "incoherent paths
dominate". Stable biochemical networks seldom have a part that is unstable on its own. K1m-2: "incoherence is common,
calm B is not", because one path is often much stronger than the other at every λ. K1m-3: most "calm B" pathways are
"reversal" (one zero is the simplest case).

**Where it runs.** This PC, one process. The smoke test took a few minutes.

## Results (run of 2026-12-13 on this PC)

`python experiments/e51_k1m.py --run cluster_out_k/k1m`, then `--analyze`. Output: `results/e51_k1m.json`. All 87
models ran. The run took 5 minutes.

| Rule | Verdict | Numbers |
|---|---|---|
| K1m-a | **fail** | (i) The three synthetic circuits give the known answers. (ii) The reduced labels are the same as the stored K1 labels in 4778 of 4778 pathways. (iii) The full-J labels agree in 4715 of 4778 (98.7 %, the limit is 99 %). 60 of the 63 differences are "calm B" in the reduced system and "calm A" with the full J |
| K1m-b | pass | 1230 pathways are "calm B" in both systems. 1203 have resolved path signs: 1201 incoherent, 2 coherent. One coherent pathway has an unstable part off its path (explained). The other is "unresolved" in step 5 (see the post-hoc check 1). No pathway is "unexplained" |
| K1m-1 | **incoherent paths dominate** | 1201 of 1203 (99.8 %). 27 "calm B" pathways (2.2 %) have unresolved path signs |
| K1m-2 | **incoherence is common, calm B is not** | 4299 coupled pathways are incoherent (91 % of the 4715 with labels that agree), and 27.9 % of them are "calm B". Of the 227 coherent pathways, 2 (0.9 %) are "calm B". 189 pathways are unresolved (4.0 %) |
| K1m-3 | descriptive | Of the 1230 "calm B" pathways: 1052 "reversal" (86 %) and 178 "dip" (14 %). 79 are "adapter" (6.4 %), and 63 of these are also "reversal". Of the 3485 "calm A" pathways, 182 are "adapter" (5.2 %) |
| K1m-4 | **fail** | 1277 of 1364 (93.6 %, the limit is 95 %) |

**Sensitivity (step 8).** With the edges below 10⁻¹⁰ max |J| dropped, 1184 of the 1201 incoherent "calm B" pathways
(98.6 %) stay incoherent.

**The models.** 53 models have pathways with "calm B" in both systems. The 14 models with the most such pathways are
all models of metabolism: glycolysis and the pentose phosphate pathway (Messiha 2013 with 339 pathways, Kerkhoven 2013,
Teusink 2000, Pritchard 2002, Conant 2007), red blood cell metabolism (Holzhütter 2004), central carbon metabolism with
AKT (Mosca 2012), glutathione (Reed 2008), the Calvin cycle (Arnold 2011) and carbohydrate rerouting (Ralser 2007).
Together they hold 1013 of the 1230 pathways (82 %). The first signalling models are Nair 2015 (cAMP/PKA, 17 and 11
pathways) and Kolodkin 2013 (cortisol, 12). The full table is `by_model` in the results file.

**Against the expectations.** K1m-a and K1m-4 fail. We expected them to pass. K1m-b passes, as expected. K1m-1,
K1m-2 and K1m-3 come out as expected. The pre-registered verdicts stay as they are.

### Post-hoc checks (2026-12-13, NOT pre-registered rules)

Code: `experiments/posthoc_k1m.py`. Output: `results/e51_k1m_posthoc.json`.

1. **The unresolved coherent pathway.** It is GLCo → GLCi (glucose transport) in BIOMD0000000177 (Conant 2007). The
   run skipped its off-path test because of a gap in the code: the test ran only when stage 1 of the path search was
   complete, and here stage 2 resolved the signs. The same test now: one path, and J off this path has a real
   eigenvalue of 0.32 (unstable alone). So it is "explained", as the other coherent pathway (GLCo → GLCi in
   BIOMD0000000172, Pritchard 2002, real eigenvalue 0.37). With this check, all 1203 resolved "calm B" pathways agree
   with the lemma.
2. **The 63 differences of K1m-a** are in 9 models, and 45 of them in two models:
   - BIOMD0000000574 (27) and 576 (18): the reduced K changes sign at the lowest end of the grid (x ≈ −4). The label
     hangs on the first grid points.
   - BIOMD0000000498 (8): the smaller sign is tiny, at most 2 × 10⁻⁴ of max |K|, and the two kernels differ by up
     to 3 %.
   - BIOMD0000000108 and 230 (4): the two kernels differ by 100 % of max |K|, so one of the two computations is not
     accurate there.
   - BIOMD0000000070 (2): the sign change is inside the grid (x ≈ −1). We did not look further.
   - BIOMD0000000513, 600 and 635 (one or two each): the reduced K changes sign only across skipped small points.
   So most differences come from weak or badly conditioned pathways, not from a real disagreement of the two forms.
3. **K1m-4 and the grid end.** The agreement grows with the ratio of the grid end to the spectral radius: 93.6 %
   (ratio ≥ 10, 1364 pathways), 94.0 % (≥ 100, 812), 94.1 % (≥ 300, 527) and 100 % (≥ 1000, 235). So the high-λ
   form needs λ far above the spectral radius in these models (their J is far from normal). A factor 10 was too small.

### What K1-m says

1. **Almost every "calm B" pathway of BioModels comes from incoherent paths** (99.8 %): two paths from the input to
   the output with opposite signs. In the language of the lemma, the slow path wins at steady state and the fast path
   wins at the start. 86 % of the pathways are a "reversal": the response starts in one direction and ends in the
   other.
2. **Negative feedback alone never makes "calm B"**, as the lemma says, and the data show no exception. The only
   coherent cases are two glucose transport pathways in yeast glycolysis, where the rest of glycolysis is unstable
   when the transport step is cut. Our reading: this is the known positive ATP loop of glycolysis (ATP is used at the
   start and made at the end).
3. **Incoherence is not enough.** 91 % of all pathways have incoherent paths, but only 28 % of these are "calm B".
   Most opposite paths are too weak to change the sign of K anywhere.
4. **Adaptation is not the mark of "calm B".** Pathways that adapt (a small steady-state gain) are as rare among
   "calm B" (6 %) as among "calm A" (5 %).
5. **Where the wasted bits live: metabolism.** 82 % of the "calm B" pathways are in 14 metabolic models with branched
   pathways and shared cofactors (ATP, NADPH, phosphate). Signalling models have few.

### Limits

- The signed graph comes from the numerical J of K1. A sign of a very small entry can be wrong. The sensitivity check
  changes 17 of 1201 incoherent pathways.
- 2.2 % of the "calm B" pathways have unresolved path signs (all in large metabolic models).
- "Incoherent" counts any two opposite paths, also weak ones and paths through a shared cofactor. It is the broad
  sense of an incoherent feed-forward loop, not the 3-node motif.
- The models are curated BioModels models. Their topology is the topology the authors wrote, not a measured network.
