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
