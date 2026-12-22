# SG: the wiring diagram decides (a structural test for wasted bits)

Written 2026-12-19, before any code or check. Step 3 of the plan "a general test in place of a catalogue of systems".
The user chose this step on 2026-12-19, after the literature check of `docs/SR.md` showed that the step-response rule
is classical control theory.

## Why

`docs/SR.md` reads the answer from one curve. This file reads it from the wiring diagram alone: who activates whom,
who inhibits whom, with no rate constant. If the rule holds, one look at a network diagram says whether the network can
waste bits of a calm environment.

## Setting

A linear (or linearized) network ẋ = J x + b u, output y = x_o. J is the Jacobian at a stable steady state. Nodes are
the species. There is an edge v ← w (w ≠ v) if J_vw ≠ 0, with the sign of J_vw. Self-loops (the diagonal) are not
edges. The input enters the nodes e with b_e ≠ 0, with the sign of b_e. The transfer function is
K(s) = e_oᵀ (s I − J)⁻¹ b. "Calm A" means that K(σ) has one sign for all real σ > 0, and then the network uses every bit
of every calm signal (Corollary 4.1 of `docs/K.md`). "Calm B" means that K changes sign on (0, ∞).

- A **path** P is a simple directed path from an entry node e to the output o (no node twice). The path of length 0
  (e = o) counts. Its **sign** is sign(b_e) × the product of the signs of its edges.
- The **rest** of a path is the set of nodes not on it. J[rest] is the principal submatrix of J on these nodes.

## The results

**Lemma SG (path expansion, Coates 1959, the determinant form of Mason's gain formula).** For every s that is not an
eigenvalue of J:

  e_oᵀ adj(s I − J) b = Σ_P b_e w(P) det(s I − J[rest(P)]),

where w(P) is the product of the edge weights J_vw along P, and det of an empty matrix is 1. So
K(s) = Σ_P b_e w(P) det(s I − J[rest(P)]) / det(s I − J).

**Theorem SG1 (coherent paths, no waste).** Assume (i) all paths from the entry nodes to o have the same sign, (ii) at
least one path exists, and (iii) for every path, J[rest(P)] has no real eigenvalue in (0, ∞). Then K(σ) has one sign
for all σ > 0, so the network uses every bit of every calm signal, at every time scale, whatever the rate constants.

*Proof.* det(σI − M) is a monic polynomial in σ whose real roots are the real eigenvalues of M. If M has no real
eigenvalue in (0, ∞), the polynomial is positive at large σ and has no root on (0, ∞), so it is positive on (0, ∞).
By (iii) every det(σI − J[rest(P)]) is positive. J is stable (or has eigenvalue 0 from conserved sums, and no positive
real eigenvalue), so det(σI − J) > 0 on (0, ∞). By (i) and (ii) every term b_e w(P) of Lemma SG has the same sign and at
least one is not zero. So K(σ) has that sign on (0, ∞). ∎

**Corollary SG2 (what waste needs).** A network that wastes bits of some calm signal ("calm B") has either two paths of
opposite sign from the input to the output (an incoherent pair, as in the incoherent feed-forward loop), or a path whose
rest has a positive real eigenvalue (a part that is unstable on its own and is stabilized only through the path).

**Remarks.**
- **Feedback loops do not count.** A negative feedback loop is a cycle, not a path. It enters only through the
  determinants. So negative feedback alone (for example integral feedback, which gives perfect adaptation) cannot
  make a network waste bits of a calm signal, as long as condition (iii) holds. This fits S3E: E. coli
  chemotaxis has one input path and integral feedback, and its cells are "calm A".
- **Sign-balanced networks** (a monotone system: the nodes can be split in two groups so that every edge inside a
  group is positive and every edge between the groups is negative) have all paths of one sign. For them SG1 is the
  known positivity of monotone linear systems. SG1 also covers networks with negative feedback, which are not
  monotone.
- **Condition (iii)** holds when every node has its own decay and no part of the network is self-exciting without
  the path. It is a condition on subnetworks, and it must be checked.

## What is new and what is not (literature check of 2026-12-19, to be extended)

- Lemma SG is classical (Coates 1959, Mason 1953, and the graph theory of determinants, for example Maybee,
  Olesky, van den Driessche and Wiener 1989).
- At s = 0 the same sum gives the sign of a steady-state response to a "press" perturbation. Ecology studies when
  that sign is fixed by the structure ("loop analysis", Levins 1974, and its "sign determinacy", Dambacher, Li and
  Rossignol 2002). SG1 is the same argument at every s > 0. The extra condition (iii) makes the sign hold for all s,
  not only at s = 0.
- Graph-theoretic results on the zeros of networks exist for diffusive networks with nonnegative links
  (Koorehdavoudi, Roy, Abad Torres and Xue, CDC 2017, "Interactions among control channels in dynamical networks", and
  Koorehdavoudi and Roy, "Graph-theoretic analyses of MIMO channels in diffusive networks"). They do not treat signed
  links.
- We did not find SG1 for signed networks with feedback, nor its reading for information. A deeper search is part of
  the report of this step.

## Rules

| Rule | Question | Verdict |
|---|---|---|
| SG-t (numbers) | Are Lemma SG and SG1 right in numbers? | (a) 1000 random signed networks (4 to 12 nodes, edge probability 0.15 to 0.5, weights of both signs, diagonal −0.5 to −3, random entry vector with 1 to 3 entries, random output), only those with J stable: Lemma SG at 5 random s in (0.01, 100), relative error below 10⁻⁹. (b) 2000 random networks of the same kind built to satisfy (i) to (iii): K(σ) on 2001 log-spaced σ in [10⁻⁴, 10⁴] has one sign. "pass" if (a) and (b) hold in all cases. (c) Descriptive: among 2000 random stable networks with an incoherent pair, the fraction with a sign change of K on the grid |
| SG-1 (main, on data) | Does SG1 hold on the curated BioModels models of K1? | Family I of K1 (4778 signal pathways in 87 models, the K1 labels from `cluster_out_k/k1/`). For each model, J and the raw input columns come from `load_model` of `experiments/e42_k1_biomodels.py` (the same steady state and the same Jacobian as K1). Edge if |J_vw| > 10⁻⁹ max|J|. Entry node if |b_e| > 10⁻⁹ max|b|. A model is skipped if the input column is not in the range of the stoichiometry (relative residual above 10⁻⁶, as `fam1_proj_residual` of K1). Each pathway gets a class: "coherent" ((i) to (iii) hold), "coherent, rest unstable" ((i), (ii) hold, (iii) fails for some path: a real eigenvalue above 10⁻⁹ r, with r the geometric mean of |eig| of K1, and imaginary part at most 10⁻⁹ r), "incoherent" (two paths of opposite sign), "no path", or "undecided" (more than 20 000 paths, or more than 2000 rest matrices to check, or more than 30 s). The verdict: "agree" if no "coherent" pathway has the K1 label "calm B". Else the number of violations, each reported |
| SG-2 | How much does the wiring decide? | Family I: the counts of the five classes, and the K1 labels in each class. In particular: the fraction of pathways that the wiring certifies ("coherent"), and the fraction "calm B" among "incoherent" pathways. Descriptive |
| SG-3 | The same for flux inputs | Family II of K1: a random sample of 5000 pathways (seed 20261222, pathways drawn uniformly from all 459 800). The same classes and verdict as SG-1 and SG-2 |

**Expectations (written before the code).** SG-t passes. SG-1: "agree", unless the threshold of the edges drops a real
small edge (then a violation, which a lower threshold must remove). SG-2: "coherent" in 20 % to 60 % of family I.
"calm B" in 30 % to 60 % of "incoherent" pathways. "Coherent, rest unstable" is rare (below 2 %).

**What would count as a finding.** SG-1 is a theorem, so "agree" checks the code and the Jacobians, not the theorem. The
finding is SG-2: how often a diagram with no rate constants is enough to certify that a curated biological network
uses every bit, and how often an incoherent pair actually wastes bits.

## Limits

- Linear: the result holds for the linearization at one steady state.
- Calm signals only. Signals with an oscillation need the full test of `docs/K.md`.
- The diagram must be complete. A missing edge (a small rate that the threshold drops, or an interaction that the
  model leaves out) can hide an incoherent pair.
- Condition (iii) needs eigenvalues of subnetworks, so it needs the signs of the self-loops and of the cycles, not only
  of the paths. In a network with decay on every node and no positive cycle, it holds.

## Results of SG-t (2026-12-19)

Script `experiments/e84_sg_wiring.py --theorem`, output `results/e84_sg_theorem.json` (5 min).

| Part | Result | Verdict |
|---|---|---|
| (a) Lemma SG | largest relative error 1.0 | **fail** |
| (b) SG1 | 2000 coherent networks (from 3696 tries), K(σ) has one sign in all 2000 | pass |
| (c) incoherent networks | 438 of 2000 (21.9 %) have a sign change of K on the grid | descriptive |

**SG-t: fail**, by the letter of part (a). Post hoc (not a rule, `--theorem-posthoc`, output
`results/e84_sg_theorem_posthoc.json`): the same 1000 networks, split. 150 networks have no path from an entry node to
the output. There K ≡ 0 and the path sum is exactly 0, but the left side is a round-off of about 10⁻¹⁵, so the relative
error is 1. Relative to |b| |det(sI − J)| that error is at most 1.5 × 10⁻¹⁶. In the 850 networks with a path, the
largest relative error is 1.8 × 10⁻¹². So Lemma SG holds in numbers, and the rule failed because a relative error has
no meaning when both sides are 0. The verdict stays "fail".

Part (c) shows that an incoherent pair is far from enough: in these random networks only about one in five incoherent
networks wastes bits of some calm signal.

## Change of the run plan for SG-1 and SG-3 (2026-12-20, before any result is read)

**Why.** The first run (started 2026-12-19 at 22:48, 3 workers, time limit 30 s for each pathway) finished 66 of 240
model jobs in 2 h 45 min. Then for 1 h 30 min no job finished. The large models have many pathways, and each pathway can
use the full 30 s. One model (BIOMD0000000595, 212 species, 2977 sampled pathways of family II) needs about 25 h
alone. I stopped the run on 2026-12-20 at 01:40. Up to that time I saw only the counts of the five classes in the log.
I did not compare the classes with the K1 labels, and I did not look for violations.

**The new plan, in two stages.**
1. Stage 1, on the home PC. The 66 finished model jobs stay as they are (limit 30 s). The other 174 jobs run with a time
   limit of 3 s for each pathway, in chunks of at most 100 pathways. All other limits stay the same (20 000 paths,
   2000 rest matrices). Each pathway that is "undecided" only because of the time limit gets the mark "time". For each
   model with such a pathway, stage 1 saves J, the input columns and r (the same numbers that the classes use).
2. Stage 2, on the cluster. Each pathway with the mark "time" runs again from the saved matrices with the
   pre-registered limit of 30 s. Its stage-2 class replaces the stage-1 class.

**Why this does not change the result.** The class of a pathway does not depend on the time limit, except through the
class "undecided". The program walks the paths in a fixed order (the same graph gives the same order in networkx), and
it stops at the first incoherent pair, or at the limits of 20 000 paths or 2000 rest matrices, or at the time limit. A
pathway that gets "coherent", "coherent, rest unstable", "incoherent" or "no path" within 3 s gets the same class with
30 s. A pathway that hits the path or rest limit is "undecided" with any time limit. So after stage 2 each pathway has
the class of the pre-registered rule. Two small differences remain, and the results will report them: (a) 30 s on the
cluster is not the same amount of work as 30 s on the home PC, so a few pathways near the limit can change between
"undecided" and a decided class. (b) Stage 2 uses the saved matrices, so the Jacobian is the same, but numpy on the
cluster can give eigenvalues with different round-off. Only a real eigenvalue within round-off of 10⁻⁹ r can change.

**If stage 2 does not run.** Then the pathways with the mark "time" stay "undecided", and the results say so. This can
only lower the fraction "coherent". It cannot make a violation.

## Error in the time limit, and a new run of all pathways (2026-12-20, before any result is read)

**The error.** The code checked the time limit only between two paths. But `networkx.all_simple_paths` can search for
hours before it finds the next path. So the limit did not work: in the first run some pathways used much more than 30 s,
and in stage 1 one chunk of 100 pathways of BIOMD0000000510 used 6 h 15 min with a limit of 3 s. I stopped stage 1 on
2026-12-20 at 13:55, after 3 chunks.

**The fix.** The code now has its own search of the simple paths (`simple_paths`). It gives the paths in the same order as
networkx (checked on 3000 random graphs: 0 differences in the list or the order), and it checks the time limit inside the
search. With the fix, the 152 pathways of BIOMD0000000510 need 45 s with the limit of 3 s.

**What changes in the plan.** The results of the first run (66 model jobs) and of the 3 stage-1 chunks do not follow the
rule, because some pathways got a class after more than 30 s. So none of them count. Stage 1 runs again on all
pathways (4778 of family I and the 5000 sampled pathways of family II) with the fixed code and the limit of 3 s. Stage 2
stays as written above. The old files are kept in `cluster_out_k/sg_run1/` (not in git). A comparison with the new
classes can only be a post hoc check.

## Stage 1 run log (2026-12-20)

Stage 1 ran from 13:56 to 14:26 (3 workers, `results/e84_sg_stage1.log`, interim output `results/e84_sg_data.json`).
182 models loaded (the slowest, BIOMD0000000595, in 191 s). One family I model is skipped (input not in the range).

| | Family I | Family II |
|---|---|---|
| models, pathways | 86, 4730 | 153, 5000 |
| coherent (of these calm B) | 271 (4) | 178 (4) |
| coherent, rest unstable (calm B) | 2 (2) | 7 (1) |
| incoherent (calm B) | 4081 (1150) | 1083 (235) |
| no path (calm B) | 190 (89) | 1307 (996) |
| undecided: time, for stage 2 | 186 | 558 |
| undecided: paths / rests | 0 / 0 | 1863 / 4 |

Stage 2 can change only the 744 pathways with the mark "time". After stage 1 there were 4 violations in family I (all
in BIOMD0000000602) and 4 in family II (all in BIOMD0000000574). (Correction, 2026-12-20: this section first said that
these counts were final. That was wrong, because stage 2 can move a pathway from "undecided" to "coherent". Stage 2
added 1 violation in family II. The final counts are in the results below.)

Bundle for the cluster: `python cluster/make_bundle.py --sg` gives `cluster_bundle_sg_20261220.zip` (90 tasks, 744
pathways, 21 models, sha256 2e5d160ab88d852fe2702d807f0c8b2bc7b289f44c44de2092c8c610deee576e). Instructions in
`cluster/LEGGIMI_SG.md`. A test of one task from the extracted zip passed.

**Post hoc (not a rule), first look.** "No path" with the label "calm B" must not happen if the diagram is complete,
because then K ≡ 0. For three such pathways of BIOMD0000000070, K computed from the same J and b is not 0 (about 10⁻⁴).
So the edge threshold (10⁻⁹ max|J|) drops edges that carry signal in stiff models. This was the risk named in the
expectations. The same can explain the violations. A check with threshold 0 comes after stage 2, as a post hoc check.

## Results of SG-1, SG-2 and SG-3 (2026-12-20)

Stage 2 ran on the home PC (user decision), not on the cluster: 90 tasks, 744 pathways, limit 30 s, 3 workers, from
15:16 to 16:25 (`results/e84_sg_stage2.log`). All 744 pathways got their stage-2 class. Output of both stages:
`results/e84_sg_data.json`.

| Class | Family I: n (calm B) | Family II: n (calm B) |
|---|---|---|
| coherent | 271 (4) | 197 (5) |
| coherent, rest unstable | 2 (2) | 7 (1) |
| incoherent | 4203 (1178) | 1132 (241) |
| no path | 190 (89) | 1307 (996) |
| undecided | 64 (9), all for time | 2357 (802): 2129 paths, 4 rests, 224 time |
| total | 4730 pathways, 86 models | 5000 pathways, 153 models |

| Rule | Result | Verdict |
|---|---|---|
| SG-1 | 4 "coherent" pathways have the label "calm B", all in BIOMD0000000602 (r = 3.2 × 10⁶) | **4 violations** |
| SG-2 | certified ("coherent") 5.7 %. "calm B" among "incoherent" 28.0 %. "coherent, rest unstable" 0.04 % | descriptive |
| SG-3 | 5 violations, all in BIOMD0000000574 (r = 8.6 × 10⁴). Certified 3.9 %. "calm B" among "incoherent" 21.3 % | **5 violations** |

Against the expectations: SG-1 and SG-3 are not "agree". The certified fraction (5.7 % and 3.9 %) is far below the
expected 20 % to 60 %. "calm B" among "incoherent" (28.0 % and 21.3 %) is a little below the expected 30 % to 60 %.
"coherent, rest unstable" is rare, as expected.

**Post hoc checks (not rules).** Script `experiments/e84_sg_posthoc.py`, output `results/e84_sg_posthoc.json`.

1. *The violations.* With edge threshold 0 (an edge for each J_vw ≠ 0), all 9 violating pathways become "incoherent".
   So each violation comes from an edge below 10⁻⁹ max|J| that carries a path of the other sign. Both models are very
   stiff. This is the risk named in the expectations. The signals are also very small: max|K| on the grid is between
   5 × 10⁻¹⁵ and 1.2 × 10⁻⁷. On the grid of SG-t, 7 of the 9 show no sign change of K at all. So the K1 label "calm B"
   of these pathways can be a round-off effect. I did not check the K1 labels further.
2. *Threshold 0 on all "coherent" and "no path" pathways* (limit 3 s). Family I: 223 pathways are "coherent" with
   threshold 0, and none of them has the label "calm B". Family II: 55, and none has the label "calm B". So with the
   complete diagram, SG1 agrees with K1 in all pathways it certifies. But the certified fraction drops to 4.7 % (family
   I) and 1.1 % (family II). Most "no path" pathways (170 of 190 and 1122 of 1307) become "incoherent".
3. *K1 labels where K ≡ 0.* 3 pathways have no path even with threshold 0 (so K ≡ 0 exactly), but K1 gives them the
   label "calm B". These labels come from round-off in K1. They do not change the SG verdicts.

4. *The labels with the noise floor of K1n (2026-12-23).* SG uses the first labels of K1. Script
   `experiments/e84_sg_labels_posthoc.py`, output `results/e84_sg_labels_posthoc.json`: the same classes with the labels
   of K1n (F = 10). The three pathways of check 3 (one in family I, two in family II) are then not "calm B". The 9
   violations stay "calm B", which fits check 1 (with threshold 0 they are "incoherent"). "calm B" among the resolved
   "incoherent" pathways: 28.0 % (1172 of 4185) in family I and 19.4 % (215 of 1109) in family II.

**What this means.** The theorem holds in the data when the diagram is complete (post hoc check 2). But the wiring
alone certifies few curated pathways: about 5 % of family I and 1 % to 4 % of family II. Most pathways have an
incoherent pair, and only about one in four of those wastes bits of some calm signal. So the sign diagram is a correct
but weak test: in these models, to decide most pathways it is necessary to know the rates, as the full test of
`docs/K.md` does. A relative edge threshold is not safe in stiff models: a test from the diagram must use the exact
zero pattern of J.
