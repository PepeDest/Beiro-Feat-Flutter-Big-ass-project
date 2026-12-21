# PEz: the 9 PEtab models with eigenvalues at 0

Written 2026-12-21, before the run on the 9 models. The user asked for this step on 2026-12-21, after the results of
`docs/PE.md`.

## Why

PE removed 9 of its 25 models with the stability rule of K1: all eigenvalues of A must have a real part below
−10⁻⁹ r. A check after the PE run (post hoc, in `docs/PE.md`) showed that these 9 models have no eigenvalue with a
positive real part. They have 1 to 59 eigenvalues at 0. Many species are at 0 at the steady state of the reference
condition, so some directions have no dynamics.

An eigenvalue at 0 does not touch every pathway. If the input of a pathway does not drive the directions at 0, or the
output does not see them, the kernel of the pathway decays and Theorem 4d applies to it. PEz keeps these pathways and
removes only the pathways that the directions at 0 touch ("integrators").

## Data

The same as PE: the PEtab benchmark collection at commit `49900951a5594a757ad5e651684c7f0a59272881`, the same
simulator, the same nominal point, the same reference condition.

The 9 models (status "unstable" in PE): `Alkan_SciSignal2018`, `Beer_MolBioSystems2014`, `Bruno_JExpBot2016`,
`Isensee_JCB2018`, `Lucarelli_CellSystems2018`, `Raia_CancerResearch2011`, `Raimundez_PCB2020`, `Schwen_PONE2014`,
`Smith_BMCSystBiol2013`. Their PE-t(a) status: 8 "pass", `Raia_CancerResearch2011` "not checked".

The models with status "no steady state" (3) or "negative" (2) in PE stay out. PEz does not touch them.

## Method

All steps of PE stay the same (`docs/PE.md`, Method 1 to 8), with the same seeds ([8501, the index in the list of PE]).
Only step 4 (the linear system) and step 5 (which pathways count) change:

1. **The steady state and A.** As in PE: a simulation to time 10⁷, then the solver, residual at most 10⁻⁹, no
   negative value below −10⁻⁹, A = QᵀJQ. PEz does not apply the stability rule of PE here.
2. **The centre.** The eigenvalues of A with |ev| ≤ 10⁻⁸ max|ev| form the centre (n₀ eigenvalues). If all
   eigenvalues are in the centre, the status is "all centre".
3. **The stability rule on the rest.** r_s = the geometric mean of |ev| outside the centre. All eigenvalues outside the
   centre must have a real part below −10⁻⁹ r_s. Else the status is "unstable".
4. **The split.** An ordered real Schur form puts the eigenvalues outside the centre first:
   A = U [[T₁₁, T₁₂], [0, T₂₂]] Uᵀ. A Sylvester equation T₁₁X − XT₂₂ = −T₁₂ removes the coupling. Then
   B₀ = (UᵀB) rows of the centre, C₀ = (CU)[:, rest] X + (CU)[:, centre].
5. **The integrator test.** A pathway (output i, input j) is an "integrator" if the centre adds to its transfer
   function: max over k = 0 … n₀−1 of |C₀ (T₂₂ / r_s)^k B₀|ᵢⱼ > 10⁻⁸ |Cᵢ| |Bⱼ|. An integrator pathway does not count:
   the code marks it as "not coupled".
6. **The label.** The K1 calm label of PE, on the grid λ = r_s · 10^x, x in [−4, 4], from the full system
   C(λI − A)⁻¹B. For a pathway that is not an integrator, this is the same function as C_s(λI − T₁₁)⁻¹B_s. The full
   system avoids the round-off of the Schur form (see "Code check").
7. **The samples.** As in PE. In each accepted sample the code computes steps 1 to 6 again. A sample is valid if it
   passes steps 1 to 3. A pathway counts in a sample if it is coupled and not an integrator in that sample.

If a model has no eigenvalue in the centre, PEz gives the same result as PE (checked in PEz-t(b)).

## Rules

| Rule | Question | Test |
|---|---|---|
| PEz-t (numbers) | Is the split right? | (a) A random system with 6 stable and 3 centre directions, turned by a random rotation. Input 0 does not drive the centre, the inputs 1 to 3 do. "pass" if n₀ = 3, input 0 is not an integrator and inputs 1 to 3 are, and the full K of input 0 equals the K of the stable part to 10⁻⁸ (relative). (b) The 6 models that PE kept: n₀ = 0 and the same labels at the nominal point as PE (coupled and calm B the same for every pathway) |
| PEz-1 (main) | Do the measured data force wasted bits in these 9 models? | The same as PE-1: in the models with PE-t(a) "pass" and at least 50 valid samples, the pathways "robust B" with q ≥ 10⁻³ at the nominal point ("robust and clear B"). Verdict "yes" if there is at least one, else "no". Each such pathway is reported |
| PEz-2 | How much does the label depend on the parameters? | The cross table of PE-2 for the 9 models. Descriptive |
| PEz-3 | How many pathways are integrators? | For each model: n₀ at the nominal point, the number of integrator pathways, the number of pathways that count. Descriptive |
| PEz-s | Do the two tolerances matter? | At the nominal point only: the labels with the centre tolerance 10⁻⁶ and 10⁻¹⁰ (integrator tolerance 10⁻⁸), and with the integrator tolerance 10⁻⁶ and 10⁻¹⁰ (centre tolerance 10⁻⁸). The number of pathways whose status (counts or not, B or A) changes. Descriptive |

`Raia_CancerResearch2011` ("not checked") gets the same tables, apart from the verdict.

**Expectations (written before the run).** PEz-t: "pass" (the test ran before this file, see "Code check"). PEz-3: in
models with many species at 0, most pathways are integrators or not coupled. PEz-1: no strong expectation. The 9
models are mostly at rest without stimulus, so many outputs sit at 0, and few pathways can change sign. A "yes" in one
or two models would not surprise us. A "no" also would not.

**What would count as a finding.** The same as in PE: a "robust and clear B" pathway in a model with "pass" means that
the measured data, not one parameter file, keep a sign change of K. A "yes" here adds models to the 3 models of PE.

## Limits

- The limits of PE stay (Gaussian samples with a filter, one condition, flux inputs, the noise parameters fixed).
- The tolerance 10⁻⁸ for the centre needs a gap between the centre and the rest. PEz-s shows how much it matters.
- An integrator pathway is not "calm A" or "calm B". PEz says nothing about it.
- The steady state of these models is at rest. The label is about small calm signals around rest, not around a
  stimulated state.

## Code check (2026-12-21, before this file was committed)

Script `experiments/e86_pez.py --test`, output `results/e86_pez_test.json`. Both parts "pass".

- (a) n₀ = 3, input 0 not an integrator, inputs 1 to 3 integrators for all 3 outputs, relative difference of K
  1.2 × 10⁻¹⁴.
- (b) All 6 models: n₀ = 0, the same coupled pathways and the same "calm B" labels as PE. The largest difference of q
  is 1.7 × 10⁻⁹ (Bachmann).

One problem came up in the check. A first version computed the label from the Schur blocks (T₁₁, B_s, C_s). In
`Bachmann_MSB2011` (condition number of A: 2 × 10¹²) this changed 37 labels of PE: pathways with max |K| near 10⁻⁸ of
the scale, where round-off sets the sign. None of them is one of the 2 "robust and clear B" pathways of Bachmann (their
q is 0.37). The version above uses the full system for the label, and then all 6 models agree with PE. This is a sign
that some labels of PE with very small K or very small q are round-off. The PE-1 rule asks for q ≥ 10⁻³, which keeps
these labels out of the verdict.
