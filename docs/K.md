# Niche K: wasted bits in open data (rules, fixed before the runs)

Written 2026-12-10. Roadmap: `docs/ROADMAP_K.md`. This file holds the theory, the rules and the expectations of
steps K1 and K5. A commit puts it in git before any run of `e41` or `e42`. A check that we add after we see the data
gets the label "post hoc".

## Why

Theorem 2 of `docs/E2.md` (Theorem 1 of paper E) says: for a completely monotone signal and a kernel with K̂ > 0, the
only causal garbling that keeps the viability is H ≡ 1. It gives a sufficient condition. K needs a condition that is
also necessary, so that a model can fall on the "wasted bits" side. Theorem 4 below gives it. K1 applies it to the
curated models of BioModels. K5 applies it to the linear systems of niche J (J1) and to the chemical networks of J3.

## Theorem 4 (when a causal garbling can keep the viability)

**Setting.** h is the impulse response of a real, causal garbling with |H(iω)| ≤ 1, and Ĥ(s) is its Laplace
transform (analytic and bounded by 1 in Re s > 0). The viability is linear in H and reads H at a finite set of points
of the open right half plane:

  V(H) − V(1) = Re Σ_j b_j (Ĥ(s_j) − 1),

where the set {(s_j, b_j)} is closed under complex conjugation. Write

  Φ(t) = Re Σ_j b_j s_j / (s_j² + t²)  for t ∈ [0, ∞),    Ψ = Re Σ_j b_j s_j.

**Claim.**
(a) If Φ(t) > 0 for all t ∈ [0, ∞) and Ψ > 0, then V(H) ≥ V(1) gives H ≡ 1. Every bit counts.
(b) If Φ(t₀) < 0 for some t₀, or Ψ < 0, then there is a causal garbling with |H(iω)| < 1 at all frequencies and
V(H) > V(1). The channel then carries bits that the viability does not need ("wasted bits").

**Proof.**
1. Put g = 1 − Ĥ. Then Re g ≥ 0 in Re s > 0 (because |Ĥ| ≤ 1), and g is real on the real axis (h is real). So g is a
   positive-real function. V(H) − V(1) = −L(g), with L(g) = Re Σ_j b_j g(s_j).
2. A positive-real function has the representation g(s) = c s + ∫_{[0,∞)} 2s / (s² + t²) ρ(dt), with c ≥ 0 and ρ a
   positive measure with ∫ ρ(dt) / (1 + t²) < ∞ (Herglotz–Nevanlinna, written for the right half plane and for real
   symmetry). The set is finite, so the sum and the integral change order.
3. Thus L(g) = c Ψ + 2 ∫ Φ(t) ρ(dt). Under (a), L(g) > 0 unless c = 0 and ρ = 0, that is g ≡ 0. V(H) ≥ V(1) needs
   L(g) ≤ 0. So g ≡ 0 and H ≡ 1.
4. Under (b) with Φ(t₀) < 0, take g₀(s) = s / (s² + t₀²) and, for ε > 0,
   H_ε(s) = (1 − ε g₀) / (1 + ε g₀) = (s² − ε s + t₀²) / (s² + ε s + t₀²).
   Its poles have real part −ε/2 (for ε < 2t₀; for ε ≥ 2t₀ they are real and negative), so it is causal and stable. |H_ε(iω)| = 1 (an all-pass filter). Then
   V(H_ε) − V(1) = −2ε Φ(t₀) + O(ε²) > 0 for a small ε. For Ψ < 0 use g₀(s) = s, H_ε = (1 − ε s) / (1 + ε s).
5. V is continuous in H. So (1 − η) H_ε, with a small η > 0, still has V > V(1), and its modulus is 1 − η < 1 at all
   frequencies. ∎

**What the witness means.** The all-pass H_ε changes only the timing of the signal, not its content. If a pure change
of timing raises the viability, the system reads the signal at the wrong time. Then a small loss of content does not
lower the viability below V(1).

**The cases (a) and (b) leave a gap.** If the smallest value of Φ, or Ψ, is exactly 0, the first order does not
decide. The runs give this case its own label ("boundary") with a tolerance.

**Check of Theorem 2.** For a completely monotone signal, s_j = λ_j real and b_j = K̂(λ_j) μ_j. With K̂ > 0, every
term of Φ and Ψ is positive. So Theorem 2 of `docs/E2.md` is a special case of (a).

**Addendum (2026-12-11, after the runs of K1 and K5).** The full proof is now in `docs/proofs_k/PROOFS.md`, with a
check script (`docs/proofs_k/check_theorem4.py`, 11 checks, all pass). It closes the gap above: a bounded
positive-real function has no point masses in its representation, so (a) also holds when Φ ≥ 0 has zeros, if Φ is
not identically 0 (statement (a′)). If Φ ≡ 0, the viability does not depend on H. In Corollary 4.2 the equality
|φ| = π/2 − θ is thus "every bit counts". The rules and the verdicts of K1 and K5 do not change. The check C6 also
confirms the residue formula of Corollary 4.3 against an exact Lyapunov solve, to 6 × 10⁻¹⁴ of Var(target). No expert
has checked the proof yet.

### Corollary 4.1 (a calm world: completely monotone signals)
Take V(H) = Cov((k ∗ h ∗ s)(t), s(t)) as in E. There is a completely monotone signal for which the pathway k carries
wasted bits if and only if K̂(λ) changes sign on (0, ∞). Proof: if K̂ has no change of sign, multiply by −1 if needed
and use Theorem 2. If K̂ changes sign between λ₁ and λ₂, take μ with two point masses c₁ at λ₁ and c₂ at λ₂. With
K̂(λ₁) > 0 > K̂(λ₂), a choice of weights gives V(1) > 0 and Ψ < 0 (or Φ(0) < 0). Then use (b).

A change of sign of K̂ on (0, ∞) is a real zero of the transfer function in the right half plane (a real
non-minimum-phase zero).

### Corollary 4.2 (one oscillating mode)
Take the signal autocovariance C_s(τ) = σ² e^{−λ|τ|} cos(Ωτ). Then V(H) = σ² Re[K̂(z) Ĥ(z)] with z = λ + iΩ. Put
θ = arctan(Ω/λ), and let φ be the phase of K̂(z), with the sign of K̂ chosen so that V(1) > 0, that is |φ| < π/2.
The numerator of Φ is linear in t², so its sign is extreme at t = 0 and at t → ∞. Thus every bit counts if and only if

  |φ| < π/2 − θ.

In words: the phase lag of the pathway at the complex rate z, plus the angle of the oscillation, must stay below 90°.
For a fixed λ, the smallest Ω where the condition fails is the **timing margin** Ω*(λ). A larger margin means that
the pathway uses all its bits in faster oscillating worlds.

### Corollary 4.3 (the linear systems of niche J)
In J1 and J3, the viability is −Var(target), and the garbling acts on the channel from h to the sensor, with the noise
that keeps the law of the channel input. Var(target) is linear in Δ = H − 1 (`docs/J.md`, J1). The frequency integral
closes in the right half plane, and the residues give (a derivation check on 6 systems found and fixed a factor 2,
see below)

  V(H) − V(1) = Σ_j r_j (Ĥ(s_j) − 1),

with s_j ∈ {λ_h} ∪ eig(B_XX): the rate of the environment and the relaxation rates of the agent. Here
F(s) = 4 D_hh / (λ_h² − s²) · u_T(s) · ṽ_T(s), u_T(s) = e_Tᵀ (s I + B_XX)⁻¹ b_s, ṽ_T(s) = e_Tᵀ (B_XX − s I)⁻¹ b_p, and
r_j = Res(F, s_j). (b_s is the channel input and b_p the direct push of h, as in `semcontrols.usedflow`.) This
assumes simple poles. A system with a repeated pole gets the label "degenerate" and stays out of the counts.

## K5. The theorem for niche J

| Rule | Question | Verdict |
|---|---|---|
| K5a | Is the residue formula right? | For each helpful J1 system: 3 random first-order filters p/(1 + sθ) and 3 random all-pass filters H_ε (p, θ, t₀, ε drawn as in `e41`). "pass" if the residue value of Var(target) and the frequency grid value of `semcontrols.usedflow._Spec` agree within 10⁻⁴ × Var(target) in all of them (the frequency grid of J has a relative error of about 10⁻⁵) |
| K5b | Does (a) give H* = 1 in J1? | "pass" if every helpful J1 system of case (a) has p_C = 1 and θ_C = 0 in `results/e33_j1_used_flow.json` |
| K5c | Is the witness of (b) feasible? | For each helpful J1 system of case (b): the best H_ε over ε/t₀ ∈ {0.01, 0.03, 0.1, 0.3, 1, 3} (for t₀ = ∞: the same numbers divided by max |s_j|. For t₀ = 0: the same numbers times min |s_j|), times (1 − η) with the largest η ∈ {10⁻¹, 10⁻², …, 10⁻⁶} that keeps Var(target) ≤ Var(target at H = 1) on the grid of `_Spec`. "pass" if a feasible witness exists in at least 99 % of these systems |
| K5d | How much of the 99 % with H* = 1 comes from (a)? | Descriptive: the counts of (a), (b), boundary and degenerate among the 1388 helpful J1 systems, and among the 1376 with H* = 1 |
| K5e | Does the first-order search of J miss better filters? | Descriptive: in case (b), the fraction of systems where the witness of K5c has a smaller learning rate than the first-order optimum of e33 (then U_C of e33 is an upper bound, not the minimum) |
| K5f | The same in J3 | The chemical networks of J3 (`e35_j3_crn.py`, k = 0 … 999 999). Descriptive: the counts of (a), (b), boundary and degenerate among the networks with ok, helpful and a nonzero channel. "pass" for the consequence of the theorem if every network of case (a) has p = 1 and θ = 0 in the j3n results |

Tolerance for the labels. Put S = max |s_j| and Φ̃(t) = Φ(t) (t² + S²) / S. Φ̃ has the sign of Φ and the limit Ψ / S
at t → ∞. The run takes the minimum m of Φ̃ over t = 0, a log grid of 4001 points over [10⁻⁴, 10⁴] × S (with a
bounded scalar refinement around the best grid point) and t = ∞. Label (a) if m > 10⁻⁹ · Σ_j |r_j|, label (b) if
m < −10⁻⁹ · Σ_j |r_j|, otherwise "boundary". "degenerate" if two s_j
are closer than 10⁻⁷ × max |s_j|.

**Derivation check (2026-12-10, smoke test, not a rule).** On 6 J1 systems the first version of the residues was
exactly half of the grid value (ratio 1.99998). The weights of the grid count both signs of ω. The factor 4 above is
the corrected value. After the fix, the largest relative difference on the 6 systems was 4 × 10⁻⁵.

**Expectations.** K5a "pass". K5b "pass" (it is a theorem, so a failure means a bug or a grid error). K5c "pass".
K5d: no firm expectation. Our guess: case (a) for all 400 systems of family H and for most of family R. K5e: no firm
expectation. K5f: "pass" for the consequence, the counts are descriptive.

**Where it runs.** K5a to K5e: this PC or the cluster, job `k5j1`, a few core-hours at most. K5f: the cluster, job
`k5j3` (one steady state and one eigenvalue problem for each of 10⁶ networks).

### Results of K5 (run of 2026-12-10)
The run used 4 cores of one PC: 3124 tasks of K1 and K5 in 2.35 h, 0 errors. The verdicts come from
`python experiments/e41_k5_criterion.py --analyze cluster_out_k --j3n cluster_out_j/j3n`, and the file
`results/e41_k5_criterion.json` holds them.

| Rule | Verdict | Numbers |
|---|---|---|
| K5a | **fail** | Largest error 6.45 × 10⁻⁴ of Var(target), threshold 10⁻⁴. Of the 1388 helpful systems (each value is the largest of its 6 filters), 24 are above 10⁻⁴ and 370 are above 10⁻⁵. The median is 3.2 × 10⁻⁶ |
| K5b | pass | 1367 systems in case (a). All have H* = 1 in e33 |
| K5c | pass | 21 of 21 systems in case (b) have a feasible witness |
| K5d | — | Helpful systems: 1367 (a), 21 (b), 0 boundary, 0 degenerate. Family H: 400 of 400 in (a). Family R: 967 (a), 21 (b). Of the 1376 systems with H* = 1: 1367 (a), 9 (b) |
| K5e | — | In 10 of the 21 systems of case (b), the witness has a smaller learning rate than the e33 optimum. There, U_C of e33 is an upper bound |
| K5f | **fail** (for the consequence) | 428 574 networks enter: 397 607 (a), 30 876 (b), 73 boundary, 18 degenerate. 104 networks of case (a) (0.026 %) do not have p = 1 and θ = 0 in the j3n results |

**Post-hoc check of K5a (not a rule).** For the 3 systems with the largest error (R1391, R1068, R97), we compared the
grid of `_Spec` with a grid 10 times finer (280 000 points over [10⁻⁸, 10¹⁰]). The error went from 6.5 × 10⁻⁴ to
6.4 × 10⁻⁶ (R1068: 5.6 × 10⁻⁴ to 5.6 × 10⁻⁶, R97: 4.3 × 10⁻⁴ to 4.3 × 10⁻⁶). Script: `experiments/posthoc_k5a.py`. Thus the residue formula is right, and the frequency grid of J sets the error. The threshold 10⁻⁴ was too
tight for this grid in these systems.

**Post-hoc check of K5f (not a rule).** In 94 of the 104 networks, the j3n optimum has p = 1 and a small θ (median
2.5 × 10⁻³, near the low end of the θ grid of J3). Over all 104 networks, the gain of the j3n optimum over H = 1 is small:
median 0.25 % of the learning rate, below 1 % in 77 networks. In 12 networks the gain is above 10 %. 10 networks have
p < 1, the smallest p is 0.011.

**Cause of the K5f failures (post hoc, 2026-12-10, not a rule).** For each of the 104 networks we took the (p, θ) of
the j3n optimum and computed the change of Var(target) with the exact residue formula, with the grid of `used_flow`,
and with a grid 10 times finer. The networks fall in two groups.
- 101 networks: the exact change is positive, so Var(target) goes up and the filter does not keep the viability, as
  Theorem 4 (a) says. But the change is very small: at most 1.18 × 10⁻¹² (median 0.93 × 10⁻¹²), and at most
  1.05 × 10⁻⁶ of Var(target). The feasibility test of `used_flow` accepts a filter if Var(target) goes up by at most
  10⁻¹² (1 + Var(target)), an absolute tolerance. The optimizer of J3 uses this small margin to lower the learning
  rate. (In 2 of the 101 the change is above the tolerance by a relative 6 × 10⁻⁸ and 3 × 10⁻⁶: rounding at the
  boundary of the test.) In 9 of them the gain is above 10 %: there a strong filter changes Var(target) by less than
  the tolerance. The grid of `used_flow` agrees with the exact value, so the grid is not the cause.
- 3 networks (k = 39022, 109846, 255597, the ones with p = 0.10, 0.077 and 0.011): the target does not depend on the
  channel at all. All Markov parameters e_T (−B_XX)ʲ b_s are exactly 0, so all r_j are 0 and Var(target) does not
  depend on H. The computed r_j are rounding noise (Σ|r_j| between 2 × 10⁻¹⁹ and 2 × 10⁻¹⁶, against Var(target) of
  about 10⁻³). The label tolerance 10⁻⁹ Σ|r_j| is relative, so it cannot see r ≡ 0, and the noise gives label (a).
  Their "helpful" flag in j3n is grid noise too. Theorem 4 does not apply to them (Φ ≡ 0).

Thus K5f fails because of the tolerance of `used_flow` (101 networks) and because of a label rule that cannot see
r ≡ 0 (3 networks), not because of the theorem. The verdict stays "fail". A side note for paper J: in the 101 networks
(0.024 % of the 428 574 networks that enter K5f; 104 is 0.026 % of the 397 607 networks in case (a)), U_C of J3 is too
small. Script: `experiments/posthoc_k5f.py`,
output: `results/e41_k5f_posthoc.json`.

**After the fix of the tolerance (2026-12-11, step J3-tol of `docs/J.md`).** With the relative tolerance, 99 of the
104 networks have H* = 1. 4 have a coupling below 10⁻¹² Var(target), so every H is feasible up to rounding. The last
one (k = 264497) has p = 1 and θ = 0.0025, a filter very near H = 1. The pre-registered verdict of K5f stays "fail".

**Exact labels without the t-grid (post hoc, 2026-12-11, not a rule).** Φ(t) is a rational function of t², and its
sign on [0, ∞) is the sign of a polynomial A(t²). `experiments/posthoc_k5_exact.py` finds the roots of A with 60 digits
(mpmath) and labels each system again. Output: `results/e41_k5_exact_labels.json`.
- J1: 1388 of 1388 helpful systems get the same label as the grid (1367 (a), 21 (b)).
- J3, a random sample of 2000 networks of label (a) and 2000 of label (b): all agree with the grid.
- J3, the 73 helpful networks with the label "boundary": all 73 are exactly (a) (Φ ≥ 0 with a zero, case (a′) of
  `docs/proofs_k/PROOFS.md`), and all 73 have H* = 1 in j3n, as the theorem says.
- J3, the 104 networks of the K5f failure: 100 are exactly (a). In 4 the residues are below 10⁻¹² of Var(target): the 3
  networks with r ≡ 0 above, and k = 808765, where the coupling is not exactly 0 but very weak
  (Σ|r_j| = 6.7 × 10⁻¹³ Var(target)). Without the rule for rounding noise, these 4 are (a) too.
Thus the grid of the labels missed no case, and the K5f failure comes from the tolerance of `used_flow`, as above.

The numbers of the first look at the K1 failures in the K1 results below come from `experiments/posthoc_k1.py`.

## K1. The sieve of BioModels

### Data
- The manually curated models of BioModels (biomodels.org), one fixed version of each model. The list
  `cluster/data/biomodels_curated_manifest.tsv` holds, for each model, the id, the version, the name of the main SBML
  file, its size and its SHA-256. The SHA-256 values come from BioModels (the field `sha256sum` of its API).
- The list has 1075 models (21 curated entries are out: their main file is not SBML but a COMBINE archive, ONNX,
  MATLAB or another format, see
  `cluster/data/biomodels_curated_manifest_excluded.tsv`). The list was built on 2026-12-10 by
  `cluster/make_biomodels_manifest.py`. SHA-256 of the list:
  `46b52036c6b8765abfbca6c2fe1c0f68cc28c1fcc9c1dfbada6097959d102a22`
- `cluster/fetch_biomodels.py` checks the SHA-256 of the list, downloads each file from
  `https://biomodels.org/model/download/<id>.<version>?filename=<file>`, checks its size and SHA-256, and stops with
  an error if one check fails. A version of a BioModels entry does not change, so the data is fixed.
- **Change of 2026-12-10 (before any run of K1).** The first version of these rules used release 31 of 2017 (640
  curated models, one archive). EBI gives no checksum for that archive: the SHA-256 in the first version was our own
  value. The current database gives an official SHA-256 for each file and has more models. No run of K1 used the old
  data.
- The SHA-256 protects against a broken or changed download. It does not protect against a change on the server of
  BioModels. A copy of the data on Zenodo, with a DOI, is a separate step.

### Software
libroadrunner 2.12.0 (PyPI wheel; the SHA-256 of the Windows wheel is
`a190fa6e3d48aa8d0b859083c2ed6323911681c1dca83f40828e9351825985fa`, the same as on PyPI).

### Which models (fixed before the run)
A model enters if all of these hold:
1. It loads in libroadrunner 2.12.0, it has no events, no rate rules and no algebraic rules, and it has 2 to 300
   floating species that no assignment rule sets (these species are the state).
2. `steadyState()` with conserved moiety analysis gives max |dx/dt| ≤ 10⁻⁹ × max(1, max |x|). If it fails, the run
   simulates from t = 0 to t = 10⁴ (model time units), then tries `steadyState()` again.
3. All steady-state concentrations are ≥ −10⁻⁹.
4. The reduced Jacobian A = Qᵀ J Q is stable: max Re eig(A) < −10⁻⁹ × r, with r the geometric mean of |eig(A)|.
   J is the Jacobian of the concentration rates (central differences, step 10⁻⁶ × max(|x_i|, 10⁻⁹)). Q is an
   orthonormal basis of the range of the stoichiometry matrix in concentration units (rank tolerance 10⁻¹⁰ times the
   largest singular value).

### Which pathways
- **Family I (primary): signals.** Input: each boundary species B that no assignment rule sets (b = Qᵀ ∂f/∂B,
  central differences). Output: each state species y (c = Qᵀ e_y).
- **Family II (secondary): all flux inputs.** Input: each reaction k as an extra flux (b = Qᵀ N_c[:, k]). Output:
  each state species.
- K(s) = cᵀ (s I − A)⁻¹ b. A pathway enters if max |K| over the real grid is > 10⁻⁹ × |c| |b| / r (no coupling
  otherwise).

### What the run computes
- **Calm test (Corollary 4.1).** K(λ) on the real grid λ = r × 10^x, x from −4 to 4 in 2001 steps. Keep the grid
  points with |K| > 10⁻⁸ × max |K|. "calm B" if these points do not all have the same sign. Otherwise "calm A".
- **Oscillating test (Corollary 4.2).** λ = κ r with κ ∈ {10⁻², 10^−1.5, …, 10²} (9 values), and Ω/λ ∈ {0} ∪ 41
  log-spaced values over [10⁻², 10²]. For each pair: the label from |φ| < π/2 − θ (with "boundary" if Re K̂(z) = 0
  within 10⁻¹² × |K̂(z)|). The timing margin M(κ) is the smallest Ω/λ of the grid with "B", or "> 100" if none.

### Rules
| Rule | Question | Verdict |
|---|---|---|
| K1a | Is the code right on known kernels? | Three synthetic systems: (1) the E. coli kernel of paper E, (2) K(s) = (1 − s)/((s + 1)(s + 3)), (3) K(s) = 1/(s² + 0.2 s + 1). "pass" if the calm label and the 9 × 42 oscillating labels agree with the closed forms, and if the sign change of (2) is found within one grid step of s = 1 |
| K1b | Are the Jacobians right? | For each model that enters: the largest entry of |J − J_rr| ≤ 10⁻⁴ × max |J_rr|, with J_rr from `getFullJacobian()` of roadrunner. "pass" if this holds in ≥ 95 % of the models. A model that fails stays in the run and gets a flag |
| K1c | Is the identity V(H) = σ² Re[K̂(z) Ĥ(z)] right? | In each model that enters and each family, 4 random (pathway, κ, Ω/λ) points (seed [4201, model index]), about 2000 points in all: V from the frequency integral (1/π) ∫₀^∞ Re[K(iω) H(iω)] S_s(ω) dω (scipy `quad`, relative tolerance 10⁻¹²) against the closed form, for H = 1 and for one random all-pass. The difference is relative to max(|V(H)|, 10⁻³ |V(1)|). "pass" if it is ≤ 10⁻⁶ in all points |
| K1d | Does the theorem hold on the data? | On the same points: if the label is A, 1000 random causal filters (products of 1 to 3 all-pass factors and one low-pass p/(1 + sτ)) never give V(H) > V(1) (1 + 10⁻⁹). If the label is B, the witness of Theorem 4 (b) gives V > V(1) with |H| < 1. "pass" if both hold in all points |
| K1e | Does the calm grid test agree with the zeros of the transfer function? | In each model that enters and each family, 8 random coupled pathways (about 5000 in all). The candidates are the real zeros in (10⁻⁴ r, 10⁴ r) of the Rosenbrock pencil, after a diagonal balancing of A. A candidate z counts if K(0.9 z) and K(1.1 z) have opposite signs, both above 10⁻⁸ × max |K|. (The pencil alone is not accurate in stiff models: a derivation check found errors up to 7 % in the zeros.) "pass" if "calm B" and "a candidate counts" agree in ≥ 99 % of the pathways |

### What we report (descriptive)
- D1: the counts of models (at each entry rule) and of pathways (families I and II).
- D2: the fraction of pathways with "calm B" (wasted bits in some calm world), by family. Also by model.
- D3: the timing margin M(1): its distribution, and the fraction of pathways with M(1) < 1 (wasted bits when the
  oscillation is slower than the decay).
- D4: a table of the models of family I with "calm B", with the model name, the input and the output.

**Smoke test (2026-12-10, not a rule).** The code ran on K1a and on 10 models of release 31 (every fourth model of the first 40).
It found and fixed: species and boundary species set by assignment rules, a calm test that missed a zero between two
small grid points, and the pencil errors of K1e. After the fixes, K1a passed and K1e agreed in 892 of 893 pathways of
three models. 4 of the 10 models entered. The slowest needed 37 s.

**Expectations.** K1a, K1c, K1d "pass" (they test the code and the theorem). K1b "pass", but some models can have
stiff rates. K1e "pass". D2 and D3: no firm expectation. Our guess: "calm B" in 10 % to 40 % of family II (paths of
opposite sign are common in networks) and in fewer pathways of family I.

**Where it runs.** The cluster, job `k1` (one task for each model), or this PC. The 1075 models need a few core-hours.

### Results of K1 (run of 2026-12-10, with the fix of rule 2)
The verdicts come from `python experiments/e42_k1_biomodels.py --analyze cluster_out_k`, and the file
`results/e42_k1_biomodels.json` holds them.

**A fix after the run (2026-12-10).** A code review after the run found a bug in rule 2. The steady-state test compared
the amount rates (`getRatesOfChange()`) with a tolerance in concentration units. In models with very small volumes (for
example 4 × 10⁻¹² in BIOMD0000000009), it accepted points that are not steady states. Example: in BIOMD0000000009 the accepted point has
concentration rates up to 9 × 10⁻⁵, 7.5 × 10⁴ times the tolerance. The fix tests the concentration rates
(`getFloatingSpeciesConcentrationRates()`, the f of the Jacobian). The rule text did not change. We ran the 15 models
that the fix touches again (the other 1060 models give the same result, because their test does not change):
- 4 models do not enter any more (no steady state): BIOMD0000000173, 192, 505, 835.
- 2 models enter now (before: a negative point that was not a steady state): BIOMD0000000183, 737.
- 5 models enter with the true steady state, and their labels change: BIOMD0000000002, 009, 569, 636, 692. In 009, the
  coupled pathways go from 277 to 424 and "calm B" from 20 to 99.
- 3 models stay out, now under rule 2: BIOMD0000000506, 547, 968. In BIOMD0000000150 the point changes very little,
  and the labels stay the same.
The verdicts did not change with the fix. The outputs before the fix are in `cluster_out_k/before_rule2_fix/`. Before
the fix, family I had 5414 pathways in 91 models with 28.4 % "calm B", and family II had 440 321 pathways in 286 models
with 41.9 %.

| Rule | Verdict | Numbers |
|---|---|---|
| K1a | pass | The three synthetic systems agree with the closed forms |
| K1b | **fail** | 231 of 284 models (81 %) are within 10⁻⁴. In 29 models `getFullJacobian()` stops with an error (7 with "reorderRows", 22 with "Could not set value"). Of the other 255 models, 231 (91 %) are within 10⁻⁴ and 245 within 10⁻² |
| K1c | **fail** | 1133 of 1320 points (86 %) are within 10⁻⁶, and 880 are within 10⁻¹². 187 points in 96 models are above 10⁻⁶. The largest error is 5 × 10²⁸³, so `quad` breaks down there |
| K1d | **fail** | 1317 points: 716 with label A, 601 with label B. All points with label A pass. In 5 points with label B, the witness search finds no feasible witness. 4 of these 5 points pass K1c with an error below 10⁻⁹ |
| K1e | pass | 2786 of 2814 pathways agree (99.0 %) |

| Description | Family I (signals) | Family II (flux inputs) |
|---|---|---|
| D1: models that enter | 87 | 284 |
| D1: pathways | 4778 | 459 800 |
| D2: pathways with "calm B" | 1290 (27 %), in 55 models | 188 238 (41 %), in 168 models |
| D3: pathways with M(1) < 1 | 51 % | 70 % |
| D3: quartiles of M(1) | 0.63, 0.79, 1.26 | 0.50, 0.63, 1.0 |
| D3: no "B" up to Ω/λ = 100 | 0 % | 0.09 % |

D1, models at each entry rule (1075 in all): 284 ok, 283 with events or rate rules, 216 without a steady state, 185
unstable, 45 with a negative steady state, 42 too large, 20 that do not load (in 2 of these, BIOMD0000000731 and 771,
the load works but the numerics give NaN). D4: the table of the 1290 pathways of family I with "calm B" is in the
results file.

**What the failures mean.** K1a and K1e pass, so the calm test and its labels are right where the code can check them.
K1b, K1c and K1d fail. The pre-registered verdicts stay as they are. Against the expectation: family II has "calm B" in
41 %, just above our guess of 10 % to 40 %. Family I has fewer (27 %), as we guessed.

### Post-hoc checks of K1 (2026-12-10, NOT pre-registered rules)
We wrote these checks after we saw the failures. They explain the failures, but they do not change the verdicts.
Code: `experiments/posthoc_k1_checks.py` (it replays the same random points of the run, with the same seeds),
`experiments/posthoc_k1_summary.py`, and `experiments/posthoc_k1_spread.py` for the 20 points below. Output:
`results/e42_k1_posthoc.json`. Run: 154 tasks on 4 cores of one PC, then the flagged models of the fix of rule 2 again.

**K1b, the Jacobian (53 flagged models).** We computed J again with the steps 10⁻⁴, 10⁻⁵, 10⁻⁷ and 10⁻⁸ and compared it
with the J of the run (step 10⁻⁶). The number below is the largest change over the four steps.
- In 32 of the 53 models, J does not change with the step (within 10⁻⁴, and within 10⁻⁶ in 29). Our J is right there.
- In 21 models, J changes with the step by 10⁻⁴ to 5.5. Possible causes: rates that are not smooth at the steady
  state, or a steady state that moves between two loads.
- `getFullJacobian()` of roadrunner agrees with our J in none of the 24 other models, with four settings (concentration
  mode with the steps 10⁻⁵, 10⁻⁷, 10⁻⁹, and amount mode). In 29 models it always stops with an error (7 with
  "reorderRows", 22 with "Could not set value"). Thus roadrunner was not a good reference for K1b in these models.

**K1c, the identity (all 187 bad points, replayed).**
- 39 points pass when we compute the integral on a log scale of ω, split at the eigenvalues of A.
- 112 points have a noise ratio above 10⁴: Σ|c_i x_i| / |Re K(z)| with x = (zI − A)⁻¹ b. Re K(z) is then a small
  difference of large numbers. With J from central differences (relative error about 10⁻¹⁰), a check at 10⁻⁶ cannot pass.
- 16 points have a cancellation ratio ∫|g| / |V| above 10⁶. The integral is then a small difference of large numbers.
- 20 points have neither. In all 20, the error is at most 3 times the difference between two computations of K
  (LU solve and complex Schur form). In 17 of them, the pathway is not coupled: the run draws the K1c points from all
  pathways, also from the uncoupled ones that D does not use.
- In all: 86 of the 187 bad points are on coupled pathways (the pathways of D). 39 of these pass on the log scale, 47
  are at the precision limit of double arithmetic.
- We found no point where the identity fails and the arithmetic is accurate.

**K1d, the theorem on the data.** All 5 failed points have a label B close to the boundary of the cone:
|φ| − (π/2 − θ) is between 2 × 10⁻⁴ and 10⁻² rad. A finer grid (4001 values of ε for the two first-order forms, the
second-order all-pass of Theorem 4 (b), η down to 10⁻¹⁴) finds a feasible witness in all 5. The gain is small
(2 × 10⁻⁸ to 5 × 10⁻⁵ of V). The fine grid also finds a witness in all 231 replayed points with label B. Thus the
coarse ε grid of the run, not the theorem, caused the failures.

**D without the flagged models.**

| Models left out | Family I: models, pathways, "calm B", M(1) < 1 | Family II: models, pathways, "calm B", M(1) < 1 |
|---|---|---|
| none (the run) | 87, 4778, 27 %, 51 % | 284, 459 800, 41 %, 70 % |
| J not stable (21) | 85, 4757, 27 %, 51 % | 263, 453 102, 41 %, 70 % |
| K1b flag (53) | 71, 3940, 26 %, 54 % | 231, 447 164, 41 %, 71 % |
| K1c flag (96) | 46, 2235, 27 %, 43 % | 188, 64 858, 24 %, 60 % |
| all flags | 39, 1783, 26 %, 45 % | 155, 55 682, 24 %, 60 % |

Family I is stable: "calm B" stays between 26 % and 27 %. Family II is not: without the models with a K1c flag, "calm B"
goes from 41 % to 24 %. Most pathways of family II (395 000 of 460 000) are in a few large models with a K1c flag.
In these models K is often at the precision limit, so a sign change of K on the real grid can be noise. Our reading:
the 41 % of family II is not a finding. The 24 % of the models without a flag is inside our guess of 10 % to 40 %.
An open item: a calm test that skips the grid points where K is below the noise floor of the arithmetic.

### K1n. The calm test with a noise floor (rule written 2026-12-10, before its run)
This rule comes after the K1 run and after the post-hoc checks above. Thus it is not blind: we know the old D numbers.
We write the rule, the code and the expectations before the run of K1n, and we do not change them after the run.

**What it computes.** For each model that enters (the rules 1 to 4 of K1, the same code) and each coupled pathway (the
same coupling rule), K is computed three times on the same points:
- K_a: LU solve with A from central differences, step 10⁻⁶ (the K of the run of K1),
- K_b: triangular solve in the complex Schur form of the same A (a second arithmetic path),
- K_c: LU solve with A from central differences, step 10⁻⁵, from a second load of the model (a second Jacobian. The
  review found that the second load gives the same steady state, bit for bit, so K_c changes only the step).

The noise floor at each point is δ = F · max(|K_a − K_b|, |K_a − K_c|), with F = 10. A point of the real grid is
resolved if |K_a| > δ and |K_a| > 10⁻⁸ max |K_a| (the old rule). "calm B" (robust) if the resolved points of a pathway do
not all have the same sign. A pathway with no resolved point is "noise", and it does not count. For D3, a label B at
z = r(1 + iΩ/λ) counts only if |Re K_a(z)| > δ(z). We also report F = 1 and F = 100 (descriptive). (On the real grid K
is real, so the differences are differences of real parts. At z the code also uses the real parts: the δ of z is
F · max(|Re K_a − Re K_b|, |Re K_a − Re K_c|).)

**Checks.**
- K1n-a: on the three synthetic kernels of K1a, the noise floor does not change the calm label or M(1). "pass" if this
  holds for all three.
- K1n-b: the code gives the same coupled pathways and the same old calm labels as the run of K1 (a reproduction check).
  "pass" if this holds in all models where the second load works.

**What we report (descriptive).** For each family: the number of "noise" pathways, the fraction of "calm B" among the
resolved pathways, the agreement of the robust label with the old label, and the fraction with M(1) < 1 (robust).

**Expectations.** K1n-a and K1n-b "pass". Family I: "calm B" between 24 % and 30 % (the post-hoc checks gave 26 % to
28 %). Family II: "calm B" between 20 % and 35 %, below the old 42 %.

**Smoke test (2026-12-10, not a rule).** K1n-a passed. On BIOMD0000000103, BIOMD0000000581 and BIOMD0000000636 the code
gave the same coupled pathways and the same old labels as the run. In BIOMD0000000636 family II, 201 of 6648
pathways are "noise" with F = 10. The largest model (BIOMD0000000595) needs about 15 minutes on one core.

**Where it runs.** This PC or the cluster: `python cluster/run_cluster.py --jobs k1n`, then
`python experiments/e43_k1_noise_floor.py --analyze cluster_out_k`. Code: `experiments/e43_k1_noise_floor.py`.

### Results of K1n (run of 2026-12-10, with the fix of rule 2)
The run used 4 cores of one PC: 1076 tasks in 13 minutes. Output: `results/e43_k1_noise_floor.json`.

Two tasks (BIOMD0000000505 and BIOMD0000000835) stopped with an error in the first pass: one boundary input of each
gives NaN, and the Schur solve of scipy refuses NaN. We changed one line (`check_finite=False`, so a NaN input stays
NaN and is not coupled, as in e42) and ran these two tasks again. After the fix of rule 2 (see the K1 results), we ran
the same 15 models of K1n again. BIOMD0000000776 is out: its second load (step 10⁻⁵) gives an unstable A. Thus 283
models enter, not 284. Before the fix of rule 2, the F = 10 values were 27.4 % (family I) and 13.7 % (family II).

| Check | Verdict | Numbers |
|---|---|---|
| K1n-a | pass | The three synthetic kernels keep their calm label and M(1) |
| K1n-b | pass | 283 of 283 models give the same coupled pathways and the same old calm labels as the run of K1 |

| Description | Family I (signals) | Family II (flux inputs) |
|---|---|---|
| Pathways (coupled, as in K1) | 4778 in 87 models | 459 792 in 283 models |
| "noise" pathways, F = 1 / 10 / 100 | 4 / 48 / 74 | 14 749 / 80 841 / 134 195 |
| "calm B" among resolved, old rule | 27.0 % | 40.9 % |
| "calm B" among resolved, F = 1 | 26.1 % | 29.8 % |
| **"calm B" among resolved, F = 10 (the rule)** | **25.9 %, in 53 models** | **13.9 %, in 166 models** |
| "calm B" among resolved, F = 100 | 26.0 % | 12.4 % |
| robust label = old label (F = 10) | 99.2 % | 72.4 % |
| M(1) < 1, old / robust (F = 10) | 50.6 % / 49.7 % | 70.3 % / 46.4 % |

The robust M(1) counts a pathway with no resolved label B up to Ω/λ = 100 as "M(1) ≥ 1". In family II many pathways
have no resolved point at z at all, and most of the drop from 70 % to 46 % comes from them. Thus the robust M(1) of
family II is a lower bound, not a finding.

**Against the expectations.** K1n-a and K1n-b pass, as expected. Family I: 25.9 %, inside the expected 24 % to 30 %.
The noise floor changes less than 1 % of the labels. Family II: 13.9 %, below the expected 20 % to 35 %. The noise floor
changes 28 % of the labels of family II, and the value depends on F between 1 and 10 (30 % to 14 %), but not much
between 10 and 100 (14 % to 12 %).

**What K1 finds (our reading).** For the signals of BioModels (family I), about one pathway in four (26 %, in 53 of 87
models) has "calm B": a real zero of K̂ on (0, ∞), so in some calm world a filter of the signal can keep the viability
with less information (Corollary 4.1). This number changes by at most 1 point with the noise floor, without the flagged
models, or with the fix of rule 2. For the flux inputs (family II), the old 41 % was mostly noise: with the noise floor
it is 12 % to 14 %. About half of the pathways of family I have M(1) < 1: an oscillation slower than the decay already
makes some bits useless.

## What K does not claim
- A model in BioModels is a model, not a cell. "Wasted bits" in a model is a claim about the model.
- The viability of K1 is the covariance of the output with the signal (as in E). Another viability can give another
  answer.
- Theorem 4 is linear: a linear viability and a linear response around a steady state.
