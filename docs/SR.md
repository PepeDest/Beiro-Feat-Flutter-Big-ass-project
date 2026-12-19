# SR: the step response decides (a general test, read from one curve)

Written 2026-12-19, before any check. This is step 1 of the plan "a general test in place of a catalogue of systems"
(the user asked for it on 2026-12-19, after phase 7).

## Why

The four steps of phase 7 (S1R, S2Y, S3E, S4C) and the K series measured one system at a time. Each time, the answer
came from one property: the sign of K̃(r) = Σ_u k_u r^u on (0, 1) (Corollary 4.1d of `docs/S1R.md`, and its continuous
form in `docs/K.md`). In S1R and S4C, the cells that waste bits had a kernel that removes the mean of the signal. This
file states the property in terms of the **step response**, the curve that many papers already show for their system.
Then the test needs no model, no code and no new data. It reads one published curve.

## Setting

The same as `docs/S1R.md` ("The test in discrete time"). A causal linear filter k_u (u = 0, 1, …), with Σ |k_u| < ∞.
The output is y = k * s. Viability V(H) = Cov((h * k * s)(t), s(t)) for a causal garbling h with |H| ≤ 1.

- **Calm signal.** The autocovariance is C(m) = ∫ r^{|m|} ν(dr), with a measure ν ≥ 0 on (0, 1), not zero. A finite
  positive mixture of AR(1) terms is the case ν = Σ_j c_j δ_{r_j}. "Calm on the band B" means that ν lives on B ⊂ (0, 1).
  An AR(1) term with r = e^{−Δ/τ} is a correlation time τ, so a band of r is a band of time scales.
- **Step response.** S_n = Σ_{u=0}^{n} k_u: the output at time n after the input steps from 0 to 1 at time 0 and stays.
  S_∞ = Σ_u k_u is the final value. d is the first n with S_n ≠ 0, and S_d = k_d is the first response.
- **Labels.** As in S1R: "every bit counts" if no causal garbling raises V, "wasted" if one does.

## The results

**Lemma SR (Abel summation).** For r ∈ (0, 1): K̃(r) = (1 − r) Σ_{n≥0} S_n r^n.

*Proof.* Σ_n S_n r^n = Σ_n Σ_{u≤n} k_u r^n = Σ_u k_u Σ_{n≥u} r^n = Σ_u k_u r^u / (1 − r). The sums converge
absolutely because |S_n| ≤ Σ |k_u|. ∎

So K̃(r) is a weighted mean of the step response, with weights (1 − r) r^n that sum to 1. The weights have a memory of
about 1/(1 − r) ≈ τ/Δ steps. **K̃ at the time scale τ is the step response averaged over a window of length τ.**

**Corollary 4.1d (from `docs/S1R.md`, restated).** For a calm signal, Φ_d(θ) = ∫ K̃(r) P_r(θ) ν(dr), with the Poisson
kernel P_r(θ) = (1 − r²)/(1 − 2r cos θ + r²) > 0, and V(1) = ∫ K̃(r) ν(dr).

**Theorem SR1 (no crossing, no waste).** If the step response never changes sign (S_n ≥ 0 for all n, or S_n ≤ 0 for
all n), and S is not identically zero, then the filter uses every bit of **every** calm signal, at all time scales.

*Proof.* By Lemma SR, K̃(r) is a mean of numbers of one sign, and at least one is not zero, so K̃ has one sign on
(0, 1) and no zero. By Corollary 4.1d, Φ_d and V(1) have that same sign for every ν. After the sign choice V(1) > 0,
so Φ_d > 0, and Theorem 4d gives "every bit counts". ∎

**Theorem SR2 (opposite ends, waste is possible).** If the first response and the final value have opposite signs
(S_d S_∞ < 0), then some calm signal makes the filter waste bits.

*Proof.* As r → 0, K̃(r) = k_d r^d (1 + O(r)), so K̃ has the sign of S_d near 0. As r → 1, K̃(r) → S_∞ (Lemma SR and
Abel's theorem). So K̃ takes both signs on (0, 1). Take r₁, r₂ with K̃(r₁) > 0 > K̃(r₂), and the signal
ν = c₁ δ_{r₁} + c₂ δ_{r₂}. Then Φ_d(θ) = c₁ K̃(r₁) P_{r₁}(θ) + c₂ K̃(r₂) P_{r₂}(θ). The ratio P_{r₁}/P_{r₂} is strictly
monotone in θ on [0, π] for r₁ ≠ r₂. So the weights c₁, c₂ > 0 can be chosen so that Φ_d has a simple zero inside
(0, π) and V(1) ≠ 0. Then Φ_d takes both signs, whatever the sign of V(1), and Theorem 4d gives "wasted". ∎

**Theorem SR3 (the band, "quasi scale-free").** Let B ⊂ (0, 1) be a band of time scales. The filter uses every bit of
every signal that is calm on B **if and only if** K̃ does not change sign on B. Equivalently: if and only if the
step response, averaged over a window τ, has the same sign for all τ in the band.

*Proof.* "If": the proof of SR1 with ν on B. "Only if": the proof of SR2 with r₁, r₂ in B. ∎

**What the step response tells, in three cases.**

| Step response | Calm signals at all scales | Read from |
|---|---|---|
| Never changes sign | every bit counts, for all (SR1) | the curve |
| First response and final value of opposite sign | waste for some (SR2) | the two ends of the curve |
| Changes sign and comes back to the first sign | either: compute the windowed means (SR3) | the whole curve |

A sign change of the step response is **necessary** for waste (SR1), but it is not **sufficient**. A short dip below
zero that a long positive part outweighs at every window keeps K̃ of one sign. Perfect adaptation (S_∞ = 0) is the
limit case: then the sign of K̃ near r = 1 is the sign of Σ_n S_n (the area under the step response), when that sum is
finite.

**Continuous time.** The same holds with K̂(σ) = σ ∫₀^∞ S(t) e^{−σt} dt for σ > 0, from the Laplace transform of the
step response, and with the half-plane form of Theorem 4 in `docs/K.md`.

## What is new and what is not

The Abel identity and the link between the Laplace transform and the step response are textbook facts. Corollary 4.1d
is ours (`docs/S1R.md`, paper KP), and `docs/K.md` already says that "calm B" is a real zero of the transfer function in
the right half plane (a real non-minimum-phase zero).

**Correction (2026-12-19, literature check before step 3).** The step-response part of SR1 and SR2 is classical control
theory. A real zero z > 0 of the transfer function forces ∫ e^{−zt} S(t) dt = 0, so the step response must change
sign (this is Lemma SR at the zero). And a stable system has initial undershoot (first response and final value of
opposite sign) if and only if it has an odd number of real zeros in the right half plane: M. Vidyasagar, "On
undershoot and nonminimum phase zeros", IEEE Trans. Automatic Control 31(5):440, 1986. A review is J. B. Hoagg and
D. S. Bernstein, "Nonminimum-phase zeros", IEEE Control Systems Magazine 27(3):45, 2007. So SR1 and SR2 are these
classical facts joined to Corollary 4.1d. The only new part is the reading for information: "a step response that never
changes sign uses every bit of every calm environment", and the band form SR3 read as windowed means. The table of
three cases is a summary of known control theory, not a new result.

## Rules for the checks

| Rule | Question | Verdict |
|---|---|---|
| SR-t (numbers) | Are SR1, SR2 and SR3 right in numbers? | 2000 random kernels of length 30 (sums of 1 to 3 gamma bumps with random signs, sizes and delays, plus 0 to 10 % white noise). (a) Lemma SR: the largest error on a grid of 600 values of r (the grid R_GRID of `experiments/e77_s1_retina.py`) is below 10⁻¹⁰ of max_r |K̃|. (b) SR1: every kernel with a one-signed step response has K̃ of one sign (no real root of K̃ in (0, 1), from `numpy.roots`, imaginary part below 10⁻⁹). (c) SR2: every kernel with S_d S_∞ < 0 has a real root of odd multiplicity in (0, 1), and the two-atom signal of the proof, with c₁, c₂ set to put a zero of Φ_d at θ = π/2, gives Φ_d of both signs on 2001 points of [0, π]. (d) SR3: for each kernel with a sign change of K̃, and the band B = [0.5, 0.99]: if K̃ has one sign on B (grid), 200 random calm signals on B (1 to 4 atoms) give Φ_d of one sign. "pass" if (a) to (d) hold for all kernels |
| SR-t (count) | How often is a crossing not enough? | The number of kernels with a sign change of S and no sign change of K̃. Descriptive. SR1 says nothing about them. We expect more than 0 |
| SR-1 | Do our measured kernels agree? | For the point kernels of S1R (`cluster_out_s1/`) and S4C (`cluster_out_s4/`): the three cases of the table, and a cross table with the natural label and the kernel label. In S4C the signals C₁ and C₂ are calm, so SR1 forces m_Φ > 0 for every point kernel with a one-signed step response. A unit with a one-signed point step response and the natural label "wasted" can only come from the bootstrap. In S1R the movie autocovariance is measured and need not be calm, so SR1 does not force the label there. Descriptive. Run after SR-t |

SR-1 is close to a consequence of the theorem, so it checks the code and the data path, not the theorem. The test with
new content is step 3: the step responses of many published systems, read a posteriori.

## Limits

- The results are for the linear part and for calm signals. A signal with an oscillation (a peak in its spectrum at a
  frequency above 0) is not calm, and then the full Φ_d of Theorem 4d is needed.
- The viability "follow the signal" is the choice of paper KP. Another viability needs its own test.
- A published step response has noise and a finite length. S_∞ is read at the end of the curve, so a slow drift after
  the end of the curve is not seen.

## Results of SR-t (2026-12-19)

Script `experiments/e83_sr_step.py --theorem`, output `results/e83_sr_theorem.json`. 2000 random kernels, 19 s.

| Part | Result | Verdict |
|---|---|---|
| (a) Lemma SR | largest relative error 2.8 × 10⁻¹⁵ | pass |
| (b) SR1 | 463 kernels with a one-signed step response. None has a sign change of K̃ | pass |
| (c) SR2 | 990 kernels with S_d S_∞ < 0. All 990 have a sign change of K̃, and in all 990 the two-atom signal gives Φ_d of both signs | pass |
| (d) SR3 | 1238 kernels with a sign change of K̃. 518 have one sign on B = [0.5, 0.99], and 200 random calm signals on B give Φ_d of one sign in all 518. The other 720 change sign on B, and the two-atom signal on B gives Φ_d of both signs in all 720 (a check we added in the code, in the spirit of the rule) | pass |
| Count | 547 kernels change sign and come back to the first sign. 299 of them (55 %) keep K̃ of one sign, and 248 do not | descriptive |

**SR-t: pass.** The count shows that a crossing alone does not decide: in this family of kernels, a step response
that crosses zero and comes back keeps every bit of every calm signal in about half of the cases. The two ends of the
curve (SR2) decide in all 990 cases with opposite ends.

## Results of SR-1 (2026-12-19)

Script `experiments/e83_sr_step.py --data`, output `results/e83_sr_data.json`. The cases come from the point kernels,
as the rule says (a step response value counts as non-zero if it is not exactly 0).

**S4C (646 units).** 88 one-signed, 308 opposite ends, 250 cross and back.

| Case | Natural label C₁: wasted / every bit counts / unresolved / unusable | Kernel label: calm A / calm B / unresolved |
|---|---|---|
| one-signed | 0 / 83 / 4 / 1 | 24 / 0 / 64 |
| opposite ends | 7 / 108 / 100 / 93 | 1 / 44 / 263 |
| cross and back | 2 / 110 / 68 / 70 | 17 / 21 / 212 |

- SR1 for point estimates: 0 of 88 one-signed units have m_Φ ≤ 0, with C₁ and with C₂. The code and the data path
  agree with the theorem.
- All 9 "wasted" units are in the two crossing cases, 7 of them with opposite ends. With C₂ no unit is "wasted".

**S1R (2178 cells, 1352 with a movie).** 1343 one-signed, 601 opposite ends, 234 cross and back.

| Case | Natural label: wasted / every bit counts / unresolved / unusable | Kernel label: calm A / calm B / unresolved |
|---|---|---|
| one-signed | 9 / 115 / 581 / 3 | 742 / 0 / 601 |
| opposite ends | 23 / 16 / 384 / 28 | 137 / 26 / 438 |
| cross and back | 24 / 3 / 135 / 31 | 5 / 26 / 203 |

- No one-signed kernel is "calm B", in S1R (0 of 1343) or S4C (0 of 88), as SR1 requires.
- 9 one-signed cells are "wasted". SR1 does not cover them, because the movie signal of S1R is measured and need not be
  calm. Post hoc (not a rule): all 9 have m_Φ < 0 already at the point estimate, and in all 9 the measured C(m) goes
  below 0 at long lags (lowest value −0.011 to −0.026 of C(0)). A calm signal has C(m) > 0 at all lags. So these 9 are
  cases outside the theorem, not failures of it.

**SR-1 verdict: descriptive. The data agree with SR1 in every case that SR1 covers.**

### Post hoc check (not a rule): noise at the ends of the curve

The rule reads the step response of a point kernel with no tolerance. The first value S_d is often a noisy lag before
the response starts, so "opposite ends" is often a sign of noise. Example: 137 S1R kernels with opposite ends are
"calm A" in the bootstrap. We repeated the cases with a tolerance: |S_n| < 3 σ √(n + 1) counts as 0 (σ = the noise of
one lag). Then S1R has 2079 one-signed, 56 opposite ends, 2 cross and back and 41 with unclear ends. Of the 56 with
opposite ends, 37 are "calm B", 18 "unresolved" and 1 "calm A". S4C has 524 one-signed, 22 opposite ends, 3 cross and
back, 70 unclear and 27 zero. But this tolerance is crude: 6 S1R and 43 S4C kernels that it calls one-signed are "calm
B" in the bootstrap. The errors of the lags are correlated (the stimulus of S4C is not white), so √(n + 1) is the wrong
noise model for the sum.

**Lesson for step 3.** A published step response must be read with its noise. The first response must be read after
the latency, where the curve is clearly away from 0. The final value must be clearly away from 0, or else the case is
"ends unclear" and needs the area under the curve (perfect adaptation). The rules of step 3 must fix these readings
before any curve is read.
