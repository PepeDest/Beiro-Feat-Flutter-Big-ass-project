# Ruzzante et al. 2023: Synthetic Cells Extract Semantic Information From Their Environment

- **Authors:** Beatrice Ruzzante, Lorenzo Del Moro, Maurizio Magarini, Pasquale Stano
- **Journal:** IEEE Transactions on Molecular, Biological, and Multi-Scale Communications 9(1), 23–27, March 2023
- **DOI:** 10.1109/TMBMC.2023.3244399
- **Licence:** Creative Commons Attribution 4.0 (printed on page 1). Open access.
- **File:** `Ruzzante2023_TMBMC_synthetic_cells_semantic_information.pdf` (5 pages, scanned images, no text layer).
  The user gave the copy on 2026-12-14.
- **Cited in:** paper D as `Ruzzante23`. Step D8 part 2 of `docs/ROADMAP_NEXT.md`.

These notes are our own structured summary for the rebuild. They are not a transcription. Equation numbers refer to
the paper.

## Aim

The paper applies the stored semantic information of Kolchinsky and Wolpert (2018) to a model of a synthetic cell (SC)
that releases a toxin to kill cancer cells (CCs). The SC senses a signal molecule S that the CCs release.

## Method of Kolchinsky and Wolpert, as used in the paper

- System X, environment Y, discrete time, first-order Markov dynamics. Mutual information at t = 0, I_p(X0; Y0)
  in bits (Eq. 1).
- Viability V(p_Xt) = −S(p_Xt) = Σ p(x_t) log2 p(x_t), the negative Shannon entropy of the system at time t (Eq. 2).
- Intervention: a coarse-graining φ(y) of the environment. The intervened initial law is
  p̂^φ(x0, y0) = p(x0 | φ(y0)) p(y0) (Eqs. 3, 4). The "fully scrambled" intervention gives p(x0) p(y0).
- Optimal intervention: the smallest I among the interventions with the same viability as the actual law at the time
  of interest (Eq. 5). The stored semantic information is that mutual information (Eq. 6).
- Φ is the set of all coarse-grainings of the states of Y_S.

## The model (Section II)

**Environment Y.** One variable Y_S ∈ {0, …, 5}: the level of the signal S. Y_S = 0 means no signal (no CCs, or the
signal is degraded).

**System X = X_Sin × X_Sper × X_ptox.**
- X_Sper ∈ {0, …, 5}: the perceived level of S (active receptors). The paper assumes X_Sper = Y_S always (perfect
  receptors).
- X_Sin ∈ {0, …, 5}: the amount of S inside the SC.
- X_ptox ∈ {0, …, 8}: the amount of toxin inside the SC. The toxin passes the membrane, so a positive X_ptox goes down.

**Dynamics (the numbered rules of Section II-C).**
1. At t = 0: Y_S is uniform on {1, …, 5} (S is always present). The SC knows the level (X_Sper = Y_S). X_Sin = 0.
   X_ptox = 5.
2. Y_S stays constant up to t* unless S is degraded, carried away, or the flow of information stops. These events set
   Y_S = 0, with a fixed probability 0.1 at each step.
3. X_Sin goes up by 1 per step while X_Sper > X_Sin (the SC takes in S).
4. If toxin is present, the SC releases it at a fixed rate of 1 level per step.
5. The SC makes new toxin from the S that it took in. With S present, toxin goes up, and so the release goes up.
6. The SC makes, in one step, an amount of toxin equal to Y_S if Y_S − X_Sin ≤ 1 (enough S is inside).
7. After the toxin is made, the S outside cannot act again on the SC, so Y_S = X_Sper = 0.
8. When X_ptox = 0, the SC is "dead". The paper gives this state an internal entropy of 100 bits (the equilibrium
   macrostate of Kolchinsky and Wolpert).
9. The simulation runs for t* = 14 steps. The viability is read at t = 6.

The paper says that the levels, the thresholds and the time are arbitrary.

**Computation (Section III).** p(x_t) comes from the joint law p(x_t, y_t, …, x_0, y_0) = Π p(x_k, y_k | x_{k−1},
y_{k−1}), with p(x_k, y_k | x_{k−1}, y_{k−1}) = p(x_k | x_{k−1}, y_{k−1}) p(y_k | x_k, x_{k−1}, y_{k−1}).

## Results (Section III, Fig. 2)

- Fig. 2a: the viability against time for the actual law and the fully scrambled law, t = 0 to 14. Both start near
  0 bits. The actual curve stays flat to about t = 4, drops to about −23 bits near t = 5 to 7, then falls to about
  −103 bits at t = 12. The scrambled curve drops earlier (about −40 bits at t = 5 to 7) and reaches the same end value.
  Values read from the figure, so about ±2 bits.
- Fig. 2b: viability at t = 6 against the mutual information of the 32 interventions. The fully scrambled law (0 bits)
  gives about −40 bits. The actual law gives about −23 bits at 2.32 bits.
- **Stored semantic information: I_S = 1.92 bits**, against a total mutual information I_p = 2.32 bits (log2 5).
  Two optimal interventions give this value: the coarse-grainings that join the levels {1, 2} and {0, 1, 2}. They are
  the same because Y_S = 0 has probability 0 at t = 0.
- The SC cannot tell the levels 1 and 2 apart, because with Y_S − X_Sin ≤ 1 both make toxin at the same step.
- A coarse-graining lowers the viability: the toxin is made too early, and the SC reaches the dead state earlier.

## Notes for D8 (ours)

- The model gives no transition matrix in full. Rules 4–6 leave open choices: the order of the updates in one step,
  the amount of toxin from rule 5 against rule 6, the cap at 8, and whether the release stops at 0.
- There is no code, and no viability value other than the figures.
- The question of D8: how much of the gain of the actual law over the fully scrambled law at t = 6 does an SC with no
  information keep (for example a fixed behaviour that ignores Y_S)? With the dead state at 100 bits, the viability
  mostly counts the probability of death by t = 6.
