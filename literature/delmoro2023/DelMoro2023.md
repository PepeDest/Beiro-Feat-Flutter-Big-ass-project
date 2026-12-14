# Del Moro, Magarini and Stano 2023: On the Evaluation of Observed Semantic Information in Synthetic Cells

- **Authors:** Lorenzo Del Moro, Maurizio Magarini, Pasquale Stano
- **Venue:** NANOCOM '23, 10th ACM International Conference on Nanoscale Computing and Communication, Coventry, UK,
  20–22 September 2023. Pages 156–157 (2-page abstract).
- **DOI:** 10.1145/3576781.3608746
- **Licence:** Creative Commons Attribution International 4.0 (printed on page 1).
- **File:** `DelMoro2023_NanoCom_observed_semantic_information.pdf` (2 pages, scanned images, no text layer). The user
  gave the copy on 2026-12-14.
- **Not yet cited** in our papers. It is the follow-up of Ruzzante et al. 2023 (`../ruzzante2023/Ruzzante2023.md`).

These notes are our own structured summary. They are not a transcription.

## Aim

The same synthetic-cell scenario as Ruzzante et al. 2023, but with the **observed** semantic information of
Kolchinsky and Wolpert: the information that the system gets during the dynamics, not only at t = 0.

## Method (Section 2)

- Transfer entropy from Y to X at each step: T_p(Y_t → X_{t+1}) = I_p(X_{t+1}; Y_t | X_t) = H(X_{t+1} | X_t) −
  H(X_{t+1} | X_t, Y_t) (Eq. 1). The total flow is the sum over t = 0 to τ − 1 (Eq. 2), valid for first-order Markov
  processes.
- An intervention is a coarse-graining applied to the joint dynamics. The optimal intervention has the smallest total
  transfer entropy among the interventions that keep the viability at time τ (Eq. 3).
- Observed semantic information: S_obs = the total transfer entropy under the optimal intervention (Eq. 4).

## The model (Section 3)

The same as Ruzzante et al. 2023: Y_S ∈ {0, …, 5}, X = X_Sin × X_Sper × X_ptox with X_Sper = Y_S, X_Sin ∈ {0, …, 5},
X_ptox ∈ {0, …, 8}, Y_S uniform on {1, …, 5} at t = 0, first-order Markov.

## Results (Section 3, Figs. 1 and 2)

- No value of S_obs is given. The abstract reports a problem, not a result.
- Fig. 1: the viability against time (0 to 16) for several interventions, without normalisation. The curves fall from
  0 after t ≈ 5 and settle at different values between about −70 and −100 bits.
- The problem: the steady-state viability must be the same for all interventions, because the SC is dead at the end
  (all the toxin is released), so the viability must be −100 bits or less.
- The cause: the intervened conditional law p(Y_{t+1} | X_{t+1}, X_t, Y_t) is not normalised. Some joint states have
  no defined next state of Y.
- Four fixes: (1) a strictly positive stochastic matrix (from Ref. 3), (2) a Bayesian network (from Ref. 3), (3) add
  values by hand to normalise the matrix (the size of the error is not known), (4) know the intervened matrix in
  advance.
- Fig. 2: the viability against time with fix (3). All curves now end near −100 bits.

## Notes for D8 (ours)

- The abstract shows that the dynamics of the model are not fully defined: the conditional law of Y is not normalised
  in some states. A rebuild must choose how to complete it. This is a fact about the model, and it supports the open
  choices that we must write for the rebuild of Ruzzante et al. 2023.
- The figures confirm the dead value of −100 bits and the time of the drop (t ≈ 5).
