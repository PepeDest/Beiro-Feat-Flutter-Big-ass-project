# 559 (seed 691): Papers E and J, heat as the price. Verdict: FIRE

## Claim
The question is empty in the E. coli setting: a garbling that keeps the law of the signal leaves the heat of the pathway
unchanged, so the plain gain 1 - delta and every other feasible filter cost the same heat.

## What it uses from our base (files)
`paper_e/main.tex` (e_C(delta), prices per frequency), `docs/J.md` J1 and `paper_j/main.tex` (heat q_X),
`docs/E2.md`, `docs/idee4/checks/413.md` and `416.md`.

## What an expert expects, and what can surprise him
He expects that a filter at the input has no heat price. Nothing can surprise him:
- Channel only (paper E): the garbled signal g has the law of s. The pathway x is the same stochastic function of its
  input. So (g, x) has the law of (s, x), and the heat (a mean over that law) is the same for every H, linear or not.
- With a second route (the push of paper J), q_X = tr(D^-1 (B S M^T)_XX) depends on the joint covariance S, which is
  linear in H. So heat is one more linear functional of H. "Minimum heat at viability 1 - delta" is then our linear
  problem with other weights (V minus a multiplier times q_X): a one-line corollary of Theorem 4 and of the SDP. It
  prices our intervention, not a part of the cell (graveyard 7).
- With the learning rate as the price: an all-pass already brings a mode learning rate to zero and loses no bit
  (BASE_ADDENDUM; `idee4/checks/387.md`). That rate measures timing, not bits, so it is no "first real cost".
- With U_C and a tolerance: check 416 shows that the gain 1 - delta is feasible and the result is one line.

## Why it is new (closest works)
It is not new. Our check 413 already states the heat invariance. Related outside work:
- Mattingly et al., E. coli chemotaxis is information-limited (2025/2026), search only:
  https://emonet.biology.yale.edu/assets/papers/2026/2026_Mattingly_NaturePhysics.pdf
- Finite-time thermodynamic bounds for information processing, chemotaxis model, search only:
  https://arxiv.org/pdf/2409.08606
One search. It showed no paper on a heat price for causal garbling. This is not a proof of absence.

## Plan (data, proof or run)
None. The proof is the two points above. No run and no data.

## The sentence for the abstract if yes
None. At most one remark: "The garbling leaves the heat of the pathway unchanged, so it cannot price the dropped bits."

## What we learn if no
A real cost in the paper E optimum needs a physical design problem (change the chemistry, not the input). That is the
field of optimal sensing networks (check 405, FIRE), and it does not need our theorems.

## Kill test (at most 2 days) and stop rule
Done by hand. Rule: if (g, x) and (s, x) have the same law, there is nothing to compute. They have.

## Main risk
A referee calls the remark trivial if we present it as a result.

## Probability that a referee accepts a positive result as new
2 %.

## Weeks
0.

## Scores (1-5)
Novelty 1, fit with the base 4, feasibility 5, interest 1.
