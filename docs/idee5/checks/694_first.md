# 617 (seed 694). Propositions A and B as one theorem. Verdict: FIRE (keep as a remark)

## Claim
In finite discrete time, no causal law-preserving channel beats the linear causal filters for any time-varying linear
viability if and only if the best predictor of the signal is linear.

## What it uses from our base
Proposition A (`docs/idee4/critics/C2.md`), Proposition B (`docs/idee4/critics/C6.md`), report `docs/idee5/checks/537.md`.

## Key step (by hand, no second reader)
Signal x has zero mean, covariance S > 0 and finite variance. The output y has the law of x and is causal.
- **If (join of A and B).** Put G = E[y x^T] S^-1. Causality and linear prediction give E[y_t (x_u - lin x_u)] = 0
  for u > t, so G is lower triangular. Also G S G^T <= Cov(y) = S. So V(y) = V(G). Thus the test of Proposition B
  (M >= 0, diag M > 0) holds over ALL causal channels. If it holds, V(y) = V(identity) forces y = x.
- **Only if.** Assume that each x_u is not a function of its past. Assume that v = x_r - lin(x_r | x_<=u) has
  E[v | x_<=u] not zero for some r > u. Take V = E[y_u v]. Each linear causal G gets exactly 0.
- Take x and y independent and tilt the joint law by 1 + eps A(x_<=u) B(y_<=u). A = sign(E[v | x_<=u]) minus its mean.
  B = clip(y_u) - E[clip(y_u) | y_<u]. Both marginals stay exact, and the channel stays causal.
- Then V = eps E[A v] E[B y_u] > 0 for a large clip level and a small eps.
- This closes the coloured case that 537 left open in finite horizon. 537 guessed "false". It tested only
  V = E[y_u x_r]. The viability that subtracts the linear predictor makes the linear score zero.
- The stationary case with a time average needs a tilt at all times. Not checked.

## What an expert expects, and what can surprise him
He expects both directions. "Linear prediction gives linear optimality" is Wiener projection. "Otherwise, reward the
nonlinear residual" is the first idea for the converse. The only surprise is internal: our guess in 537 was wrong.

## Why it is new (2 closest works)
- Freirich, Michaeli, Meir, causal filtering with an exact output law: https://arxiv.org/pdf/2306.02400 (search only).
  Gaussian and linear.
- Adapted transport between filtered Gaussian processes: https://arxiv.org/pdf/2604.22159 (search only).
  Gaussian optimal couplings.
- Two searches found no statement of the "if and only if". This does not prove that it is new.

## Plan
Proof only. No data and no run. The "first use" is weak. For a Gaussian input, the labels of the limit cycles of K1
with a time-varying kernel hold over all causal channels. That adds no new label. Check 565 treats those cycles.

## The sentence for the abstract if yes
"Linear causal filters are enough for every time-varying viability exactly when the signal is linearly predictable."

## What we learn if no
The hand proof has an error. Proposition A stays as it is, with the converse open.

## Kill test (at most 2 days) and stop rule
A second reader checks the tilt. Then solve one linear program: binary Markov chain of order 2, horizon 5.
Stop if the value is not above 0 for V = E[y_u v].

## Main risk
Graveyard 3 (a few lines on top of A and B) and graveyard 4 (the converse uses a viability that we choose).
No measured signal or pathway enters. It does not touch open doors 1, 2 or 4.

## Probability that a referee accepts a positive result as new
8 % as its own result.

## Weeks
0.2. Add the theorem as one remark below Proposition A, where that proposition goes into a paper.
