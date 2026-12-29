# Base, addendum for round 6 (read `docs/idee4/BASE.md` and `docs/idee5/BASE_ADDENDUM.md` first)

## New since round 5 (these are roadmap steps, do not propose them again, build on them)

- **C1, monotone theorem** (`docs/idee5/critics/D2.md`). Let the signal be a stochastically monotone Markov process. Let the
  pathway keep the order (more input never gives less output). Then no causal channel that keeps the law of the signal
  raises Cov(output, signal), for each amplitude and each nonlinearity. For an on/off signal one rule is enough: after each
  past, "input held on" never gives less output than "input held off" (the step rule). Proof by backward induction.
  It fails for signals that are not monotone, for a target in the past, and for two hidden modes in one signal.
  It does not say "every bit counts": a pathway that saturates can lose bits at no cost.
- **C2, ladder of signals** (`docs/idee5/critics/D1.md`). With f(x) = K(sqrt x): calm signals need f >= 0, mixtures of smoothing
  cascades need f completely monotone, all low-pass signals need K negative imaginary. So a positive pathway wastes no bit
  of any signal with a spectrum that is completely monotone in w^2 (Gaussian, Matern, mixtures).
- **C3**: for a filter whose output must have the law of the signal, the simple filter is optimal iff Phi >= 0 (rank one).
- Freirich, Michaeli and Meir (arXiv 2306.02400) already prove Proposition A for finite-state Gaussian signals.
- **C4**: the evolved agents of J4 are almost blind. The sensor gives 0.007 % of their gain (`docs/idee5/critics/D5.md`).

## What we learned about ideas in rounds 4 and 5 (400 scouts, 29 KEEP, 7 steps)

The ideas that lived did one of two things. They removed an assumption of our theorem with a proof of real content, or
they finished a published result with our theorem. No idea on data, evolution or agents lived. The usual reasons: we chose the
viability, the signal had no open measurement, or the answer was known before the run. An idea on data that avoids all
three is the most valuable result of this round.
