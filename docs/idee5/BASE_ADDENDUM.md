# Base, addendum for round 5 (read `docs/idee4/BASE.md` first)

## New since round 4 (proved by hand, checked with numbers, not in a paper yet)

- **Proposition A.** If the best predictor of the signal is linear (every Gaussian signal), no causal channel, linear or
  not, gains more than a causal linear filter with |H| <= 1. The channel must give an output with the law of the signal.
  Without linear prediction this fails: two on/off signals in one input give a gain of 42 % (`docs/idee4/critics/C2.md`).
- **Proposition B.** Discrete time, finite horizon, a linear pathway that changes in time: every bit counts if and only
  if the symmetric viability matrix M is positive semidefinite with a positive diagonal (`docs/idee4/critics/C6.md`).
- **Smooth signals.** A signal that passes two smoothing stages (rates a < g) is not calm. Every bit counts if and only
  if K(g) <= K(a) and K(g)/g^2 <= K(a)/a^2 (`docs/idee4/critics/C4.md`).
- The useful share of the bits is at most (V1/M)^2 for every sensor noise. exp(-D)(1-d)^2 <= e_C(d) <= (1-d)^2.
- An all-pass filter can bring the learning rate to zero and lose no bit.

These five are roadmap steps already. Do not propose them again. You can build on them.

## Older facts of this lab that round 4 did not use

- Linear worlds (S0-S5): persistence predicts survival in 9 of 9 settings, the original score in 3 of 9. Only the part of
  the dissipation that oscillates ACROSS the boundary of a structure shortens its life (`docs/A.md`, A5).
- S3: an agent with sensor, memory and actuator. A broken sensor link shortens life 3.5 times. One fact is not explained:
  I(v;h) still correlates with life at a fixed value of information (+0.26, R4 in `docs/S3.md`).
- S6: Gray-Scott spots that divide, inherit, mutate and compete. The faster type survives better than a mean-field
  model predicts, and we do not know why (`docs/S6.md`, S6c to S6f).
- H: the observed semantic information has no price in heat: a counterexample exceeds the heat 500 times (`docs/H.md`).
- C, I: persistence without use of information. No reference score passes all four negative controls (`docs/I.md`).

## The graveyard: why 196 of 200 ideas died in round 4

1. **"System X is calm B."** A real zero in the right half plane is the classical inverse response. A statement that some
   organ, neuron, cell or model has one is a relabel. Dead before you start.
2. **"X wastes bits of an oscillating signal."** Any phase lag does it. Trivial.
3. **One-line corollaries.** Series, sums, feedback, delays, scaling: all are one line from Theorem 4.
4. **A viability that we choose.** The answer follows from the choice, not from nature.
5. **No open data**, or a signal-to-noise ratio that cannot decide. Say the numbers.
6. **Mutants or knock-outs as "zero information".** They change more than the information.
7. **Wasted bits have a chemical price.** They have none: the witness is our intervention, not a part of the cell.
8. **A statistical test for the sign of a zero, optimal input design, sloppy parameters.** Known.

So an idea that only uses the SIGN of K(lambda) dies. A live idea uses more: the size of an effect, nonlinear
dynamics, a law over many systems, the comparison of measures, or a question that OTHER people left open in print.
