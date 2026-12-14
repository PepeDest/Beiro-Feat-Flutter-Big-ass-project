# K1-e: the curated models with events or rate rules

Written 2026-12-14, before the run. Step K1-e of `docs/ROADMAP_NEXT.md` (phase 4).

## Why

K1 excluded 283 of the 1075 curated models of BioModels because they have events or rate rules (134 only events,
117 only rate rules, 32 both, none with algebraic rules). K1-e changes the loader of K1 so that a part of these
models can enter, and asks if the fraction of "calm B" in family I is the same as in K1n (25.9 %, F = 10).

A model without its events is a different model. For this reason the recovered models are a new family, with their
own verdicts. They do not change the verdicts of K1 or K1n.

## Method

The code is `experiments/e60_k1e.py`. Two changes to the loader of K1 (`e42.load_model`), and nothing else:

1. **Events.** An event is "timed" if its trigger uses the time, and in addition only numbers, constant parameters,
   compartments and parameters that no rule sets. If all the events of a model are timed, the model enters without
   its events. The steady state is then the state before the stimuli or between them. A model with one or more
   events of another type (for example a trigger on a species) stays out, with the status `e_state_event`. A
   trigger with a user function or a delay is not timed.
2. **Rate rules.** Each symbol with a rate rule (a floating species, a boundary species or a parameter) is one more
   state variable. Its value is the roadrunner value of the symbol, and its rate is the roadrunner value of
   `symbol'`. A rate rule on a compartment keeps the model out (`e_compartment_rule`). The reduction Q is the K1
   reduction for the species and the identity for the rate rule variables. A boundary species with a rate rule is a
   state, not an input. In family II, a reaction flux acts on the species only (the rows of the rate rule variables
   are zero).

The rest is the code of K1n (`e43`) without a change: rules 1-4 (size 2 to 300 states, the steady state, no negative
species, stability), the Jacobian with two steps (1e-6 and 1e-5), families I and II, the calm test with the noise
floor, F = 10 the main value.

Each model runs in its own process. A model that takes more than 1800 s gets the status `timeout`. (K1-x had no
time limit, and 2 of its models did not stop. The limit is fixed here before the run.) The run uses 2 workers,
because K1-x still uses 2 cores.

## Checks

- **K1e-s.** The synthetic task of K1n (`e43.synthetic`) gives "pass".
- **K1e-s2.** On 20 random models of K1n with the status "ok" (seed 20261214), the new loader gives the same A as the
  loader of K1 (maximum relative difference at most 1e-12) and the same input matrices. "pass" if all 20 agree.
- **K1e-c.** For each model that enters and has rate rules: at the initial state, the rates of the rate rule
  variables as the loader reads them, against a short roadrunner simulation (three steps, 1e-4, 1e-6 and 1e-8 of the
  fastest time scale, the smallest error counts). The model passes if the relative error is at most 0.1. This check
  finds a unit error between the value of a symbol and its rate. "pass" if at least 95 % of these models pass.

If one check fails, K1e-1 to K1e-3 are "invalid".

## Rules (fixed before the run)

| # | Question | Rule |
|---|---|---|
| K1e-1 | What enters? | Descriptive: the status of each model, for each type (events, rates, both), the number of models and of pathways in families I and II, the number of "noise" pathways |
| K1e-2 | Is "calm B" as common as in K1n? | Family I, F = 10, resolved pathways. d = (fraction in K1-e) − (fraction in K1n, 25.9 %). 95 % bootstrap CI of d, 2000 resamples of the models in each set (seed 20261214). "higher" if the CI is above 0, "lower" if it is below 0, "no difference" otherwise. Fewer than 2 models with family I: "too few models" |
| K1e-3 | The two sets together | Descriptive: the pooled fraction of "calm B" (family I, F = 10) over K1n and K1-e, and the number of models with at least one "calm B" pathway |

## Expectation (before the run)

The quick test in the roadmap (not the K1 code) gave about 100 models. We expect fewer, because the rule for events
here is stricter (only timed events) and rules 2-4 remove many models. Among those that enter, we expect a fraction
of "calm B" close to 26 % ("no difference"). This is a guess.

A smoke test on 24 of the 283 models (the loader and the statuses only, no labels) found two code errors before this
text: a roadrunner crash with the moiety analysis (fixed: the rates come from `getValue`) and models without
reactions (fixed: an empty stoichiometry).

## Results

Run of 2026-12-14, 13:25 to 13:55, 2 workers. Code `experiments/e60_k1e.py`, output `cluster_out_k/k1e/` (not in
git), verdicts `results/e60_k1e.json`, log `results/e60_k1e_run.log`. After the run, one code error in `analyze()`
was fixed (it read the files of the checks as model files). The fix does not change a number.

### Checks

| # | Result | Verdict |
|---|---|---|
| K1e-s | The synthetic task of K1n | pass |
| K1e-s2 | 20 of 20 models: the same A (difference 0) and the same input matrices | pass |
| K1e-c | 30 of the 32 models with rate rules that enter pass (93.8 %, the rule asks for 95 %) | **fail** |

**K1e-c fails, so K1e-1 to K1e-3 are "invalid".** The numbers below are descriptive only.

**Post hoc (not a verdict):** the two models that fail are BIOMD0000000450 and BIOMD0000000550. In both, all
compartments have the volume 1, so the unit error that K1e-c looks for cannot occur there. The failures come from the
check itself:
- BIOMD0000000450: the rate rule variables start close to a steady state, with rates of about 1e-3 and a fast
  curvature. The three steps of the check are too long. A shorter step (1e-8 in time units) gives a ratio of 0.9994
  between the simulation and the loader rates.
- BIOMD0000000550: the rates at the initial state are about 1e-17, so they are rounding noise. The check compares
  noise with noise.

### K1e-1: what enters (descriptive, invalid)

| Status | Events only (134) | Rates only (117) | Both (32) | All (283) |
|---|---|---|---|---|
| ok | 43 | 27 | 5 | **75** |
| e_state_event | 26 | - | 16 | 42 |
| e_compartment_rule | - | 2 | 2 | 4 |
| rule1 (load, size) | 4 | 3 | 2 | 9 |
| rule2_steady_state | 39 | 63 | 5 | 107 |
| rule3_negative | 6 | 2 | - | 8 |
| rule4_unstable | 14 | 20 | 2 | 36 |
| timeout (1800 s) | | | | 2 |

The 2 timeouts are BIOMD0000000496 and BIOMD0000000497. 75 models enter, close to the "about 100" of the quick test.
Only 19 of them have family I (boundary species as inputs), and 12 of these have resolved pathways.

- Family I: 1556 pathways, 1541 resolved, 15 "noise".
- Family II: 32 587 pathways, 373 "noise", 16.7 % "calm B" among the resolved ones.

### K1e-2: calm B in family I (descriptive, invalid)

| | Fraction "calm B" | Models |
|---|---|---|
| K1-e | 13.6 % (209 of 1541) | 12 |
| K1n | 25.9 % | 86 |
| d | −12.4 points, 95 % CI [−25.3, +16.4] | |

The rule gives "no difference", but the verdict is invalid. The CI is wide because one model has most of the
pathways: BIOMD0000000571 has 1018 of the 1541 resolved pathways and 3.5 % "calm B". Without it, the fraction is
33 % (173 of 523). Without BIOMD0000000450 (a K1e-c failure, 149 of its 322 pathways are "calm B"), the fraction is
4.9 % (60 of 1219). With 12 models, K1-e cannot give a fraction of its own.

### K1e-3: the two sets together (descriptive, invalid)

98 models with family I, 6271 resolved pathways, 22.9 % "calm B". 62 of the 98 models have at least one "calm B"
pathway.

### What K1-e shows

The new loader works: it gives the K1 numbers again on the K1 models (K1e-s2) and adds 75 models. But few of these
models have signals in family I, so they cannot answer the question about "calm B". The check K1e-c, as written,
was too strict for slow variables near a steady state and for rates at the rounding level.
