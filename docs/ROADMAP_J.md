# Roadmap J: a used-information measure with a thermodynamic price

Written 2026-12-01. Each step writes its rules in `docs/J.md` before its runs.

## Why
Niche I shows that no published score passes our negative controls. Niche H shows why the observed semantic information
has no thermodynamic price: it is a part of the transfer entropy, and the second law prices the learning rate, which can
be much smaller (H3). Niche J builds a measure of used information on the learning rate, proves its price, and then
tests it in large ensembles.

## Steps
| Step | Work | Where | Done when |
|---|---|---|---|
| J1 | Define the used flow U (the smallest extra learning rate that keeps the viability). Prove U ≤ heat of the agent. Compute U in three classes of interventions on the 2400 linear systems of niche H | This PC | Pre-registered rules and results |
| J2 | U on the controls of `semcontrols` (homeostat, reader, rocks). Add U to the package | This PC | Pre-registered rules and results |
| J3 | One million random chemical reaction networks in a fluctuating environment: U, heat and survival. When does chemistry start to use information, and what does it cost? | Cluster | Pre-registered rules and results |
| J4 | Agents that evolve in changing environments: does U rise before fitness, and does it predict fitness in new environments? | Cluster | Pre-registered rules and results |

J3 and J4 start only if J1 and J2 pass. J3 and J4 get their own rules after J2.

## Risks
- The theorem of J1 can be weak (true but not tight). Then J1 reports how tight it is.
- The learning rate has known problems as a measure of sensing (BrittainJonesOuldridge17). J1 uses a difference of
  learning rates under an intervention, and J2 tests it on the controls.
- The hours of J3 and J4 are estimates. With 16 cores, J3 needs about 3 days.
