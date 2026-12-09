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

## Update 2026-12-05
J1 passes for class C, J1-r stops classes A and Z, and J2 passes. So J3 and J4 start, for class C only. The two
external machines are free for one week, so J3 and J4 go in one cluster run. The rules, the sizes and the time are in
`docs/J.md` (J3 and J4). The run needs about 600 core-hours, about 38 hours on 2 machines with 8 cores each.

Second update 2026-12-05 (before the run). The machines are free for two weeks. j3s simulates 500 000 networks, and
J4c adds chemical networks that evolve (the nonlinear version of J4). The run needs about 2100 core-hours, about 5.6
days on the 2 machines.

Third update 2026-12-06 (before the run). Four nodes of a PBS cluster, with 72 cores each, are free. The run goes on
them in 8 jobs, about 4 hours for each job. The tasks and the rules do not change.

Results 2026-12-09. The cluster run is done. U_C predicts the survival value of the sensor in random chemical
networks (J3h, rho = 0.70), much better than l(1) - l(0) and I(X; h). In evolution (J4, J4c), U_C does not predict the
fitness in new environments. Three checks fail as written (J3a, J3d, J4c-a). The checks after the data show the cause:
a weak check value and 26 NaN values, not an error in U_C. The details are in `docs/J.md`.
