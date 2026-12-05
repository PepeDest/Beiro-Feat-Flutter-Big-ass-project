# E34: the used flow U_C on the controls of semcontrols (docs/J.md, J2)

| Rule | Verdict |
|---|---|
| J2a | pass |
| J2b | pass |
| J2c | pass |
| J2d | pass |
| J2e | pass |
| J2f | pass |
| J2g | pass |

```
{
 "J2a": {
  "max_dev_vs_J1": 0.0,
  "max_rel_dev_l1": 1.2451928594249802e-12
 },
 "J2b": {
  "min_l": 0.021219687175590286
 },
 "J2c": {
  "min_margin": 6.227803004621094
 },
 "J2d": {
  "known": "0 without feedback",
  "n": 400,
  "max_abs": 0.0,
  "frac_zero": 1.0,
  "verdict": "pass"
 },
 "J2e": {
  "c1": {
   "known": "intact above no feedback",
   "n": 395,
   "frac": 0.9848101265822785,
   "ci": [
    0.9721518987341772,
    0.9949367088607595
   ],
   "verdict": "pass"
  },
  "all_400": {
   "known": "intact above no feedback",
   "n": 400,
   "frac": 0.985,
   "ci": [
    0.9724375000000001,
    0.995
   ],
   "verdict": "pass"
  }
 },
 "J2f": {
  "known": "0 when the environment only reads the agent",
  "n": 200,
  "max_abs": 0.0,
  "frac_zero": 1.0,
  "verdict": "pass",
  "n_zero_channel": 200
 },
 "J2g": {
  "returncode": 0,
  "tail": "18 passed in 11.71s"
 },
 "J2h": {
  "n": 400,
  "n_negative": 0,
  "U_over_l0": [
   0.0,
   0.0,
   0.0
  ],
  "n_l1_minus_l0_positive": 400,
  "l1_minus_l0": [
   0.11722677876134552,
   0.0012646350626069336,
   3.91772518915127
  ],
  "n_min_at_p0": 400
 },
 "J2i": {
  "homeostat_zero": "pass",
  "homeostat_order": "pass",
  "reader_zero": "pass",
  "rocks_order": "n/a",
  "order_frac_c1": 0.9848101265822785,
  "order_ci_c1": [
   0.9721518987341772,
   0.9949367088607595
  ]
 },
 "time_s": 212.99116396903992
}
```