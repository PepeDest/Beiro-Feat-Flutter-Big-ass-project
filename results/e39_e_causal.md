# E39: causal garblings of the E. coli pathway (niche E, part 2)

Rules: docs/E2.md.

V(1): grid 2.6925738e-04, formula g² a_v K̂(λ) 2.6925749e-04.

| Rule | Value | Verdict |
|---|---|---|
| E4a | max relative difference 5.16e-12 (median 1.06e-17), 1000 filters | pass |
| E4b | feasible random causal filters: 0 of 100000 (near the identity: 0). Max abs(H) on the grid: 1.0000 | pass |
| E4c | draws with K̂(λ) ≤ 0: τ1 = 0.05 s: 0, τ1 = 0.22 s: 0 (of 10000) | pass |
| E5c | pure gain within 1 % of the best family member for all δ | yes |
| E6a | e_C < 0.99 for at least one Ω | yes |

## E5: information needed for a drift loss δ

| δ | e_A | e_Z | e_C (families) | best family member | (1 − δ)² |
|---|---|---|---|---|---|
| 0.001 | 0.0861 | 0.4305 | 0.9980 | gain p=0.999 | 0.9980 |
| 0.01 | 0.0845 | 0.3715 | 0.9801 | gain p=0.99 | 0.9801 |
| 0.05 | 0.0777 | 0.2477 | 0.9007 | lead-lag a=0.144 b=0.138 c=0.9848 | 0.9025 |
| 0.1 | 0.0697 | 0.1782 | 0.8059 | lead-lag a=0.191 b=0.169 c=0.9996 | 0.8100 |
| 0.2 | 0.0551 | 0.1108 | 0.6338 | lead-lag a=0.113 b=0.0886 c=1 | 0.6400 |

## E6: oscillating signal C(τ) = e^{−λ|τ|} cos(Ωτ)

| Ω (rad/s) | arg K̂(λ+iΩ) | V(1) grid / formula | e_A | e_Z | e_C (δ = 0) | best family member |
|---|---|---|---|---|---|---|
| 0.5 | -0.503 | 1.000000 | 0.0662 | 0.3864 | 1.0000 | gain p=1 |
| 1 | -0.852 | 1.000000 | 0.0374 | 0.2418 | 0.8658 | lead-lag a=1e+03 b=3.64 c=0.9993 |
| 2 | -1.217 | 1.000000 | 0.0103 | 0.0339 | 0.2325 | lead-lag a=1e+03 b=0.264 c=0.8987 |
| 5 | -1.615 | 1.000003 | 0.0000 | 0.0000 | 0.0030 | lead-lag a=1e+03 b=0.0298 c=-0.3214 |

Time 2663 s.
