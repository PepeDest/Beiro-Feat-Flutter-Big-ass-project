"""Main numbers of paper F from the CSV files. Run it in this folder. Needs numpy."""
import csv
import numpy as np
R = list(csv.DictReader(open("data/units_840_scores.csv", encoding="utf-8")))
keys = list(R[0])[6:]
seed = np.array([int(r["seed"]) for r in R]); rock = np.array([r["kind"] == "rock" for r in R])
lv = np.log([float(r["life_V"]) for r in R])
def auc(x, s):
    i = seed == s; q = np.quantile(lv[i], [1/3, 2/3]); b = np.searchsorted(q, lv[i], side="right"); a = []
    for t in range(3):
        u, v = x[i][(b == t) & rock[i]], x[i][(b == t) & ~rock[i]]
        if len(u) >= 5 and len(v) >= 5:
            d = u[:, None] - v[None]; a.append((d > 0).mean() + 0.5 * (d == 0).mean())
    return np.mean(a) if len(a) >= 2 else np.nan
rng = np.random.default_rng(0); idx = rng.integers(0, 7, (10000, 7)); n = dict(passes=0, rocks_higher=0, no_difference=0)
for k in keys:
    x = np.array([float(r[k]) for r in R]); a = np.array([auc(x, s) for s in sorted(set(seed))])
    lo, hi = np.quantile(a[idx].mean(1), [0.025, 0.975])
    c = "passes" if hi < 0.5 else "rocks_higher" if lo > 0.5 else "no_difference"; n[c] += 1
    if c == "passes" or k == "js_40_small_chi3_tau_sub":
        print(f"{k}: AUC {a.mean():.3f} [{lo:.3f}, {hi:.3f}] {c}")
print(n)
F = list(csv.DictReader(open("data/filled_cells_840.csv", encoding="utf-8")))
for c in ("filled_cells_80", "bias_js_80"):
    print(c, {k: float(np.median([float(r[c]) for r in F if r["kind"] == k])) for k in ("rock", "osc", "oscillator") if any(r["kind"] == k for r in F)})
