"""Main numbers of paper D from the CSV files. Run it in this folder. Needs numpy."""
import csv, math
from collections import defaultdict
import numpy as np
rd = lambda f: list(csv.DictReader(open(f"data/{f}", encoding="utf-8")))
cur = defaultdict(list)
for r in rd("forager_curves.csv"):
    cur[float(r["v"]), float(r["R"])].append((float(r["eta"]), float(r["mean_life"])))
for (v, R), c in sorted(cur.items()):
    c = np.array(sorted(c)); e, V = c.T
    k = e < 0.15
    best = min((np.linalg.lstsq(np.c_[np.ones(k.sum()), e[k], np.maximum(e[k] - b, 0)], V[k], rcond=None)[1][0], b)
               for b in np.linspace(0.005, 0.145, 1401))[1]
    print(f"forager v={v:g} R={R:g}: F_free={(V[-1]-.5)/(V[0]-.5):.3f}  threshold fit={best:.4f}  Eq.(4)={math.asin(1/R)/math.pi:.4f}")
m = {(r["graph"], r["kind"], float(r["coupling"]), float(r["eta"])): float(r["mean_r"]) for r in rd("kuramoto_means.csv")}
for gr in ("fc", "poisson", "sf"):
    K = sorted({k[2] for k in m if k[0] == gr})
    none = {k[2]: x for k, x in m.items() if k[0] == gr and k[1] == "no_agent"}
    E = {h: np.array([1 - m[gr, "agent", k, h] / none[k] for k in K]) for h in (0.0, 1.0)}
    a = np.array(K) >= 2.5
    s = f"  range K>=2.5: E(0)={E[0.][a].mean():.4f} E(1)={E[1.][a].mean():.4f}" if gr == "fc" else ""
    print(f"Kuramoto {gr}: F_free={E[1.].mean()/E[0.].mean():.3f}{s}")
