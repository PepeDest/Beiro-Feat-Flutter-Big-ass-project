"""Main numbers of paper K from the CSV files. Run it in this folder. Needs only the standard library."""
import csv
from collections import Counter, defaultdict
rd = lambda f: list(csv.DictReader(open(f"data/{f}", encoding="utf-8")))
A = rd("family_I_pathways.csv"); r = [x for x in A if x["unresolved_noise_floor_10"] == "0"]
b = [x for x in r if x["calm_B_noise_floor_10"] == "1"]
print(f"family I: {len(A)} pathways, {len(r)} resolved, calm B {len(b)} ({100*len(b)/len(r):.1f} %), in "
      f"{len({x['model'] for x in b})} of {len({x['model'] for x in A})} models")
B = rd("family_II_by_model.csv"); s = lambda k: sum(int(x[k]) for x in B)
print(f"family II: {s('pathways')} pathways, {s('resolved')} resolved, calm B {100*s('calm_B')/s('resolved'):.1f} %")
D = defaultdict(Counter)
for x in rd("diagram_check_9730.csv"):
    D[x["family"]][x["class_from_signs"], x["calm_B_no_noise_floor"]] += 1
for f, c in sorted(D.items()):
    n = sum(c.values())
    for k in sorted({a for a, _ in c}):
        m = c[k, "0"] + c[k, "1"]; print(f"diagram, family {f}, {k}: {m} ({100*m/n:.1f} %), calm B {c[k, '1']} ({100*c[k, '1']/m:.1f} %)")
P = [x for x in rd("petab_models.csv") if x["valid_samples"] and int(x["valid_samples"]) >= 50 and x["simulator_check"] == "pass"]
t = lambda k: sum(int(x[k] or 0) for x in P)
print(f"PEtab: {len(P)} problems count, calm B at the best fit {t('calm_B_best_fit')}, robust B {t('robust_B')}, robust and clear B {t('robust_clear_B')}")
