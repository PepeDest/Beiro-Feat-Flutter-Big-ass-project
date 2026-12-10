"""Post-hoc look at the K5f failures (not a rule): the p, theta and the label margin of the 104 networks."""
import json, glob, pathlib, sys
import numpy as np

out_dir, j3n_dir = pathlib.Path(sys.argv[1]), sys.argv[2]
net = {}
for f in glob.glob(str(pathlib.Path(j3n_dir) / "*.json")):
    for r in json.load(open(f))["result"]:
        net[r["k"]] = r
k3 = [r for f in sorted((out_dir / "k5j3").glob("*.json")) for r in json.loads(f.read_text())["result"]]
use = [r for r in k3 if r.get("ok") and not r.get("zero_channel") and net.get(r["k"], {}).get("helpful")]
a3 = [r for r in use if r["label"] == "a"]
bad = [r for r in a3 if not (net[r["k"]]["p"] is not None and net[r["k"]]["p"] >= 1 - 1e-9 and net[r["k"]]["theta"] <= 1e-9)]
print("keys of a k5j3 row", sorted(bad[0].keys()))
p = np.array([np.nan if net[r["k"]]["p"] is None else net[r["k"]]["p"] for r in bad])
th = np.array([net[r["k"]]["theta"] for r in bad])
print("n bad", len(bad), "p None", int(np.isnan(p).sum()))
print("1 - p quantiles", np.nanquantile(1 - p, [0, 0.25, 0.5, 0.75, 1]))
print("theta quantiles", np.quantile(th, [0, 0.25, 0.5, 0.75, 1]))
gain = np.array([(net[r["k"]]["l1"] - net[r["k"]]["U"] - net[r["k"]]["l0"]) / net[r["k"]]["l1"] for r in bad])
print("relative gain of J3 optimum over H=1, quantiles", np.quantile(gain, [0, 0.25, 0.5, 0.75, 1]))
gain_all = np.array([(net[r["k"]]["l1"] - net[r["k"]]["U"] - net[r["k"]]["l0"]) / net[r["k"]]["l1"] for r in a3])
print("same for all case (a)", np.quantile(gain_all, [0, 0.5, 0.99, 1]))
for key in ("phi_min_n", "margin", "min_phi"):
    if key in bad[0]:
        v = np.array([r[key] for r in bad])
        print(key, np.quantile(v, [0, 0.5, 1]))
for r in bad[:5]:
    n = net[r["k"]]
    print(r["k"], "p", n["p"], "theta", n["theta"], "U", n["U"], "l1", n["l1"], "l0", n["l0"], "lmin", n["l_min"])
rel = lambda rows: np.array([r["phi_min"] / r["scale"] for r in rows])
print("phi_min/scale bad", np.quantile(rel(bad), [0, 0.1, 0.5, 0.9, 1]))
print("phi_min/scale all a", np.quantile(rel(a3), [0, 0.001, 0.01, 0.1, 0.5]))
print("bad with phi_min/scale < 1e-6:", int(np.sum(rel(bad) < 1e-6)), " all a:", int(np.sum(rel(a3) < 1e-6)))
print("bad with gain > 1e-2:", int(np.sum(gain > 1e-2)), " > 1e-1:", int(np.sum(gain > 1e-1)))
print("p == 1:", int(np.sum(p >= 1 - 1e-9)), " theta median for p==1:", np.median(th[p >= 1 - 1e-9]), " gain<1e-2:", int(np.sum(gain < 1e-2)))
