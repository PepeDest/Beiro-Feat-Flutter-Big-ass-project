"""Post-hoc look at the K1b, K1c and K1d failures (not a rule)."""
import json, pathlib, sys
import numpy as np

out = pathlib.Path(sys.argv[1]) / "k1"
ok = []
for f in out.glob("k1_BIOMD*.json"):
    m = json.loads(f.read_text())["result"]
    if m["status"] == "ok":
        ok.append(m)
print("models ok", len(ok))

dev = np.array([np.inf if m["k1b_dev"] is None else m["k1b_dev"] for m in ok])
print("K1b dev quantiles", np.quantile(dev[np.isfinite(dev)], [0.5, 0.8, 0.9, 0.95, 0.99]))
print("K1b none", int(np.sum(~np.isfinite(dev))))
for t in (1e-4, 1e-3, 1e-2, 1e-1, 1):
    print(f"  dev <= {t:g}: {int(np.sum(dev <= t))}")
errs = [m.get("k1b_error") for m in ok if m["k1b_dev"] is None]
print("K1b errors", errs[:5])

rows = []
for m in ok:
    for fam in ("famI", "famII"):
        if fam in m:
            for c in m[fam].get("checks_v", []):
                rows.append((m["id"], fam, m["k1b_dev"], c))
e = np.array([c["k1c_err"] for *_, c in rows])
print("K1c points", len(e))
for t in (1e-12, 1e-9, 1e-6, 1e-3, 1e-1, 1):
    print(f"  err <= {t:g}: {int(np.sum(e <= t))}")
bad = [(mid, fam, d, c["k1c_err"]) for mid, fam, d, c in rows if c["k1c_err"] > 1e-6]
bad_models = sorted({b[0] for b in bad})
print("K1c bad points", len(bad), "in models", len(bad_models))
print("K1c bad models", bad_models[:40])
dv = {m["id"]: m["k1b_dev"] for m in ok}
print("K1c bad models with K1b flag", sum(1 for b in bad_models if dv[b] is None or dv[b] > 1e-4))
ok_models = [m["id"] for m in ok if all(c["k1c_err"] <= 1e-6 for fam in ("famI", "famII") if fam in m for c in m[fam].get("checks_v", []))]
print("models with all K1c points ok", len(ok_models))

print("K1d failures")
for mid, fam, d, c in rows:
    if "k1d_ok" in c and not c["k1d_ok"]:
        print(" ", mid, fam, "label", c["label"], "worst", c.get("k1d_worst"), "k1c_err", c["k1c_err"], "k1b_dev", d)
