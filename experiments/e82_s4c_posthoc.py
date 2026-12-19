"""S4C post hoc checks (not rules). Written after the main run. Output: results/e82_s4c_posthoc.{json,txt}.

1. The fraction "unusable" (the sign of V(1) is not clear) by group, with the two-level bootstrap of S4C-1.
2. Kernel shape by group and by natural label: the ratio sum(k) / max|k|, the peak lag, and the relative size of
   V(1), w0 / sum_j c_j |K~(r_j)|.
3. The witness gain of the "wasted" units.
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from e82_s4_brain import C_W, OUT, RES, RPOW, SEED  # noqa: E402

G3 = ("LGd", "VISp", "HVA")


def load():
    by_mouse, allu = {}, []
    for fp in sorted(OUT.glob("*.json")):
        r = json.loads(fp.read_text())
        m = r["session"].split("_")[0]
        inc = [d for d in r["units"] if d["included"]]
        for d in inc:
            d["mouse"] = m
            k = np.array(d["k"])
            kt = RPOW @ k
            d["w0_rel"] = float(abs((C_W["C1"] * kt).sum()) / (C_W["C1"] * np.abs(kt)).sum())
        allu += inc
        by_mouse[m] = {g: [d for d in inc if d["group"] == g] for g in G3}
        by_mouse[m] = {g: v for g, v in by_mouse[m].items() if v}
    return by_mouse, allu


def boot_frac(by_mouse, pred, rng, nb=2000):
    mice = list(by_mouse)
    def frac(sample):
        p = {}
        for g in G3:
            us = [d for s in sample for d in s.get(g, [])]
            p[g] = np.mean([pred(d) for d in us]) if us else np.nan
        return p
    p0 = frac([by_mouse[m] for m in mice])
    bs = []
    for _ in range(nb):
        sample = []
        for mi in rng.choice(len(mice), len(mice)):
            bm = by_mouse[mice[mi]]
            sample.append({g: [v[i] for i in rng.integers(0, len(v), len(v))] for g, v in bm.items()})
        p = frac(sample)
        bs.append((p["VISp"] - p["LGd"], p["HVA"] - p["VISp"], p["HVA"] - p["LGd"]))
    bs = np.array(bs)
    ci = {n: np.nanpercentile(bs[:, i], [2.5, 97.5]).round(3).tolist() for i, n in enumerate(("D1", "D2", "HVA-LGd"))}
    return {g: round(float(p0[g]), 3) for g in G3}, ci


def med(x):
    return [round(float(np.median(x)), 3), round(float(np.percentile(x, 25)), 3), round(float(np.percentile(x, 75)), 3)] \
        if len(x) else None


def main():
    by_mouse, allu = load()
    rng = np.random.default_rng(SEED + 3)
    out = {}
    p, ci = boot_frac(by_mouse, lambda d: d["C1"]["label"] == "unusable", rng)
    out["1_unusable_C1"] = dict(fraction=p, CI=ci)
    out["2_by_group"] = {g: dict(n=sum(d["group"] == g for d in allu),
                                 sum_ratio=med([d["sum_ratio"] for d in allu if d["group"] == g]),
                                 peak_lag=med([d["peak_lag"] for d in allu if d["group"] == g]),
                                 w0_rel=med([d["w0_rel"] for d in allu if d["group"] == g]))
                         for g in ("LGd", "VISp", "HVA", "LP", "SC")}
    out["2_by_label_C1"] = {l: dict(n=sum(d["C1"]["label"] == l for d in allu),
                                    sum_ratio=med([d["sum_ratio"] for d in allu if d["C1"]["label"] == l]),
                                    w0_rel=med([d["w0_rel"] for d in allu if d["C1"]["label"] == l]))
                            for l in ("wasted", "every bit counts", "unresolved", "unusable")}
    wg = [d["C1"]["witness_gain"] for d in allu if d["C1"]["label"] == "wasted"]
    out["3_witness_C1"] = dict(n=len(wg), gains=sorted(round(g, 4) for g in wg))
    (RES / "e82_s4c_posthoc.json").write_text(json.dumps(out, indent=1))
    txt = json.dumps(out, indent=1)
    (RES / "e82_s4c_posthoc.txt").write_text(txt)
    print(txt)


if __name__ == "__main__":
    main()
