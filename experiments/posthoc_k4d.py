"""Post-hoc check of K4d (docs/K4d.md), written after the run. NOT a pre-registered rule.

The only "calm B" group mean (Pam3CSK4 10 ng/ml) and the "unresolved" poly(I:C) means have a small dip below the start
in the first 30 min, before a late rise. Is the dip in the raw data, or does it come from the drift correction?
For these groups and for the controls: the mean of y(t) - y(0) at 0 to 60 min, the drift d(t), and the group label
again with no drift correction and with the baseline as the mean of the first two frames.

    python experiments/posthoc_k4d.py
"""
import json, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e52_k4d as k  # noqa: E402


def main():
    D = k.load()
    T, lam = k.GRIDS["main"]
    rng = np.random.default_rng(1)
    ctrl = np.flatnonzero(D["lig"] == "none")
    d, _ = k.drift(D["Y"], ctrl, T)
    out = dict(drift_0_60=[round(float(x), 4) for x in d[:13]])
    for l, z in (("Pam3CSK", "x10"), ("polyIC", "x10"), ("polyIC", "x33"), ("polyIC", "x100"), ("none", "x0")):
        idx = np.flatnonzero((D["lig"] == l) & (D["dose"] == z))
        W = np.array([w for w in (k.prep(D["Y"][i], T) for i in idx) if w is not None])
        raw = (W - W[:, :1]).mean(0)
        item = dict(n=len(W), raw_0_60=[round(float(x), 4) for x in raw[:13]])
        for name, R in (("no_drift", W - W[:, :1]), ("two_frames", W - 0.5 * (W[:, :1] + W[:, 1:2]) - d),
                        ("drift", W - W[:, :1] - d)):
            m = k.label_mean(R, lam, rng)
            item[name] = dict(label=m["label"], frac_change=m["frac_change"])
        out[f"{l}|{z}"] = item
    (HERE.parent / "results" / "e52_k4d_posthoc.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
