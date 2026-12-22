"""SG post hoc check of the labels (NOT a rule, docs/SG.md). SG uses the first labels of K1, with no noise floor.
This script gives the same classes with the labels of K1n (noise floor F = 10, the labels of paper KP).

    python experiments/e84_sg_labels_posthoc.py        -> results/e84_sg_labels_posthoc.json
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, HERE.as_posix())
import e84_sg_posthoc as ph

K1N = HERE.parent / "cluster_out_k" / "k1n"


def reachable(J, b, o):
    """True if a directed path goes from an entry node (b != 0) to o, with an edge for each J != 0."""
    seen = set(np.nonzero(b)[0].tolist())
    stack = list(seen)
    while stack:
        w = stack.pop()
        for v in np.nonzero(J[:, w])[0].tolist():
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return o in seen


def main():
    labels, out = {}, dict(classes={}, violations=[], k_identically_zero=[])
    for mid, fam, r in ph.rows():
        if (mid, fam) not in labels:
            F = json.loads((K1N / f"k1n_{mid}.json").read_text())["result"]["fam" + fam]
            labels[mid, fam] = {(o, i): (int(c), int(n))
                                for o, i, c, n in zip(F["out"], F["inp"], F["calm_10"], F["noise_10"])}
        calm, noise = labels[mid, fam][r["out"], r["inp"]]
        t = out["classes"].setdefault(fam, {}).setdefault(
            r["cls"], dict(n=0, calm_B_K1=0, n_resolved_F10=0, calm_B_F10=0))
        t["n"] += 1
        t["calm_B_K1"] += int(r["calm_B"])
        t["n_resolved_F10"] += 1 - noise
        t["calm_B_F10"] += calm * (1 - noise)
        row = dict(id=mid, fam=fam, out=r["out"], inp=r["inp"], calm_B_K1=int(r["calm_B"]), calm_B_F10=calm,
                   noise_F10=noise)
        if r["cls"] == "coherent" and r["calm_B"]:
            out["violations"].append(row)
        if r["cls"] == "no path":
            J, B, _ = ph.mats(mid, fam)
            if not reachable(J, B[:, r["inp"]], r["out"]):
                out["k_identically_zero"].append(row)
    (HERE.parent / "results" / "e84_sg_labels_posthoc.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
