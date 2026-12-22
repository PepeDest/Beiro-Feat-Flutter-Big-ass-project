"""Post hoc check of paper D (2026-12-23, NOT a rule): where does the Kuramoto viability V come from?

V is the mean efficacy over all couplings. Below the critical coupling the network does not synchronize, and the order
parameter r is only finite-size noise. This script splits V and F_free at K_c (1.564) and at 2.5 for the fully
connected graph, and at sigma = 0.5 for the two sparse graphs.

    python experiments/e27b_d_ffree_range_posthoc.py     -> results/e27b_d_ffree_range_posthoc.json
"""
import json
import pathlib

import numpy as np

RES = pathlib.Path(__file__).resolve().parents[1] / "results"


def main():
    d2 = json.loads((RES / "e27_d_rochester.json").read_text())["d2"]
    out = {}
    for name, x in d2.items():
        k, e = np.array(x["K"]), np.array(x["E"])
        for cut in ((x["Kc"], 2.5) if name == "fc" else (0.5,)):
            lo = k < cut
            out[f"{name}_cut{cut:.3f}"] = dict(
                share_of_V_below=float(e[lo, 0].sum() / e[:, 0].sum()),
                F_free_below=float(e[lo, -1].mean() / e[lo, 0].mean()),
                F_free_above=float(e[~lo, -1].mean() / e[~lo, 0].mean()))
    (RES / "e27b_d_ffree_range_posthoc.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
