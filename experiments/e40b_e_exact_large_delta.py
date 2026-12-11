"""Paper E, a check after the data (not a pre-registered rule): the exact causal optimum e_C(delta) of e40 for the
losses delta = 0.2 to 0.5, and its gap to (1 - delta)^2.

The rule E7 (docs/E2.md) saved delta up to 0.2 only. The figure of paper E and its text ("within 2.5 % of (1 - delta)^2
for delta <= 0.5") use delta up to 0.5. This script writes those values to a result file.

    python experiments/e40b_e_exact_large_delta.py
"""
import json, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e30_e_coli as e30                                     # noqa: E402
import e40_e_exact as e40                                    # noqa: E402

DELTAS = [0.2, 0.3, 0.4, 0.5]


def main():
    p = e40.central()
    g = e30.Grid()
    rows = []
    for d in DELTAS:
        e = float(e40.e_exact(p, d, g)[0])
        ref = (1 - d) ** 2
        rows.append(dict(delta=d, eC_exact=e, gain_reduction=ref, rel_gap=(ref - e) / ref))
    out = dict(note="check after the data, not a rule (paper E, the 2.5 % claim)", rows=rows,
               max_rel_gap=max(r["rel_gap"] for r in rows))
    path = e40.RES / "e40b_e_exact_large_delta.json"
    path.write_text(json.dumps(out, indent=1))
    for r in rows:
        print(f"delta {r['delta']:.1f}  e_C {r['eC_exact']:.4f}  (1-delta)^2 {r['gain_reduction']:.4f}  gap {100 * r['rel_gap']:.2f} %")
    print("wrote", path)


if __name__ == "__main__":
    main()
