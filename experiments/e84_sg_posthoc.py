"""SG post hoc checks (NOT rules, labelled post hoc in docs/SG.md). Run after both stages.

1. The 8 violations ("coherent" with the K1 label "calm B"): K(sigma) on the grid from the same J and b, the size of
   the part with the other sign, and the class with edge threshold 0 (limit 30 s).
2. All pathways "coherent" or "no path": the class again with edge threshold 0 (limit 3 s). A table of the changes.
Output: results/e84_sg_posthoc.json
"""
import json
import sys
import time

import numpy as np

sys.path.insert(0, __import__("pathlib").Path(__file__).resolve().parent.as_posix())
import e84_sg_wiring as m


def rows():
    over = {}
    for f in sorted(m.SG2DIR.glob("BIOMD*.json")):
        d = json.loads(f.read_text())
        for r in d.get("rows", []):
            over[(d["id"], d["fam"], r["out"], r["inp"])] = r
    for f in m.stage1_files():
        d = json.loads(f.read_text())
        if d["status"] != "ok":
            continue
        for r in d["rows"]:
            yield d["id"], d["fam"], over.get((d["id"], d["fam"], r["out"], r["inp"]), r)


def mats(mid, fam, cache={}):
    if mid not in cache:
        z = np.load(m.MATS / f"{mid}.npz")
        cache[mid] = dict(J=z["J"], BI=z["BI"], Nc=z["Nc"], r=float(z["r"]))
    c = cache[mid]
    return c["J"], (c["BI"] if fam == "I" else c["Nc"]), c["r"]


def main():
    allrows = list(rows())
    out = dict(violations=[], threshold0={})
    for mid, fam, r in allrows:
        if r["cls"] == "coherent" and r["calm_B"]:
            J, B, rr = mats(mid, fam)
            b = B[:, r["inp"]]
            K = m.ktf(J, b, r["out"], m.GRID)
            big = np.abs(K).max()
            main_sign = np.sign(K[np.argmax(np.abs(K))])
            other = np.abs(K[np.sign(K) == -main_sign]).max() if (np.sign(K) == -main_sign).any() else 0.0
            c0, _ = m.classify(J, b, r["out"], rr, tol=0.0, max_sec=30.0)
            out["violations"].append(dict(id=mid, fam=fam, out=r["out"], inp=r["inp"], max_abs_K=float(big),
                                          other_sign_max_rel=float(other / big) if big else None, class_tol0=c0))
    for fam in ("I", "II"):
        trans = {}
        t0 = time.time()
        for mid, fam2, r in allrows:
            if fam2 != fam or r["cls"] not in ("coherent", "no path"):
                continue
            J, B, rr = mats(mid, fam)
            c0, det = m.classify(J, B[:, r["inp"]], r["out"], rr, tol=0.0, max_sec=3.0)
            key = f"{r['cls']} -> {c0}"
            t = trans.setdefault(key, dict(n=0, calm_B=0))
            t["n"] += 1
            t["calm_B"] += int(r["calm_B"])
        out["threshold0"][f"family_{fam}"] = dict(transitions=trans, sec=time.time() - t0)
    (m.RES / "e84_sg_posthoc.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
