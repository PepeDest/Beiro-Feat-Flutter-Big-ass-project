"""Post-hoc check after J1-r (docs/J.md, J1-r results). Not a rule of J1-r.

J1d-r (5) asks for answers with R_TT <= 0 exactly. In e33b, 126 answers have R_TT from 1e-17 to 1.5e-15: the mix of
feasible atoms adds round-off. This script solves these (system, class) pairs again with the same seeds, moves the
answer into the feasible set with FW.fix, and gives the change of U. So we know whether the values are upper bounds
from points that are feasible in exact arithmetic on the grid.

    python experiments/e33c_j1_fix_check.py
    python experiments/e33c_j1_fix_check.py --summary   # only the summary, from the stored rows

The first run tested 0 <= Re H also in class A, which is wrong (class A allows |H| <= 1). The summary is now made again
from the stored rows with the correct test.
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import e31_h_energy as e31  # noqa: E402
import e33_j1_used_flow as e33  # noqa: E402
import e33b_j1_fw as fb  # noqa: E402

RES = Path(__file__).parent.parent / "results"


def one(args):
    fam, i, cls = args
    sp = e33.Spec(fb.system(fam, i), e31.Grid(**fb.GRID))
    fw = fb.FW(sp, cls)
    r, H = fw.solve(np.random.default_rng([3311, ord(fam), i, ord(cls)]))
    H2 = fw.fix(H)
    U2 = float(sp.l_of(H2 - 1.0)) - fw.l0
    return dict(fam=fam, i=i, cls=cls, U=r["U"], rtt=fw.slack(H), U_fixed=U2, rtt_fixed=fw.slack(H2),
                max_abs_H_fixed=float(np.abs(H2).max()), min_re_H_fixed=float(np.real(H2).min()))


def box_ok(o):
    """|H| <= 1 in both classes, and 0 <= H in class Z (as in e33b)."""
    return o["max_abs_H_fixed"] <= 1 + 1e-12 and (o["cls"] == "A" or o["min_re_H_fixed"] >= -1e-12)


def summary(out, old, t):
    return dict(n=len(out), max_diff_rerun=max(abs(o["U"] - old[(o["fam"], o["i"])][o["cls"]]["U"]) for o in out),
                max_abs_change=max(abs(o["U_fixed"] - o["U"]) for o in out),
                max_rel_change=max(abs(o["U_fixed"] - o["U"]) / max(abs(o["U"]), 1e-300) for o in out),
                n_sign_change=sum(1 for o in out if (o["U"] < 0) != (o["U_fixed"] < 0)),
                max_rtt_fixed=max(o["rtt_fixed"] for o in out),
                box_ok=all(box_ok(o) for o in out), time_s=t)


def main():
    t0 = time.time()
    rows = json.load(open(RES / "e33b_j1_fw.json"))["rows"]
    old = {(r["fam"], r["i"]): r for r in rows}
    if "--summary" in sys.argv:          # the summary again from the stored rows, no new solves
        d = json.load(open(RES / "e33c_j1_fix_check.json"))
        out, t = d["rows"], d["results"]["time_s"]
    else:
        jobs = [(r["fam"], r["i"], c) for r in rows for c in ("A", "Z") if r[c]["rtt"] > 0]
        with ProcessPoolExecutor(4) as ex:
            out = list(ex.map(one, jobs, chunksize=1))
        t = time.time() - t0
    res = summary(out, old, t)
    (RES / "e33c_j1_fix_check.json").write_text(json.dumps(dict(results=res, rows=out), indent=1), encoding="utf-8")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
