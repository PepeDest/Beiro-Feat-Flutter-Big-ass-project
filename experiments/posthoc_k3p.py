"""Post hoc check of K3p-2 (not a rule, written after the run of e49b_k3p.py on 2026-12-12).

K3p-1 gives "wasted" at f = 1 with a small margin (min Phi = -0.0068 against Phi(0) = 1.42), but the SDP gives
e_N(0) = 1.0000. This script asks if the SDP sees the waste when the margin is larger: e_N(0) of the main case at
f = 1.5 and f = 2, with the same N and step. It also gives the label margin min Phi / Phi(0) at each f.
"""
import json, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e49b_k3p as m                                         # noqa: E402
import e49_k3 as k3                                          # noqa: E402

W = m.world(*m.MAIN)
out = []
for f in (1.0, 1.5, 2.0):
    lab = m.label(W, f)
    row = dict(f=f, label=lab["label"], margin=lab["Phi_min"] / lab["Phi0"])
    if f != 1.0:
        r = k3.solve(W, f)
        row.update(e=r["e"], wasted=1 - r["e"], sec=r["sec"], status=r["status"])
    out.append(row)
    print(row, flush=True)
(HERE.parent / "results" / "e49b_k3p_posthoc.json").write_text(json.dumps(out, indent=1))
