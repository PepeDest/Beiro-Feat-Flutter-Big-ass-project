"""Second post hoc check of K3p-2 (not a rule; asked by the user on 2026-12-12, written before this run).

K3p-1 gives "wasted" for the main case (confined, variant A, k = 3) at f = 1, but the SDP with a window of 6 s gives
e_N(0) = 1.0000. Two checks:

1. The SDP with a longer window, at f = 1: N = 120 with a step of 0.1 s (12 s) and of 0.2 s (24 s). The negative band
   of Phi is at 1.08 to 1.69 rad/s, far below the Nyquist frequencies (31 and 16 rad/s).
2. A bound with no window. For a continuous all-pass witness H_w(s) = (s^2 - eps s + t0^2) / (s^2 + eps s + t0^2)
   (|H_w| = 1, causal), with V(H_w) > V(1), the filter c H_w with c = V(1) / V(H_w) keeps V and has |H| = c < 1. Its
   information is c^2 times that of H = 1. So e_C <= (V(1) / V(H_w))^2, and 1 - c^2 is a lower bound of the waste.
   Grid: t0 on 61 values in [0.8, 2.2] rad/s, eps on 61 log-spaced values in [1e-3, 3] rad/s. Also at f = 1.5, 2, 3.

    python experiments/posthoc_k3p_long.py
"""
import json, pathlib, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e49b_k3p as m                                         # noqa: E402
import e49_k3 as k3                                          # noqa: E402

W = m.world(*m.MAIN)
OUT = HERE.parent / "results" / "e49b_k3p_posthoc_long.json"
out = dict(witness=[], sdp=[])


def V(H, f):
    return k3.V_closed(W, H, lambda s: 0 * s, f)            # all terms have m = 0, so H' is not used


for f in (1.0, 1.5, 2.0, 3.0):
    V1 = V(lambda s: 1.0 + 0 * s, f)
    best = dict(f=f, waste_bound=0.0, t0=None, eps=None)
    for t0 in np.linspace(0.8, 2.2, 61):
        for eps in np.geomspace(1e-3, 3, 61):
            Vw = V(lambda s: (s * s - eps * s + t0 * t0) / (s * s + eps * s + t0 * t0), f)
            if Vw > V1:
                wb = 1 - (V1 / Vw) ** 2
                if wb > best["waste_bound"]:
                    best = dict(f=f, waste_bound=float(wb), t0=float(t0), eps=float(eps), V1=V1, Vw=float(Vw))
    out["witness"].append(best)
    print("witness", best, flush=True)
OUT.write_text(json.dumps(out, indent=1))

for dt in (0.1, 0.2):
    r = k3.solve(W, 1.0, N=120, dt=dt)
    row = dict(f=1.0, N=120, dt=dt, window=120 * dt, **r, wasted=1 - r["e"])
    out["sdp"].append(row)
    print("sdp", row, flush=True)
    OUT.write_text(json.dumps(out, indent=1))
