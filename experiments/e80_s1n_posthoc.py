"""S1N post hoc check (not pre-registered): labels of model kernels at alpha = 0 and alpha = 1.

Kernels: k_u = g(u; tau1) - b g(u; tau2), g(u; tau) = (u/tau)^3 exp(-u/tau), normalised to peak 1.
C: white (C = delta) and the fixed C of S1N-s (mean C/C(0) of 20220301_60MEA_marmoset_left_s1).
The question: is "wasted" at alpha = 1 a property of the target, for all kernel shapes?
"""
import json

import numpy as np

import e77_s1_retina as m
from e80_s1n_retina import lag_L, w_alpha

dt = 0.011764705882352941
n_w, L, n_k = int(round(1.0 / dt)), lag_L(dt), 45
ref = json.loads((m.OUT / "20220301_60MEA_marmoset_left_s1.json").read_text())
Cs = [np.array(d["natural"]["C"]) for d in ref["cells"] if d.get("natural")]
Cfix = np.mean([c / c[0] for c in Cs if c[0] > 0], 0)
Cwhite = np.zeros_like(Cfix)
Cwhite[0] = 1.0
u = np.arange(n_k, dtype=float)


def g(tau):
    x = (u / tau) ** 3 * np.exp(-u / tau)
    return x / x.max()


out = {}
for cname, C in (("white", Cwhite), ("marmoset_s1", Cfix)):
    rows = []
    for tau1 in (1.0, 2.0, 3.0, 5.0):
        for b in (0.0, 0.3, 0.6, 0.9):
            k = g(tau1) - b * g(2 * tau1)
            lab = {}
            for a in (0.0, 1.0):
                w = w_alpha(k, C, n_w, a, L)
                s = 1.0 if w[0] > 0 else -1.0
                ph = m.phi_d(s * w)
                lab[f"{a:g}"] = dict(m_phi=float(ph.min() / (s * w[0])), theta_min=float(m.THETA[np.argmin(ph)]))
            rows.append(dict(tau1_frames=tau1, b=b, **lab))
    out[cname] = rows
    print(cname)
    for r in rows:
        print(f"  tau1 {r['tau1_frames']:.0f} b {r['b']:.1f}  a=0: m_phi {r['0']['m_phi']:+.3f}"
              f"  a=1: m_phi {r['1']['m_phi']:+.3f} theta_min {r['1']['theta_min']:.2f}")
    n_neg1 = sum(r["1"]["m_phi"] < 0 for r in rows)
    n_neg0 = sum(r["0"]["m_phi"] < 0 for r in rows)
    print(f"  negative min: a=0 {n_neg0}/{len(rows)}, a=1 {n_neg1}/{len(rows)}")
(m.ROOT / "results" / "e80_s1n_posthoc.json").write_text(json.dumps(out, indent=1))
