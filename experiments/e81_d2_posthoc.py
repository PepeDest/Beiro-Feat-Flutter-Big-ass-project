"""D2 post hoc checks (not pre-registered, docs/D2open.md).

1. The bootstrap CI of the shift K_c^A - K_c for the 4 fully connected variants (200 copies of the runs).
2. The number of points in the fit window 0.25 < r < 0.7 for each curve.
"""
import json
import sys

import numpy as np
from scipy.optimize import curve_fit

import e81_d2_open_choices as e

res = e._load()
rng = np.random.default_rng(8103)
K = e.K_FC


def kc_fit(r):
    m = (r > 0.25) & (r < 0.7)
    if m.sum() < 3:
        return np.nan, int(m.sum())
    try:
        p, _ = curve_fit(lambda k, A, kc: A * np.sqrt(np.maximum(k - kc, 0.0)), K[m], r[m], p0=[0.7, 1.6])
        return float(p[1]), int(m.sum())
    except RuntimeError:
        return np.nan, int(m.sum())


out = {}
for vi, (ii, jj) in enumerate(e.K_VARIANTS):
    none = [np.array(res[f"kfc_i{ii}_k{ik:02d}_none"]["result"]["r"]) for ik in range(len(K))]
    ag = [np.array(res[f"kfc_v{vi}_k{ik:02d}_e0"]["result"]["r"]) for ik in range(len(K))]
    r0 = np.array([x.mean() for x in none]); ra = np.array([x.mean() for x in ag])
    kc, n0 = kc_fit(r0); kca, na = kc_fit(ra)
    sh = []
    for _ in range(200):
        b0 = np.array([x[rng.integers(0, x.size, x.size)].mean() for x in none])
        ba = np.array([x[rng.integers(0, x.size, x.size)].mean() for x in ag])
        sh.append(kc_fit(ba)[0] - kc_fit(b0)[0])
    sh = np.array(sh)
    ok = np.isfinite(sh)
    out[f"I{ii}J{jj}"] = dict(Kc=kc, KcA=kca, n_fit_none=n0, n_fit_agent=na, shift=kca - kc,
                              shift_ci=np.percentile(sh[ok], [2.5, 97.5]).tolist() if ok.any() else None,
                              boot_failed=int((~ok).sum()), r_agent=ra.tolist())
    print(f"I{ii}J{jj} Kc {kc:.3f} ({n0} pts) KcA {kca:.3f} ({na} pts) shift {kca - kc:.3f} "
          f"CI {out[f'I{ii}J{jj}']['shift_ci']} failed {int((~ok).sum())}")
    print("   r_agent", np.round(ra, 3).tolist())
(e.ROOT / "results" / "e81_d2_posthoc.json").write_text(json.dumps(out, indent=1))

# 3. The bootstrap CI of E_sync (eta = 0, K in [2.5, 4]) for the 4 fully connected variants (500 copies).
hi = (K >= 2.5) & (K <= 4.0)
for vi, (ii, jj) in enumerate(e.K_VARIANTS):
    none = [np.array(res[f"kfc_i{ii}_k{ik:02d}_none"]["result"]["r"]) for ik in np.flatnonzero(hi)]
    ag = [np.array(res[f"kfc_v{vi}_k{ik:02d}_e0"]["result"]["r"]) for ik in np.flatnonzero(hi)]
    bs = []
    for _ in range(500):
        b0 = np.array([x[rng.integers(0, x.size, x.size)].mean() for x in none])
        ba = np.array([x[rng.integers(0, x.size, x.size)].mean() for x in ag])
        bs.append(np.mean(1 - ba / b0))
    ci = np.percentile(bs, [2.5, 97.5]).tolist()
    out[f"I{ii}J{jj}"]["E_sync_ci"] = ci
    print(f"I{ii}J{jj} E_sync CI [{ci[0]:.3f}, {ci[1]:.3f}]")
(e.ROOT / "results" / "e81_d2_posthoc.json").write_text(json.dumps(out, indent=1))
