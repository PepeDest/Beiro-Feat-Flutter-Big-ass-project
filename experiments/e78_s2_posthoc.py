"""Post hoc checks of S2Y (not rules). Run from variational_life/ after e78_s2_yeast.py main."""
import json, sys
import numpy as np
sys.path.insert(0, "experiments")
import e78_s2_yeast as m

e = m.load("fig2_stress_type_expts.json")
c = m.load("figS7_rich_to_rich_expts.json")
rep = m.load("fig2_stress_type_replicates.json")
rng = np.random.default_rng(m.SEED + 7)


def mean_resp(times, y, T=m.TMAX):
    cells = m.prep(times, y, T)
    t, n = m.common_times(cells)
    r = np.array([cc[2][:n] - cc[0].mean() for cc in cells])
    return t, r


out = {}
for key in ["sfp1|oxid", "mig1|nacl", "mig2|oxid", "msn2|oxid", "yap1|nacl"]:
    tf, st = key.split("|")
    ts, rs = mean_resp(m.arr(e[tf][st]["general"]["times"]), m.arr(e[tf][st]["GFP"]["nucLoc"]))
    tc, rc = mean_resp(m.arr(c[tf]["general"]["times"]), m.arr(c[tf]["GFP"]["nucLoc"]))
    n = min(len(ts), len(tc))
    t = ts[:n]
    lam = m.grid_for(m.TMAX)
    # 1. early part of the mean response, first 10 min
    early = {f"{tt:.1f}": round(float(v), 4) for tt, v in zip(t[:5], rs.mean(0)[:5])}
    early_c = {f"{tt:.1f}": round(float(v), 4) for tt, v in zip(tc[:5], rc.mean(0)[:5])}
    # 2. stress minus control, both resampled over cells
    cls = []
    for _ in range(m.NBOOT):
        a = rs[rng.integers(0, len(rs), len(rs))][:, :n].mean(0)
        b = rc[rng.integers(0, len(rc), len(rc))][:, :n].mean(0)
        cls.append(m.sign_class(m.rhat(t, (a - b)[None, :], lam))[0])
    lab, fb = m.label_from(np.array(cls))
    # 3. drop the first 5 min (the switch), R from t = 5 min on
    keep = t >= 5 - 1e-6
    cls2 = []
    for _ in range(m.NBOOT):
        a = rs[rng.integers(0, len(rs), len(rs))].mean(0)
        cls2.append(m.sign_class(m.rhat(t[keep] - t[keep][0], a[None, keep], lam))[0])
    lab2, fb2 = m.label_from(np.array(cls2))
    out[key] = dict(early_stress=early, early_control=early_c, minus_control=lab, minus_control_fB=float(fb),
                    from_5min=lab2, from_5min_fB=float(fb2))
    print(key, json.dumps(out[key]))

# 4. how many control TFs have an early (t <= 5 min) mean deviation of the same sign as the stress blip
ctl = {}
for tf in c:
    tc, rc = mean_resp(m.arr(c[tf]["general"]["times"]), m.arr(c[tf]["GFP"]["nucLoc"]))
    mu = rc.mean(0)
    se = rc.std(0, ddof=1) / np.sqrt(len(rc))
    ctl[tf] = dict(first_points=[round(float(x), 4) for x in mu[:4]], z=[round(float(x), 1) for x in (mu / se)[:4]])
    print("control", tf, json.dumps(ctl[tf]))
out["control_early"] = ctl
json.dump(out, open("results/e78_s2_posthoc.json", "w"), indent=1)
