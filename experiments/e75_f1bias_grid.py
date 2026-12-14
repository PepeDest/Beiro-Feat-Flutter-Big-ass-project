"""F1bias-g (docs/F1bias.md, second run): the test of F1bias again, with the grid of the run of niche F.

F1bias failed its first check (rho = 0.50), probably because it took the range of the grid from 20 000 walkers, and
the run of niche F (e28.run_task) took it from both groups (160 000 walkers). This script replays e28.run_task
exactly: the same seeds [seed, i, 41], all 160 000 walkers, the same range and the same steps, up to tau*. So the JS
of the scrambled group (80 x 80, the first 20 000 walkers of the scrambled half) must be the stored one, and K is the
number of filled cells on the same grid.

    python experiments/e75_f1bias_grid.py --workers 4     # all 840 units (resumable), then the verdicts
    python experiments/e75_f1bias_grid.py --analyze
    python experiments/e75_f1bias_grid.py --smoke 1       # one unit, for the time
"""
import argparse
import json
import pathlib
import sys
import time
from multiprocessing import Pool

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
from vlife.nonlinear import Unit, initial, run, step  # noqa: E402
import e28_f_cld_map as e28  # noqa: E402
import e65_f1bias as e65  # noqa: E402

OUT = ROOT / "cluster_out_k" / "f1bias_grid"
N_BOOT = 10_000


def unit_task(u, out=OUT):
    f = out / f"f1g_{u['seed']}_{u['i']:03d}.json"
    if f.exists():
        return u["i"], 0.0
    t0 = time.time()
    n, ns = e28.N_WALK, e28.N_SMALL
    unit = Unit(u["kind"], u["p"])
    rng = np.random.default_rng([u["seed"], u["i"], 41])          # the seeds of e28.run_task
    x, v = initial(unit, 2 * n, rng)
    x, v = run(unit, x, v, e28.T_BURN, True, e28.DT, rng)
    flip = x < 0
    x, v = np.where(flip, -x, x), np.where(flip, -v, v)
    xr, vr = 1.1 * np.abs(x).max(), 1.1 * np.abs(v).max()         # the range from both groups, as in e28
    coin = rng.random(n) < 0.5
    x[n:][coin], v[n:][coin] = -x[n:][coin], -v[n:][coin]
    for _ in range(int(round(u["tau_star"] / e28.DT))):
        x, v = step(unit, x, v, True, e28.DT, rng)
    out_d = {}
    for b in (40, 80):
        for g, sl in (("null", slice(n, n + ns)), ("known", slice(0, ns))):
            h = e28._hist(x[sl], v[sl], xr, vr, b)
            p = h / h.sum()
            out_d[f"filled_{b}_{g}"] = int((h > 0).sum())
            out_d[f"eff_{b}_{g}"] = float(np.exp(-np.sum(np.where(p > 0, p * np.log(p), 0.0))))
            out_d[f"js_{b}_{g}"] = e28.divergences(h)["js"]
    f.write_text(json.dumps(dict(seed=u["seed"], i=u["i"], kind=u["kind"], V=u["V"], tau_star=u["tau_star"],
                                 xr=float(xr), vr=float(vr), **out_d)))
    return u["i"], time.time() - t0


def analyze():
    from scipy.stats import spearmanr
    units = json.loads(e28.DATA.read_text())
    rows = []
    for u in units:
        f = OUT / f"f1g_{u['seed']}_{u['i']:03d}.json"
        if not f.exists():
            continue
        d = json.loads(f.read_text())
        sn, kn = e65.stored_null(u)
        d.update(stored_null_80=sn[80], stored_known_80=kn)
        rows.append(d)
    seeds = sorted({r["seed"] for r in rows})
    res = dict(n_units=len(rows))
    sn = np.array([r["stored_null_80"] for r in rows]); nn = np.array([r["js_80_null"] for r in rows])
    K = np.array([r["filled_80_null"] for r in rows])
    rho_s = float(spearmanr(sn, nn)[0])
    rel = np.abs(nn - sn) / np.maximum(np.abs(sn), 1e-12)
    ok = rho_s >= 0.99 and float(np.median(rel)) <= 0.01
    res["F1g_s"] = dict(spearman=rho_s, median_rel_diff=float(np.median(rel)), max_rel_diff=float(rel.max()),
                        share_equal_1e6=float(np.mean(np.abs(nn - sn) <= 1e-6)), verdict="pass" if ok else "fail")
    rng = np.random.default_rng(20261214)
    by = [np.array([j for j, r in enumerate(rows) if r["seed"] == s]) for s in seeds]

    def rho_draws(idx_by_seed):
        return float(np.mean([spearmanr(K[i], sn[i])[0] for i in idx_by_seed]))
    rho = rho_draws(by)
    boot = [rho_draws([by[k] for k in rng.integers(0, len(by), len(by))]) for _ in range(2000)]
    ci = np.percentile(boot, [2.5, 97.5]).tolist()
    res["F1g_1"] = dict(mean_rho=rho, ci=ci, verdict="grows" if ci[0] > 0 else ("falls" if ci[1] < 0 else "no relation"))
    for name, a in (("F1g_2", K.astype(float)), ("F1g_3", sn)):
        per = []
        for idx in by:
            kind = np.array([rows[j]["kind"] for j in idx]); logV = np.log([rows[j]["V"] for j in idx])
            per.append(e65.strat_auc(a[idx], kind, logV))
        per = np.array(per)
        bb = [np.nanmean(per[rng.integers(0, len(per), len(per))]) for _ in range(N_BOOT)]
        ci = np.percentile(bb, [2.5, 97.5]).tolist()
        res[name] = dict(auc=float(np.nanmean(per)), ci=ci, per_draw=per.tolist(),
                         verdict="oscillators higher" if ci[1] < 0.5 else ("rocks higher" if ci[0] > 0.5 else
                                                                          "no difference"))
    res["medians"] = {k: dict(filled_80_null=float(np.median([r["filled_80_null"] for r in rows if r["kind"] == k])),
                              stored_null_80=float(np.median([r["stored_null_80"] for r in rows if r["kind"] == k])),
                              stored_known_80=float(np.median([r["stored_known_80"] for r in rows if r["kind"] == k])))
                      for k in ("rock", "oscillator")}
    if res["F1g_s"]["verdict"] != "pass":
        res["note"] = "F1g-s failed: F1g-1 to F1g-3 are invalid"
    (ROOT / "results" / "e75_f1bias_grid.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: (v["verdict"] if isinstance(v, dict) and "verdict" in v else v) for k, v in res.items()},
                     indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analyze", action="store_true")
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    if a.analyze:
        return analyze()
    units = json.loads(e28.DATA.read_text())
    if a.smoke:
        tmp = ROOT / "cluster_out_k" / "f1bias_grid_smoke"
        tmp.mkdir(parents=True, exist_ok=True)
        for u in sorted(units, key=lambda u: -u["tau_star"])[:a.smoke]:
            print(u["kind"], u["tau_star"], unit_task(u, tmp), flush=True)
        return
    OUT.mkdir(parents=True, exist_ok=True)
    units.sort(key=lambda u: -u["tau_star"])
    t0 = time.time()
    with Pool(a.workers) as p:
        for k, (i, sec) in enumerate(p.imap_unordered(unit_task, units)):
            print(k + 1, i, f"{sec:.0f}s", f"total {time.time() - t0:.0f}s", flush=True)
    analyze()


if __name__ == "__main__":
    main()
