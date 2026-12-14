"""F1 of the roadmap (docs/F1bias.md): the plug-in bias of CLD against the number of filled cells.

Paper F says (a reading, not tested): with 20 000 walkers in 80 x 80 cells the plug-in divergence of the scrambled
group (the bias) grows with the number of cells that the law fills, and at tau* the oscillators fill more cells than
the rocks. This script simulates the scrambled group again (20 000 walkers, the method of e28.run_task up to tau*) and
counts the filled cells.

    python experiments/e65_f1bias.py            # all 840 units (resumable), then the verdicts
    python experiments/e65_f1bias.py --analyze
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

OUT = ROOT / "cluster_out_k" / "f1bias"
N, BINS, SEED_TAG = 20_000, 80, 65
WORKERS = 2
N_BOOT = 10_000


def unit_task(u):
    f = OUT / f"f1b_{u['seed']}_{u['i']:03d}.json"
    if f.exists():
        return u["i"], 0.0
    t0 = time.time()
    unit = Unit(u["kind"], u["p"])
    rng = np.random.default_rng([u["seed"], u["i"], SEED_TAG])
    x, v = initial(unit, N, rng)
    x, v = run(unit, x, v, e28.T_BURN, True, e28.DT, rng)
    flip = x < 0
    x, v = np.where(flip, -x, x), np.where(flip, -v, v)
    xr, vr = 1.1 * np.abs(x).max(), 1.1 * np.abs(v).max()
    coin = rng.random(N) < 0.5
    x[coin], v[coin] = -x[coin], -v[coin]
    for _ in range(int(round(u["tau_star"] / e28.DT))):
        x, v = step(unit, x, v, True, e28.DT, rng)
    out = {}
    for b in (40, 80):
        h = e28._hist(x, v, xr, vr, b)
        p = h / h.sum()
        out[f"filled_{b}"] = int((h > 0).sum())
        out[f"eff_{b}"] = float(np.exp(-np.sum(np.where(p > 0, p * np.log(p), 0.0))))   # exp(entropy) of the law
        out[f"js_null_{b}"] = e28.divergences(h)["js"]
    f.write_text(json.dumps(dict(seed=u["seed"], i=u["i"], kind=u["kind"], V=u["V"], tau_star=u["tau_star"], **out)))
    return u["i"], time.time() - t0


def stored_null(u):
    """The stored bias of the run of niche F: JS of the scrambled group, 80 x 80 cells, 20 000 walkers, at tau*."""
    rec = json.loads((ROOT / "cluster_out" / "f" / f"f_{u['seed']}_{u['i']:03d}.json").read_text())["result"]
    st = np.array(rec["steps"])
    k = int(np.flatnonzero(st == int(round(u["tau_star"] / e28.DT)))[0])
    return {b: rec["series"][f"js_{b}_small_null"][k] for b in (40, 80)}, rec["series"]["js_80_small_known"][k]


def strat_auc(a, kind, logV):
    """P(a_rock > a_osc) inside tertiles of log V (the AUC of C2), for one draw."""
    q = np.quantile(logV, [1 / 3, 2 / 3])
    t = np.digitize(logV, q)
    num = den = 0.0
    for s in range(3):
        r = a[(t == s) & (kind == "rock")]; o = a[(t == s) & (kind == "oscillator")]
        if len(r) and len(o):
            num += (r[:, None] > o[None, :]).sum() + 0.5 * (r[:, None] == o[None, :]).sum()
            den += len(r) * len(o)
    return num / den if den else np.nan


def analyze():
    from scipy.stats import spearmanr
    units = json.loads(e28.DATA.read_text())
    rows = []
    for u in units:
        f = OUT / f"f1b_{u['seed']}_{u['i']:03d}.json"
        if not f.exists():
            continue
        d = json.loads(f.read_text())
        sn, kn = stored_null(u)
        d.update(stored_null_80=sn[80], stored_null_40=sn[40], stored_known_80=kn)
        rows.append(d)
    seeds = sorted({r["seed"] for r in rows})
    res = dict(n_units=len(rows))
    sn = np.array([r["stored_null_80"] for r in rows]); nn = np.array([r["js_null_80"] for r in rows])
    K = np.array([r["filled_80"] for r in rows])
    rho_s = float(spearmanr(sn, nn)[0])
    res["F1b_s"] = dict(spearman_stored_vs_new_null=rho_s, verdict="pass" if rho_s >= 0.9 else "fail")
    rng = np.random.default_rng(20261214)
    # F1b-1: the bias against the filled cells, inside each draw, mean of the Spearman rho over draws
    def rho_draws(idx_by_seed):
        return float(np.mean([spearmanr(K[i], sn[i])[0] for i in idx_by_seed]))
    by = [np.array([j for j, r in enumerate(rows) if r["seed"] == s]) for s in seeds]
    rho = rho_draws(by)
    boot = [rho_draws([by[k] for k in rng.integers(0, len(by), len(by))]) for _ in range(2000)]
    ci = np.percentile(boot, [2.5, 97.5]).tolist()
    res["F1b_1"] = dict(mean_rho=rho, ci=ci, verdict="grows" if ci[0] > 0 else ("falls" if ci[1] < 0 else "no relation"))
    # F1b-2 and F1b-3: stratified AUC of the filled cells and of the stored bias (P(rock > oscillator))
    for name, a in (("F1b_2", K.astype(float)), ("F1b_3", sn)):
        per = []
        for idx in by:
            kind = np.array([rows[j]["kind"] for j in idx]); logV = np.log([rows[j]["V"] for j in idx])
            per.append(strat_auc(a[idx], kind, logV))
        per = np.array(per)
        bb = [np.nanmean(per[rng.integers(0, len(per), len(per))]) for _ in range(N_BOOT)]
        ci = np.percentile(bb, [2.5, 97.5]).tolist()
        res[name] = dict(auc=float(np.nanmean(per)), ci=ci, per_draw=per.tolist(),
                         verdict="oscillators higher" if ci[1] < 0.5 else ("rocks higher" if ci[0] > 0.5 else
                                                                          "no difference"))
    res["medians"] = {k: dict(filled_80=float(np.median([r["filled_80"] for r in rows if r["kind"] == k])),
                              stored_null_80=float(np.median([r["stored_null_80"] for r in rows if r["kind"] == k])),
                              stored_known_80=float(np.median([r["stored_known_80"] for r in rows if r["kind"] == k])))
                      for k in ("rock", "oscillator")}
    if res["F1b_s"]["verdict"] != "pass":
        res["note"] = "F1b-s failed: F1b-1 to F1b-3 are invalid"
    (ROOT / "results" / "e65_f1bias.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analyze", action="store_true")
    ap.add_argument("--smoke", type=int, default=0)
    a = ap.parse_args()
    if a.analyze:
        return analyze()
    OUT.mkdir(parents=True, exist_ok=True)
    units = json.loads(e28.DATA.read_text())
    if a.smoke:
        for u in units[:a.smoke]:
            print(unit_task(u), flush=True)
        return
    units.sort(key=lambda u: -u["tau_star"])
    t0 = time.time()
    with Pool(WORKERS) as p:
        for i, sec in p.imap_unordered(unit_task, units):
            print(i, f"{sec:.0f}s", f"total {time.time() - t0:.0f}s", flush=True)
    analyze()


if __name__ == "__main__":
    main()
