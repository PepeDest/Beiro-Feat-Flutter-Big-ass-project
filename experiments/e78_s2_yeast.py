"""S2Y: the sign test of Theorem 4 on yeast TF step responses (rules in docs/S2Y.md).

Run from variational_life/ with:  .venv/Scripts/python.exe -I experiments/e78_s2_yeast.py
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data_s2" / "raw"
SEED = 20261217
NBOOT = 200
PRE = 60.0          # baseline window, min
TMAX = 120.0        # analysis window, min
STEP = 2.5          # frame step, min
NGRID = 61
THR = 0.95


def load(name):
    with open(RAW / name) as f:
        return json.load(f)


def arr(x):
    return np.array(x, dtype=float)


# ------------------------------------------------------------------ core
def grid_for(T):
    return 10 ** np.linspace(np.log10(3.0 / T), -0.5, NGRID)


def rhat(t, r, lam):
    """R(lam) = int_0^T exp(-lam t) r(t) dt, trapezoid. r: (..., nt) on times t (nt,)."""
    e = np.exp(-np.outer(lam, t))                       # (nl, nt)
    f = r[..., None, :] * e                             # (..., nl, nt)
    return np.trapezoid(f, t, axis=-1)


def sign_class(R):
    """R: (..., nl). Returns 1 if one sign, 2 if sign change (small points do not count)."""
    a = np.abs(R)
    keep = a > 1e-8 * a.max(axis=-1, keepdims=True)
    pos = np.any((R > 0) & keep, axis=-1)
    neg = np.any((R < 0) & keep, axis=-1)
    return np.where(pos & neg, 2, 1)


def label_from(classes):
    fb = np.mean(classes == 2)
    if fb >= THR:
        return "calm B", fb
    if 1 - fb >= THR:
        return "calm A", fb
    return "unresolved", fb


def prep(times, y, T):
    """Per cell: pre-step values in [-PRE, 0), post-step times in [0, T]. Returns usable cells."""
    out = []
    for tt, yy in zip(times, y):
        pre = (tt >= -PRE - 1e-6) & (tt < 0)
        post = (tt >= -1e-6) & (tt <= T + 1e-6)
        if pre.sum() < 6 or post.sum() < 10:
            continue
        if np.any(np.isnan(yy[pre])) or np.any(np.isnan(yy[post])):
            continue
        out.append((yy[pre], tt[post], yy[post]))
    return out


def common_times(cells):
    """The cells of one set share a time grid up to small shifts. Use the median times."""
    n = min(len(c[1]) for c in cells)
    return np.median(np.array([c[1][:n] for c in cells]), axis=0), n


def blocks(dev, n, rng, size=3):
    """A series of n values made of blocks of `size` consecutive values of dev, drawn with replacement."""
    nb = len(dev) - size + 1
    k = int(np.ceil(n / size))
    st = rng.integers(0, nb, k)
    return np.concatenate([dev[s:s + size] for s in st])[:n]


def analyze_set(times, y, T, rng, add=None):
    """Labels of all cells and of the mean response for one condition.
    add: optional function(t_post, pre_sd) -> response added to y for t >= 0 (synthetic runs)."""
    cells = prep(times, y, T)
    if len(cells) < 5:
        return None
    t, n = common_times(cells)
    t = t - t[0] if abs(t[0]) < 1.5 else t
    lam = grid_for(T)
    pre = [c[0] for c in cells]
    post = np.array([c[2][:n] for c in cells])
    if add is not None:
        post = post + np.array([add(t, np.std(p, ddof=1)) for p in pre])
    b = np.array([p.mean() for p in pre])
    r = post - b[:, None]
    # cell labels
    labs, fbs = [], []
    for i, p in enumerate(pre):
        dev = p - p.mean()
        R = np.empty((NBOOT, NGRID))
        rb = np.empty((NBOOT, n))
        for j in range(NBOOT):
            bstar = blocks(p, len(p), rng).mean()
            rb[j] = post[i] - bstar + blocks(dev, n, rng)
        R = rhat(t, rb, lam)
        lab, fb = label_from(sign_class(R))
        labs.append(lab)
        fbs.append(fb)
    # condition label
    nc = len(r)
    idx = rng.integers(0, nc, (NBOOT, nc))
    means = r[idx].mean(axis=1)
    cls = sign_class(rhat(t, means, lam))
    clab, cfb = label_from(cls)
    R0 = rhat(t, r.mean(axis=0, keepdims=True), lam)[0]
    zeros = lam[np.where(np.diff(np.sign(R0)) != 0)[0]].tolist()
    cnt = {k: labs.count(k) for k in ("calm A", "calm B", "unresolved")}
    return dict(n_cells=nc, T=float(t[-1]), label=clab, frac_B_boot=float(cfb), counts=cnt,
                R_mean_sign_changes_at=zeros, R_mean_min=float(R0.min()), R_mean_max=float(R0.max()),
                cell_labels=labs, t=t.tolist())


def gamma_pdf(t, k, th):
    from math import gamma
    return t ** (k - 1) * np.exp(-t / th) / (gamma(k) * th ** k)


def kernel_resp(kind):
    def f(t, sd):
        g1 = gamma_pdf(t, 2, 5.0)
        amp = 3 * sd / g1.max()
        r = amp * g1
        if kind == "B":
            r = r - 3 * amp * gamma_pdf(t, 2, 20.0)
        return r
    return f


def true_label(kind, t, T):
    lam = grid_for(T)
    R = rhat(t, kernel_resp(kind)(t, 1.0)[None, :], lam)[0]
    return "calm B" if sign_class(R[None, :])[0] == 2 else "calm A"


# ------------------------------------------------------------------ rules
def strip(res):
    return {k: v for k, v in res.items() if k not in ("cell_labels", "t")}


def rule_s(rng):
    ctl = load("figS7_rich_to_rich_expts.json")
    out = {}
    ok = True
    for tf in ctl:
        tt, yy = arr(ctl[tf]["general"]["times"]), arr(ctl[tf]["GFP"]["nucLoc"])
        row = {}
        for kind in ("A", "B"):
            res = analyze_set(tt, yy, TMAX, rng, add=kernel_resp(kind))
            t = np.array(res["t"])
            truth = true_label(kind, t, TMAX)
            c = res["counts"]
            n = res["n_cells"]
            wrong = n - c[truth] - c["unresolved"]
            row[kind] = dict(truth=truth, label=res["label"], n=n, right=c[truth], unresolved=c["unresolved"],
                             wrong=wrong, frac_ok=(c[truth] + c["unresolved"]) / n, frac_wrong=wrong / n)
            ok &= res["label"] == truth and (c[truth] + c["unresolved"]) / n >= 0.95 and wrong / n <= 0.02
        out[tf] = row
        print("S2-s", tf, json.dumps(row), flush=True)
    return dict(verdict="pass" if ok else "fail", per_tf=out)


def rule_n(rng):
    ctl = load("figS7_rich_to_rich_expts.json")
    out = {}
    ok = True
    for tf in ctl:
        res = analyze_set(arr(ctl[tf]["general"]["times"]), arr(ctl[tf]["GFP"]["nucLoc"]), TMAX, rng)
        fb = res["counts"]["calm B"] / res["n_cells"]
        out[tf] = dict(strip(res), frac_cells_B=fb)
        ok &= res["label"] != "calm B" and fb <= 0.05
        print("S2-n", tf, res["label"], res["counts"], flush=True)
    return dict(verdict="pass" if ok else "fail", per_tf=out)


def rule_1(rng):
    e = load("fig2_stress_type_expts.json")
    out = {}
    for tf in e:
        for st in e[tf]:
            res = analyze_set(arr(e[tf][st]["general"]["times"]), arr(e[tf][st]["GFP"]["nucLoc"]), TMAX, rng)
            out[f"{tf}|{st}"] = strip(res)
            print("S2-1", tf, st, res["label"], res["counts"], flush=True)
    return out


def rep_times(n, origin):
    return STEP * (np.arange(n) - (origin - 1))


def rule_2(rng):
    r = load("fig2_stress_type_replicates.json")
    out = {}
    for tf in r:
        for st in r[tf]:
            row = {}
            for rep in r[tf][st]:
                y = arr(r[tf][st][rep]["GFP"]["nucLocNorm"])
                t = np.tile(rep_times(y.shape[1], r[tf][st][rep]["GFP"]["origin"]), (len(y), 1))
                row[rep] = strip(analyze_set(t, y, TMAX, rng))
            out[f"{tf}|{st}"] = row
            print("S2-2", tf, st, {k: v["label"] for k, v in row.items()}, flush=True)
    agree = disagree = 0
    for v in out.values():
        a, b = v["rep1"]["label"], v["rep2"]["label"]
        if a != "unresolved" and b != "unresolved":
            agree += a == b
            disagree += a != b
    return dict(per_condition=out, both_resolved_agree=agree, both_resolved_disagree=disagree)


def rule_3(rng):
    lv = load("fig3_stress_level_expts.json")
    out = {}
    same = changes = 0
    for st in lv:
        for tf in lv[st]:
            row = {}
            for lev in lv[st][tf]:
                d = lv[st][tf][lev]
                t = arr(d["general"]["times"])
                T = min(TMAX, float(np.nanmin(np.nanmax(t, axis=1))))
                row[lev] = strip(analyze_set(t, arr(d["GFP"]["nucLoc"]), T, rng))
            res_l = {row[k]["label"] for k in row if row[k]["label"] != "unresolved"}
            row["_same"] = len(res_l) <= 1
            same += len(res_l) <= 1
            changes += len(res_l) > 1
            out[f"{tf}|{st}"] = row
            print("S2-3", tf, st, {k: v["label"] for k, v in row.items() if k != "_same"}, flush=True)
    return dict(per_group=out, groups_same=same, groups_change=changes)


def discovery(r1, r2, s, n):
    hits = []
    for k, v in r1.items():
        if v["label"] == "calm B" and r2["per_condition"][k]["rep1"]["label"] == "calm B" \
                and r2["per_condition"][k]["rep2"]["label"] == "calm B":
            hits.append(k)
    gate = s["verdict"] == "pass" and n["verdict"] == "pass"
    # S2-1r (fixed after S2-s, before the main analysis): only the condition part of S2-s
    s_cond = all(v[k]["label"] == v[k]["truth"] for v in s["per_tf"].values() for k in ("A", "B"))
    gate_r = s_cond and n["verdict"] == "pass"
    return dict(conditions_calm_B_in_all_three=hits, rules_s_and_n_pass=gate, claim_S2_1=bool(hits) and gate,
                S2_s_condition_part_pass=s_cond, claim_S2_1r=bool(hits) and gate_r)


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    rng = np.random.default_rng(SEED)
    out_dir = ROOT / "results"
    if which in ("s", "all"):
        s = rule_s(rng)
        (out_dir / "e78_s2_synthetic.json").write_text(json.dumps(s, indent=1))
        print("S2-s verdict", s["verdict"])
    if which in ("main", "all"):
        n = rule_n(rng)
        r1 = rule_1(rng)
        r2 = rule_2(rng)
        r3 = rule_3(rng)
        s = json.loads((out_dir / "e78_s2_synthetic.json").read_text())
        res = dict(S2_n=n, S2_1=r1, S2_2=r2, S2_3=r3, discovery=discovery(r1, r2, s, n), S2_s_verdict=s["verdict"])
        (out_dir / "e78_s2_yeast.json").write_text(json.dumps(res, indent=1))
        print("S2-n verdict", n["verdict"], "| discovery", json.dumps(res["discovery"]))
