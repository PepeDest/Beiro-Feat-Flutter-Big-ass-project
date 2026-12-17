"""S3E: the sign test of Theorem 4 on E. coli kinase FRET steps (rules in docs/S3E.md).

Run from variational_life/ with:  .venv/Scripts/python.exe -I experiments/e79_s3_ecoli.py
"""
import json
from pathlib import Path

import numpy as np
import scipy.io as sio
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
X = ROOT / "data_s3" / "x"
SEED = 20261217
NBOOT = 200
NGRID = 61
THR = 0.95
BLOCK = 15


def loadfig(n):
    return sio.loadmat(X / f"fig{n}" / f"FIG{n}.mat", squeeze_me=True, struct_as_record=False)[f"FIG{n}"]


def grid_for(T):
    return 10 ** np.linspace(np.log10(3.0 / T), -1.0, NGRID)


def rhat(t, r, lam):
    e = np.exp(-np.outer(lam, t))
    return np.trapezoid(r[..., None, :] * e, t, axis=-1)


def sign_class(R):
    a = np.abs(R)
    keep = a > 1e-8 * a.max(axis=-1, keepdims=True)
    pos = np.any((R > 0) & keep, axis=-1)
    neg = np.any((R < 0) & keep, axis=-1)
    return np.where(pos & neg, 2, 1)


def label_from(cls):
    fb = float(np.mean(cls == 2))
    if fb >= THR:
        return "calm B", fb
    if 1 - fb >= THR:
        return "calm A", fb
    return "unresolved", fb


def blocks(x, n, rng):
    nb = len(x) - BLOCK + 1
    st = rng.integers(0, nb, int(np.ceil(n / BLOCK)))
    return np.concatenate([x[s:s + BLOCK] for s in st])[:n]


def analyze(t_all, F, t0, pre_len, T, rng, add=None):
    """F: (cells, frames). Step at t0 (time of the last frame before the step)."""
    pre = (t_all >= t0 - pre_len - 1e-6) & (t_all <= t0 + 1e-6)
    post = (t_all > t0 + 1e-6) & (t_all <= t0 + T + 1e-6)
    t = t_all[post] - t0
    lam = grid_for(t[-1])
    P, Q = F[:, pre], F[:, post].copy()
    if add is not None:
        Q = Q + np.array([add(t, np.std(p, ddof=1)) for p in P])
    r = Q - P.mean(axis=1, keepdims=True)
    labs = []
    for p, q in zip(P, Q):
        dev = p - p.mean()
        rb = np.array([q - blocks(p, len(p), rng).mean() + blocks(dev, len(t), rng) for _ in range(NBOOT)])
        labs.append(label_from(sign_class(rhat(t, rb, lam)))[0])
    idx = rng.integers(0, len(r), (NBOOT, len(r)))
    clab, cfb = label_from(sign_class(rhat(t, r[idx].mean(axis=1), lam)))
    R0 = rhat(t, r.mean(axis=0, keepdims=True), lam)[0]
    zeros = lam[np.where(np.diff(np.sign(R0)) != 0)[0]].tolist()
    cnt = {k: labs.count(k) for k in ("calm A", "calm B", "unresolved")}
    return dict(n_cells=len(r), T=float(t[-1]), label=clab, frac_B_boot=cfb, counts=cnt,
                R_mean_sign_changes_at=zeros, R_mean_min=float(R0.min()), R_mean_max=float(R0.max()),
                cell_labels=labs, t=t.tolist())


def strip(d):
    return {k: v for k, v in d.items() if k not in ("cell_labels", "t")}


def kernel(kind):
    def f(t, sd):
        c = 5 * sd
        if kind == "A":
            return -c * (0.3 + 0.7 * np.exp(-t / 150.0))
        g = t * np.exp(-t / 150.0)
        g = g / (150.0 * np.exp(-1))
        return -c * np.exp(-t / 60.0) + 0.6 * c * g
    return f


def truth(kind, t):
    R = rhat(t, kernel(kind)(t, 1.0)[None, :], grid_for(t[-1]))
    return "calm B" if sign_class(R)[0] == 2 else "calm A"


def fig4_sets():
    f4 = loadfig(4)
    for e in ("exp1", "exp2"):
        x = getattr(f4.timeseries.RBplus, e)
        yield e, np.asarray(x.time, float), np.asarray(x.FRET, float)


def rule_s(rng):
    out, cond_ok, cell_ok = {}, True, True
    for e, t, F in fig4_sets():
        row = {}
        for kind in ("A", "B"):
            res = analyze(t, F, 300.0, 300.0, 925.0, rng, add=kernel(kind))
            tr = truth(kind, np.array(res["t"]))
            c, n = res["counts"], res["n_cells"]
            wrong = n - c[tr] - c["unresolved"]
            row[kind] = dict(truth=tr, label=res["label"], frac_B_boot=res["frac_B_boot"], n=n, right=c[tr],
                             unresolved=c["unresolved"], wrong=wrong)
            cond_ok &= res["label"] == tr
            cell_ok &= (c[tr] + c["unresolved"]) / n >= 0.95 and wrong / n <= 0.02
        out[e] = row
        print("S3-s", e, json.dumps(row), flush=True)
    return dict(condition_part="pass" if cond_ok else "fail", cell_part="pass" if cell_ok else "fail",
                verdict="pass" if cond_ok and cell_ok else "fail", per_exp=out)


def rule_n(rng):
    out, ok = {}, True
    for e, t, F in fig4_sets():
        for t0 in (300.0, 2000.0):
            res = analyze(t, F, t0, 300.0, 925.0, rng)
            fb = res["counts"]["calm B"] / res["n_cells"]
            out[f"{e}|{t0:.0f}"] = dict(strip(res), frac_cells_B=fb)
            ok &= res["label"] != "calm B" and fb <= 0.05
            print("S3-n", e, t0, res["label"], res["counts"], flush=True)
    return dict(verdict="pass" if ok else "fail", per_set=out)


def steps(t, F):
    mu = F.mean(axis=0)
    d = np.diff(mu)
    i_add, i_rem = int(np.argmin(d)), int(np.argmax(d))
    t_add, t_rem = float(t[i_add]), float(t[i_rem])
    assert abs(t_add - 625) <= 10 and abs(t_rem - 1562) <= 10, (t_add, t_rem)
    return t_add, t_rem


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    s = rule_s(rng)
    n = rule_n(rng)
    f1 = loadfig(1)
    t, F = np.asarray(f1.timeseries.time, float), np.asarray(f1.timeseries.FRET, float)
    t_add, t_rem = steps(t, F)
    add = analyze(t, F, t_add, 300.0, t_rem - 10 - t_add, rng)
    rem = analyze(t, F, t_rem, 120.0, t[-1] - t_rem, rng)
    print("S3-1", add["label"], add["counts"], "| S3-2", rem["label"], rem["counts"], flush=True)
    prec = np.asarray(f1.analysis.precision, float)
    A = [p for p, l in zip(prec, add["cell_labels"]) if l == "calm A"]
    B = [p for p, l in zip(prec, add["cell_labels"]) if l == "calm B"]
    s3 = dict(n_A=len(A), n_B=len(B), median_A=float(np.median(A)) if A else None,
              median_B=float(np.median(B)) if B else None)
    if len(B) >= 5 and len(A) >= 1:
        s3["p_mannwhitney"] = float(mannwhitneyu(B, A, alternative="two-sided").pvalue)
    else:
        s3["verdict"] = "not testable"
    claim_E = add["label"] == "calm B" and s["condition_part"] == "pass" and n["verdict"] == "pass"
    claim_cells = s["verdict"] == "pass" and n["verdict"] == "pass"
    res = dict(steps=dict(t_add=t_add, t_rem=t_rem), S3_s=s, S3_n=n, S3_1=strip(add), S3_2=strip(rem), S3_3=s3,
               cell_labels_add=add["cell_labels"], cell_labels_rem=rem["cell_labels"],
               claim_against_E=claim_E, claim_at_cell_level_allowed=claim_cells)
    (ROOT / "results" / "e79_s3_ecoli.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k.startswith(("claim", "S3_3", "steps"))}))
    print("S3-s", s["condition_part"], s["cell_part"], "| S3-n", n["verdict"])
