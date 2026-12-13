"""K4d of docs/K4d.md (rules written 2026-12-13, before this analysis): NF-kB (RelA) in mouse macrophages after one
step of five ligands at 3 to 5 doses. Data: Dryad doi:10.5061/dryad.8cz8w9h3d (CC0), file Exp_data_Ade.mat, read by
experiments/e52_k4d_load.py into data_open/k4d/k4d_table.npz (not in git).

    python -I experiments/e52_k4d_load.py
    python experiments/e52_k4d.py --smoke     # K4d-s only (synthetic cells), no stimulated cell is labelled
    python experiments/e52_k4d.py             # all rules, into results/e52_k4d.json
"""
import argparse, json, math, pathlib
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / "data_open" / "k4d" / "k4d_table.npz"
DT = 5.0                                                          # minutes between frames
NB = 200
SEED = 20261213
GRIDS = {"main": (480.0, np.logspace(math.log10(3 / 480), -1, 101)),
         "wide": (690.0, np.logspace(math.log10(3 / 690), -1, 101))}
CTRL_EXPTS = (757, 783)
TOP = {"TNF": "x10", "LPS": "x100", "Pam3CSK": "x1000", "CpG": "x1000", "polyIC": "x100"}


def load():
    t = np.load(DATA)
    return dict(Y=t["time_series"], lig=t["Ligand"], dose=t["Dose"], expt=t["ExptID"].ravel().astype(int))


def prep(y, T):
    """The window [0, T] with inner gaps filled, or None if the cell does not enter."""
    k = int(round(T / DT))
    w = y[:k + 1]
    ok = ~np.isnan(w)
    if not ok[0] or not ok[-1] or (~ok).sum() > 3:
        return None
    tt = DT * np.arange(k + 1)
    return np.interp(tt, tt[ok], w[ok])


def drift(Y, idx, T):
    """Median over the control cells idx of y(t) - y(0) on the window (cells that enter only)."""
    W = [prep(Y[i], T) for i in idx]
    W = np.array([w - w[0] for w in W if w is not None])
    return np.median(W, axis=0), len(W)


def library(Y, idx, d, T):
    """The noise library: the residuals w - w(0) - d of the control cells idx (cells that enter only), and the row
    of each cell index."""
    rows, pos = [], {}
    for i in idx:
        w = prep(Y[i], T)
        if w is not None:
            pos[int(i)] = len(rows)
            rows.append(w - w[0] - d)
    return np.array(rows), pos


def rhat(t, r, lam):
    return np.trapezoid(np.exp(-np.outer(lam, t)) * r[None, :], t, axis=1)


def sign_change(R):
    m = np.abs(R) > 1e-8 * np.max(np.abs(R))
    s = np.sign(R[m])
    return bool(s.min() < 0 < s.max())


def lab_of(f):
    return "calm B" if f >= 0.95 else ("calm A" if 1 - f >= 0.95 else "unresolved")


def label_cell(r, lam, rng, lib, skip=None):
    """r: the response of one cell. Each bootstrap copy adds the residual of one random control cell (not the row
    skip). This adds the slow wander and the frame noise of a real unstimulated cell, so the labels are conservative."""
    t = DT * np.arange(len(r))
    rows = np.arange(len(lib)) if skip is None else np.delete(np.arange(len(lib)), skip)
    ch = 0
    for j in rng.choice(rows, NB):
        ch += sign_change(rhat(t, r + lib[j], lam))
    return lab_of(ch / NB), ch / NB


def label_mean(R, lam, rng):
    """R: (cells, frames) responses. The label of the mean, with a bootstrap over the cells."""
    t = DT * np.arange(R.shape[1])
    m = R.mean(0)
    ch = sum(sign_change(rhat(t, R[rng.integers(0, len(R), len(R))].mean(0), lam)) for _ in range(NB))
    return dict(label=lab_of(ch / NB), frac_change=ch / NB, point_change=sign_change(rhat(t, m, lam)), n=len(R),
                r_at_h=[round(float(m[int(h * 60 / DT)]), 4) for h in range(0, int(t[-1] / 60) + 1)],
                t_max_min=float(t[np.argmax(m)]), max_r=float(m.max()), min_r=float(m.min()),
                t_min_min=float(t[np.argmin(m)]))


def gamma2(t, a):
    return t * np.exp(-t / a) / a ** 2


def synthetic(D, rng):
    """K4d-s: control cells (their own noise, drift from all control cells) plus a known response."""
    T, lam = GRIDS["main"]
    t = DT * np.arange(int(T / DT) + 1)
    A1 = 30.0 * math.e                                            # peak 1.0 at t = 30 min
    shapes = {"A": lambda x: A1 * gamma2(x, 30.0),
              "B": lambda x: A1 * gamma2(x, 30.0) - 2 * A1 * gamma2(x, 90.0)}   # R changes sign at 1/115 per min
    ctrl = np.flatnonzero(D["lig"] == "none")
    d, _ = drift(D["Y"], ctrl, T)
    lib, pos = library(D["Y"], ctrl, d, T)
    tf = np.linspace(0, T, 96001)
    out = {}
    for k, f in shapes.items():
        truth = sign_change(rhat(tf, f(tf), lam))
        labs, R = [], []
        for i in ctrl:
            w = prep(D["Y"][i], T)
            if w is None:
                continue
            ws = w + f(t)
            r = ws - ws[0] - d
            labs.append(label_cell(r, lam, rng, lib, skip=pos[int(i)])[0])
            R.append(r)
        mean = label_mean(np.array(R), lam, rng)
        right = "calm B" if truth else "calm A"
        wrong = "calm A" if truth else "calm B"
        n = len(labs)
        out[k] = dict(truth=right, n=n, right=labs.count(right), unresolved=labs.count("unresolved"),
                      wrong=labs.count(wrong), mean_label=mean["label"])
    ok = all(v["mean_label"] == v["truth"] for v in out.values())          # the cell counts are descriptive
    out["verdict"] = "pass" if ok else "fail"
    return out


def run_groups(D, gridname, rng, base="main"):
    T, lam = GRIDS[gridname]
    Y = D["Y"]
    ctrl = np.flatnonzero(D["lig"] == "none")
    d_all, n_ctrl = drift(Y, ctrl, T)
    if base == "no_drift":
        d_all = np.zeros_like(d_all)
    lib, _ = library(Y, ctrl, d_all, T)
    res, cells = {}, []
    keys = sorted({(l, z) for l, z in zip(D["lig"], D["dose"]) if l != "none"})
    for l, z in keys:
        idx = np.flatnonzero((D["lig"] == l) & (D["dose"] == z))
        labs, R = [], []
        for i in idx:
            w = prep(Y[i], T)
            if w is None:
                continue
            w0 = 0.5 * (w[0] + w[1]) if base == "two_frames" else w[0]
            r = w - w0 - d_all
            lab = label_cell(r, lam, rng, lib)[0]
            R.append(r)
            labs.append(lab)
            cells.append((l, z, lab))
        mean = label_mean(np.array(R), lam, rng) if R else None
        res[f"{l}|{z}"] = dict(n=len(labs), calm_A=labs.count("calm A"), calm_B=labs.count("calm B"),
                               unresolved=labs.count("unresolved"), mean=mean)
    return res, cells, n_ctrl


def null_ctrl(D, rng):
    """K4d-0: control cells of one experiment, with the drift from the other control experiment."""
    T, lam = GRIDS["main"]
    Y = D["Y"]
    out = {}
    for a, b in (CTRL_EXPTS, CTRL_EXPTS[::-1]):
        ia = np.flatnonzero((D["lig"] == "none") & (D["expt"] == a))
        ib = np.flatnonzero((D["lig"] == "none") & (D["expt"] == b))
        d, _ = drift(Y, ib, T)
        lib, _ = library(Y, ib, d, T)
        R = np.array([w - w[0] - d for w in (prep(Y[i], T) for i in ia) if w is not None])
        labs = [label_cell(r, lam, rng, lib)[0] for r in R]
        out[str(a)] = dict(n=len(labs), calm_A=labs.count("calm A"), calm_B=labs.count("calm B"),
                           unresolved=labs.count("unresolved"), mean=label_mean(R, lam, rng))
    out["verdict"] = "pass" if all(out[str(a)]["mean"]["label"] != "calm B" for a in CTRL_EXPTS) else "fail"
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    D = load()
    rng = np.random.default_rng(SEED)
    res = {"K4d-s": synthetic(D, rng)}
    if a.smoke:
        print(json.dumps(res, indent=1))
        return
    res["K4d-0"] = null_ctrl(D, rng)
    main_g, cells, nc = run_groups(D, "main", rng)
    res["K4d-1"] = dict(main=main_g, n_ctrl_for_drift=nc)
    wide_g, _, _ = run_groups(D, "wide", rng)
    res["K4d-1"]["wide"] = wide_g
    top = {l: main_g[f"{l}|{z}"]["mean"]["label"] for l, z in TOP.items()}
    labs = set(top.values())
    if "calm A" in labs and "calm B" in labs:
        v2 = "ligands differ"
    elif labs in ({"calm A"}, {"calm B"}):
        v2 = "same label"
    else:
        v2 = "unclear"
    res["K4d-2"] = dict(top_dose_mean_labels=top, verdict=v2)
    # K4d-3 (descriptive): the mean label by dose, for each ligand, on both grids
    k3 = {}
    for key, v in main_g.items():
        l, z = key.split("|")
        k3.setdefault(l, {})[z] = dict(main=v["mean"]["label"], wide=wide_g[key]["mean"]["label"] if wide_g[key]["mean"] else None)
    res["K4d-3"] = k3
    # sensitivity (descriptive)
    res["sensitivity"] = {}
    for base in ("no_drift", "two_frames"):
        g, _, _ = run_groups(D, "main", rng, base=base)
        res["sensitivity"][base] = {k: dict(n=v["n"], calm_A=v["calm_A"], calm_B=v["calm_B"], unresolved=v["unresolved"],
                                            mean_label=v["mean"]["label"]) for k, v in g.items() if TOP.get(k.split("|")[0]) == k.split("|")[1]}
    (ROOT / "results" / "e52_k4d.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k not in ("K4d-1",)}, indent=1))


if __name__ == "__main__":
    main()
