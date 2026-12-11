"""K4a of docs/K4.md (rules written 2026-12-12, before this analysis): the test of Theorem 4 on the ERK kernel of single
cells, from light pulses at random times (Zenodo 7808385, CC BY 4.0).

    python experiments/e45_k4a_erk.py [--data data_open/k4a/raw/Nalecz-Jawecki_et_al--Source_Data/interval_encoding]
"""
import argparse, csv, json, os, pathlib, sys
import numpy as np
from scipy.interpolate import BSpline

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
FILES = [f"min3_mean{m}.csv" for m in (20, 25, 30, 35, 40, 50)]
L = 120                                   # kernel length in minutes
KNOT = 360                                # knot spacing of the baseline spline
LAM_GRID = 10.0 ** np.linspace(-2, 0, 201)
MARGIN_LAMBDAS = (1 / 60, 1 / 30, 1 / 10)
RATIO = np.concatenate([[0.0], np.geomspace(1e-2, 1e2, 41)])
N_BOOT = 200
BLOCK = 60
CV_BLOCK = 200
MIN_LEN = 1000
SIGN_TOL = 1e-8
RIDGE = 10.0 ** np.arange(-4, 2.5, 0.5)
E_REAL = np.exp(-np.outer(LAM_GRID, np.arange(L + 1)))


def load(path):
    """Returns (u, cells): u[t] for t = 0..T-1, cells = list of (t0, y) for the longest stretch without a gap."""
    rows = {}
    pulses = set()
    T = 0
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            t = int(float(r["time_in_minutes"]))
            T = max(T, t + 1)
            if r["is_light_pulse"] in ("1", "1.0"):
                pulses.add(t)
            if r["is_preselected"] not in ("True", "true", "1"):
                continue
            v = r["nuc_ERKKTR_intensity_mean_normalized_with_image"]
            try:
                v = float(v)
            except ValueError:
                continue
            if not np.isfinite(v) or v <= 0:
                continue
            rows.setdefault(r["track_id"], {})[t] = -np.log(v)
    u = np.zeros(T)
    u[sorted(pulses)] = 1.0
    cells = []
    for tid in sorted(rows, key=lambda x: int(float(x))):
        d = rows[tid]
        ts = sorted(d)
        best, start = (0, None), ts[0]
        for a, b in zip(ts, ts[1:] + [None]):
            if b is None or b != a + 1:
                if a - start + 1 > best[0]:
                    best = (a - start + 1, start)
                if b is not None:
                    start = b
        if best[0] >= MIN_LEN:
            t0 = best[1]
            cells.append((tid, t0, np.array([d[t] for t in range(t0, t0 + best[0])])))
    return u, cells


def lagmat(u, t0, n):
    t = np.arange(t0, t0 + n)[:, None] - np.arange(L + 1)[None, :]
    return np.where(t >= 0, u[np.clip(t, 0, None)], 0.0)


def spline_basis(n):
    x = np.arange(n, dtype=float)
    inner = np.arange(KNOT, n - 1, KNOT, dtype=float)
    k = 3
    t = np.concatenate([[0.0] * (k + 1), inner, [float(n - 1)] * (k + 1)])
    return BSpline.design_matrix(x, t, k).toarray()


D2 = np.diff(np.eye(L + 1), 2, axis=0)
P_K = D2.T @ D2


class Cell:
    def __init__(self, u, t0, y, ridge):
        self.n = len(y)
        self.U = lagmat(u, t0, self.n)
        self.S = spline_basis(self.n)
        self.X = np.hstack([self.U, self.S])
        self.scale = np.trace(self.U.T @ self.U) / (L + 1)
        P = np.zeros((self.X.shape[1],) * 2)
        P[:L + 1, :L + 1] = ridge * self.scale * P_K
        self.P = P
        self.M = np.linalg.solve(self.X.T @ self.X + P, self.X.T)
        self.y = y
        self.coef = self.M @ y
        self.fit = self.X @ self.coef
        self.resid = y - self.fit

    @property
    def K(self):
        return self.coef[:L + 1]

    @property
    def base(self):
        return self.S @ self.coef[L + 1:]

    def boot(self, rng, n_boot=N_BOOT):
        nb = int(np.ceil(self.n / BLOCK))
        starts = np.arange(0, self.n, BLOCK)
        out = np.empty((n_boot, L + 1))
        for b in range(n_boot):
            pick = rng.integers(0, len(starts), nb)
            r = np.concatenate([self.resid[s:s + BLOCK] for s in starts[pick]])[:self.n]
            if len(r) < self.n:
                r = np.concatenate([r, self.resid[:self.n - len(r)]])
            out[b] = (self.M @ (self.fit + r))[:L + 1]
        return out

    def r2_pulse(self):
        blk = (np.arange(self.n) // CV_BLOCK) % 2
        tr, te = blk == 1, blk == 0
        X = self.X[tr]
        c = np.linalg.solve(X.T @ X + self.P, X.T @ self.y[tr])
        target = self.y[te] - self.S[te] @ c[L + 1:]
        pred = self.U[te] @ c[:L + 1]
        ss = np.sum((target - target.mean()) ** 2)
        return float(1 - np.sum((target - pred) ** 2) / ss) if ss > 0 else float("nan")


def sign_change(Kreal):
    """Kreal: (..., n_grid). True if K changes sign on the grid (points below SIGN_TOL max |K| do not count)."""
    m = np.max(np.abs(Kreal), axis=-1, keepdims=True)
    sg = np.where(np.abs(Kreal) > SIGN_TOL * m, np.sign(Kreal), 0.0)
    return (np.max(sg, axis=-1) > 0) & (np.min(sg, axis=-1) < 0)


def label(Kboot):
    ch = sign_change(Kboot @ E_REAL.T)
    if ch.mean() >= 0.95:
        return "calm B"
    if (~ch).mean() >= 0.95:
        return "calm A"
    return "unresolved"


def margins(K):
    """Timing margin of Corollary 4.2 at each lambda of MARGIN_LAMBDAS: the smallest Omega/lambda with label B."""
    out = []
    k = np.arange(L + 1)
    for lam in MARGIN_LAMBDAS:
        z = lam * (1 + 1j * RATIO)
        Kz = np.exp(-np.outer(z, k)) @ K
        Kn = np.where(np.real(Kz) < 0, -Kz, Kz)
        phi = np.angle(Kn)
        theta = np.arctan(RATIO)
        bad = np.abs(phi) >= np.pi / 2 - theta
        out.append(float(RATIO[np.argmax(bad)]) if bad.any() else float("inf"))
    return out


def cv_ridge(u, cells):
    """One ridge weight per file: 5-fold CV over time blocks of CV_BLOCK min on the mean of the cells."""
    T = len(u)
    acc, cnt = np.zeros(T), np.zeros(T)
    for _, t0, y in cells:
        acc[t0:t0 + len(y)] += y - y.mean()
        cnt[t0:t0 + len(y)] += 1
    ok = cnt >= max(1, 0.5 * len(cells))
    idx = np.where(ok)[0]
    t0, t1 = idx[0], idx[-1] + 1
    ym = acc[t0:t1] / np.maximum(cnt[t0:t1], 1)
    n = t1 - t0
    U, S = lagmat(u, t0, n), spline_basis(n)
    X = np.hstack([U, S])
    scale = np.trace(U.T @ U) / (L + 1)
    fold = (np.arange(n) // CV_BLOCK) % 5
    best = (np.inf, None)
    for rg in RIDGE:
        P = np.zeros((X.shape[1],) * 2)
        P[:L + 1, :L + 1] = rg * scale * P_K
        err = 0.0
        for f in range(5):
            tr, te = fold != f, fold == f
            c = np.linalg.solve(X[tr].T @ X[tr] + P, X[tr].T @ ym[tr])
            err += np.sum((ym[te] - X[te] @ c) ** 2)
        if err < best[0]:
            best = (err, rg)
    return float(best[1])


def gamma_pdf(k, shape, scale):
    from scipy.stats import gamma
    return gamma.pdf(k, shape, scale=scale)


def summarize(u, cell_list, ridge, rng):
    labels, Ks, r2, marg = [], [], [], []
    for _, t0, y in cell_list:
        c = Cell(u, t0, y, ridge)
        kb = c.boot(rng)
        labels.append(label(kb))
        Ks.append(c.K)
        r2.append(c.r2_pulse())
        marg.append(margins(c.K))
    Ks = np.array(Ks)
    mean_boot = np.array([Ks[rng.integers(0, len(Ks), len(Ks))].mean(0) for _ in range(N_BOOT)])
    mK = Ks.mean(0)
    mb = np.array([margins(k) for k in mean_boot])
    return dict(n=len(cell_list), labels={k: labels.count(k) for k in ("calm A", "calm B", "unresolved")},
                cell_labels=labels, mean_label=label(mean_boot), mean_K=mK.tolist(),
                mean_Khat=(E_REAL @ mK).tolist(), mean_Khat0=float(mK.sum()),
                mean_Khat0_ci=[float(np.percentile(mean_boot.sum(1), 2.5)), float(np.percentile(mean_boot.sum(1), 97.5))],
                mean_margins=margins(mK), mean_margins_ci=[[float(np.percentile(mb[:, i], 2.5)),
                                                            float(np.percentile(mb[:, i], 97.5))] for i in range(3)],
                r2_median=float(np.nanmedian(r2)), r2=r2, cell_margins=marg)


def synthetic(u, cells, ridge, amp, rng):
    k = np.arange(L + 1, dtype=float)
    gA = gamma_pdf(k, 2, 5)
    gS = gamma_pdf(k, 2, 20)
    kern = {"calm A": amp * gA / gA.max(), "calm B": amp * (gA - 2 * gS) / gA.max()}
    base = cells[:50]
    out = {}
    for true, K in kern.items():
        syn = []
        for rep in range(2):
            for tid, t0, y in base:
                c = Cell(u, t0, y, ridge)
                r = c.resid
                if rep == 1:
                    starts = np.arange(0, c.n, BLOCK)
                    r = np.concatenate([c.resid[s:s + BLOCK] for s in rng.permutation(starts)])
                syn.append((tid, t0, c.base + c.U @ K + r))
        s = summarize(u, syn, ridge, rng)
        right = s["labels"][true]
        wrong = s["labels"]["calm B" if true == "calm A" else "calm A"]
        out[true] = dict(mean_label=s["mean_label"], right=right, wrong=wrong, unresolved=s["labels"]["unresolved"],
                         n=s["n"], ok=bool(s["mean_label"] == true and (right + s["labels"]["unresolved"]) >= 0.95 * s["n"]
                                           and wrong <= 0.02 * s["n"]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=str(ROOT / "data_open" / "k4a" / "raw" / "Nalecz-Jawecki_et_al--Source_Data"
                                          / "interval_encoding"))
    ap.add_argument("--files", nargs="*", default=FILES)
    a = ap.parse_args()
    res, syn_ok, fit_ok = {}, [], []
    for i, f in enumerate(a.files):
        rng = np.random.default_rng([4501, i])
        u, cells = load(os.path.join(a.data, f))
        ridge = cv_ridge(u, cells)
        s = summarize(u, cells, ridge, rng)
        amp = float(np.max(np.abs(s["mean_K"])))
        sy = synthetic(u, cells, ridge, amp, rng)
        s.update(file=f, ridge=ridge, n_pulses=int(u.sum()), synthetic=sy)
        res[f] = s
        syn_ok.append(all(v["ok"] for v in sy.values()))
        fit_ok.append(s["r2_median"] >= 0.2)
        print(f, "cells", s["n"], "ridge", ridge, "R2", round(s["r2_median"], 3), "mean", s["mean_label"],
              "Khat0", round(s["mean_Khat0"], 4), s["mean_Khat0_ci"], s["labels"], "margins", s["mean_margins"],
              "syn", {k: (v["mean_label"], v["right"], v["wrong"], v["unresolved"]) for k, v in sy.items()}, flush=True)
    verdicts = {"K4a-s": "pass" if all(syn_ok) else "fail",
                "K4a-fit": "pass" if sum(fit_ok) >= 4 else "fail",
                "K4a-1": "descriptive"}
    out = dict(rules="docs/K4.md", verdicts=verdicts, files=res)
    (ROOT / "results" / "e45_k4a_erk.json").write_text(json.dumps(out))
    print(verdicts)


if __name__ == "__main__":
    main()
