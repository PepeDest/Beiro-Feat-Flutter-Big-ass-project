"""K4b of docs/K4.md (rules written 2026-12-12, before this analysis): the test of Theorem 4 on the kernel from nuclear
Msn2 to a YFP reporter, per promoter (Zenodo 2755026, CC BY 4.0).

Implementation details fixed before the run: a value is missing if MSN2_RFP and YFP are both 0 or one is not finite.
Missing inputs inside a cell are filled by linear interpolation in time (they enter the lags). Inputs before the first
time point take the first value. The cell constant a_c is removed by subtracting the cell means over the valid rows.

    python experiments/e46_k4b_msn2.py
"""
import argparse, json, os, pathlib
import numpy as np
import scipy.io as sio

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
DT = 2.5
L = 40
LAM_GRID = 10.0 ** np.linspace(-2, -0.5, 151)
MARGIN_LAMBDAS = (1 / 60, 1 / 30)
RATIO = np.concatenate([[0.0], np.geomspace(1e-2, 1e2, 41)])
N_BOOT = 200
SIGN_TOL = 1e-8
RIDGE = 10.0 ** np.arange(-4, 2.5, 0.5)
E_REAL = np.exp(-np.outer(LAM_GRID, DT * np.arange(L + 1)))
D2 = np.diff(np.eye(L + 1), 2, axis=0)
P_K = D2.T @ D2
PROMOTERS = ["ALD3", "DCS2", "DDR2", "HXK1", "RTN2", "SIP18", "TKL2", "pSIP18_mut6", "pSIP18_mut21"]


def load_promoter(d):
    """Returns a list of experiments, each a list of cells (u, y, valid)."""
    exps = []
    for f in sorted(os.listdir(d)):
        if not f.endswith("_size.mat"):
            continue
        m = sio.loadmat(os.path.join(d, f), squeeze_me=True)
        U, Y = np.asarray(m["MSN2_RFP"], float), np.asarray(m["YFP"], float)
        cells = []
        for u, y in zip(np.atleast_2d(U), np.atleast_2d(Y)):
            valid = np.isfinite(u) & np.isfinite(y) & ~((u == 0) & (y == 0))
            if valid.sum() < L // 2:
                continue
            t = np.arange(len(u))
            uf = np.interp(t, t[valid], u[valid])
            cells.append((uf, y, valid))
        if cells:
            exps.append((f, cells))
    return exps


def lagmat(u):
    n = len(u)
    t = np.arange(n)[:, None] - np.arange(L + 1)[None, :]
    return u[np.clip(t, 0, None)]


def cell_stats(u, y, valid):
    X = lagmat(u)[valid]
    yy = y[valid]
    X = X - X.mean(0)
    yy = yy - yy.mean()
    return X.T @ X, X.T @ yy, X, yy


class Promoter:
    def __init__(self, exps):
        self.exp_of, self.XX, self.Xy, self.rows = [], [], [], []
        for e, (_, cells) in enumerate(exps):
            for u, y, v in cells:
                A, b, X, yy = cell_stats(u, y, v)
                self.exp_of.append(e); self.XX.append(A); self.Xy.append(b); self.rows.append((X, yy))
        self.exp_of = np.array(self.exp_of)
        self.XX = np.array(self.XX)
        self.Xy = np.array(self.Xy)
        self.n_exp = len(exps)
        self.scale = np.trace(self.XX.sum(0)) / (L + 1)

    def solve(self, w, ridge):
        A = np.tensordot(w, self.XX, 1) + ridge * self.scale * w.sum() / len(w) * P_K
        return np.linalg.solve(A, w @ self.Xy)

    def cv_ridge(self):
        fold = self.exp_of % 5
        best = (np.inf, None)
        for rg in RIDGE:
            err = 0.0
            for f in range(5):
                tr = (fold != f).astype(float)
                if tr.sum() == 0 or tr.sum() == len(tr):
                    continue
                K = self.solve(tr, rg)
                for i in np.where(fold == f)[0]:
                    X, yy = self.rows[i]
                    err += np.sum((yy - X @ K) ** 2)
            if err < best[0]:
                best = (err, rg)
        return float(best[1])

    def r2_loeo(self, ridge):
        out = []
        for e in range(self.n_exp):
            tr = (self.exp_of != e).astype(float)
            K = self.solve(tr, ridge)
            ss_r = ss_t = 0.0
            for i in np.where(self.exp_of == e)[0]:
                X, yy = self.rows[i]
                ss_r += np.sum((yy - X @ K) ** 2)
                ss_t += np.sum(yy ** 2)
            out.append(1 - ss_r / ss_t if ss_t > 0 else np.nan)
        return out


def sign_change(Kreal):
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
    out = []
    k = DT * np.arange(L + 1)
    for lam in MARGIN_LAMBDAS:
        z = lam * (1 + 1j * RATIO)
        Kz = np.exp(-np.outer(z, k)) @ K
        Kn = np.where(np.real(Kz) < 0, -Kz, Kz)
        bad = np.abs(np.angle(Kn)) >= np.pi / 2 - np.arctan(RATIO)
        out.append(float(RATIO[np.argmax(bad)]) if bad.any() else float("inf"))
    return out


def boot(pr, ridge, rng):
    n = len(pr.exp_of)
    out = np.empty((N_BOOT, L + 1))
    for b in range(N_BOOT):
        w = np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
        out[b] = pr.solve(w, ridge)
    return out


def synthetic(exps, pr_real, K_real, ridge, rng):
    k = DT * np.arange(L + 1)
    from scipy.stats import gamma
    gA = gamma.pdf(k, 3, scale=8.0)
    gS = gamma.pdf(k, 3, scale=20.0)
    amp = float(np.max(np.abs(K_real)))
    kern = {"calm A": amp * gA / gA.max(), "calm B": amp * (gA - 2 * gS) / gA.max()}
    res = {}
    for true, Kt in kern.items():
        syn, i = [], 0
        for f, cells in exps:
            cs = []
            for u, y, v in cells:
                X, yy = pr_real.rows[i]
                r = np.zeros(len(y))
                r[v] = yy - X @ K_real
                cs.append((u, lagmat(u) @ Kt + r, v))
                i += 1
            syn.append((f, cs))
        pr = Promoter(syn)
        lab = label(boot(pr, ridge, rng))
        res[true] = dict(label=lab, ok=bool(lab == true))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=str(ROOT / "data_open" / "k4b" / "raw" / "2018_DataForPaper"))
    a = ap.parse_args()
    out, n_syn, n_fit = {}, 0, 0
    for j, p in enumerate(PROMOTERS):
        rng = np.random.default_rng([4601, j])
        exps = load_promoter(os.path.join(a.data, p))
        pr = Promoter(exps)
        ridge = pr.cv_ridge()
        K = pr.solve(np.ones(len(pr.exp_of)), ridge)
        kb = boot(pr, ridge, rng)
        r2 = pr.r2_loeo(ridge)
        mb = np.array([margins(x) for x in kb])
        sy = synthetic(exps, pr, K, ridge, rng)
        Kh0 = kb.sum(1) * DT
        out[p] = dict(n_exp=len(exps), n_cells=len(pr.exp_of), ridge=ridge, K=K.tolist(), Khat=(E_REAL @ K).tolist(),
                      label=label(kb), Khat0=float(K.sum() * DT), Khat0_ci=[float(np.percentile(Kh0, 2.5)),
                                                                           float(np.percentile(Kh0, 97.5))],
                      margins=margins(K), margins_ci=[[float(np.percentile(mb[:, i], 2.5)),
                                                       float(np.percentile(mb[:, i], 97.5))] for i in range(2)],
                      r2_median=float(np.nanmedian(r2)), r2=r2, synthetic=sy)
        n_syn += all(v["ok"] for v in sy.values())
        n_fit += out[p]["r2_median"] >= 0.3
        print(p, out[p]["n_exp"], out[p]["n_cells"], "ridge", ridge, "label", out[p]["label"], "R2",
              round(out[p]["r2_median"], 3), "margins", out[p]["margins"], "syn", {k: v["label"] for k, v in sy.items()},
              flush=True)
    verdicts = {"K4b-s": "pass" if n_syn >= 8 else "fail", "K4b-fit": "pass" if n_fit >= 6 else "fail",
                "K4b-1": "descriptive"}
    (ROOT / "results" / "e46_k4b_msn2.json").write_text(json.dumps(dict(rules="docs/K4.md", verdicts=verdicts,
                                                                        promoters=out)))
    print(verdicts)


if __name__ == "__main__":
    main()
