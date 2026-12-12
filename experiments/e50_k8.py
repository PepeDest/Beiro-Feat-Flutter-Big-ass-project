"""K8 of docs/K8.md (rules written 2026-12-12, before this analysis): E. coli growth after the first ampicillin pulse
and survival of the same cell. Data: Dryad doi:10.5061/dryad.rr4xgxdbj (CC0), in data_open/k8/raw (not in git).

    python experiments/e50_k8.py
"""
import csv, json, math, pathlib
from collections import Counter
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / "data_open" / "k8" / "raw" / "COMPLETE_DATA_1_2_EXP_06.csv"
NB = 200
GRIDS = {"main": (120.0, np.logspace(math.log10(1 / 40), -1, 61), 45),
         "wide": (270.0, np.logspace(math.log10(1 / 90), -1, 101), 82)}   # T, lambda grid, last valid frame needed
T0 = 60.0                                                                # start of the first exposure (min)


def load():
    rows = list(csv.reader(open(DATA, encoding="utf-8")))
    f = lambda x: np.nan if x in ("NA", "") else float(x)
    A = np.array([[f(x) for x in r] for r in rows[1:]])
    cells = []
    for r in A:
        S, D = r[6:356], r[706:1056]
        valid = np.where(~np.isnan(S))[0]
        last = int(valid.max())
        ratio = S[1:] / S[:-1]                                           # ratio j/j-1 for j = 1..349
        g = np.log(ratio) / 4.0
        bad = np.isnan(ratio) | (D[1:] == 1) | (ratio < 0.8) | (ratio > 1.4)
        g[bad] = np.nan
        tau = 4.0 * np.arange(1, 350) - 2.0 - T0
        cells.append(dict(aod=r[0], exp=int(r[1]), conc=int(r[3]), last=last, tau=tau, g=g))
    return cells


def prep(c, T, need_last, maxgap=5):
    """Pre-pulse values, the window [0, T] with gaps filled, or None if the cell does not enter."""
    if c["last"] < need_last:
        return None
    w = (c["tau"] >= -60) & (c["tau"] <= T)
    tau, g = c["tau"][w], c["g"][w]
    ok = ~np.isnan(g)
    run = 0
    for v in ok:                                                         # longest run of missing values
        run = 0 if v else run + 1
        if run > maxgap:
            return None
    pre = (tau < 0) & ok
    if pre.sum() < 3:
        return None
    gi = np.interp(tau, tau[ok], g[ok])
    tq = tau[(tau > 0) & (tau < T)]
    tt = np.concatenate([[0.0], tq, [T]])
    return dict(y_pre=g[pre], t=tt, y=np.interp(tt, tau, gi))


def rhat(t, r, lam):
    return np.trapezoid(np.exp(-np.outer(lam, t)) * r[None, :], t, axis=1)


def sign_change(R):
    m = np.abs(R) > 1e-8 * np.max(np.abs(R))
    s = np.sign(R[m])
    return bool(s.min() < 0 < s.max())


def blocks(n_src, n_out, rng, L=3):
    starts = rng.integers(0, n_src - L + 1, size=int(math.ceil(n_out / L)))
    return np.concatenate([np.arange(s, s + L) for s in starts])[:n_out]


def lab_of(f):
    return "calm B" if f >= 0.95 else ("calm A" if 1 - f >= 0.95 else "unresolved")


def label_cell(p, lam, rng):
    yp = p["y_pre"]; dev = yp - yp.mean()
    ch = 0
    for _ in range(NB):
        b = yp[blocks(len(yp), len(yp), rng)].mean()
        e = dev[blocks(len(yp), len(p["y"]), rng)]
        ch += sign_change(rhat(p["t"], p["y"] + e - b, lam))
    return lab_of(ch / NB), ch / NB


def label_mean(ps, T, lam, rng):
    g = np.arange(0.0, T + 1e-9, 1.0)
    rs = np.array([np.interp(g, p["t"], p["y"] - p["y_pre"].mean()) for p in ps])
    point = sign_change(rhat(g, rs.mean(0), lam))
    ch = 0
    for _ in range(NB):
        idx = rng.integers(0, len(ps), size=len(ps))
        ch += sign_change(rhat(g, rs[idx].mean(0), lam))
    m = rs.mean(0)
    return dict(label=lab_of(ch / NB), frac_change=ch / NB, point_change=point, n=len(ps),
                mean_r_at=dict((str(int(x)), float(m[int(x)])) for x in np.arange(0, T + 1, 10)),
                min_r=float(m.min()), t_min=float(g[np.argmin(m)]), max_r=float(m.max()), t_max=float(g[np.argmax(m)]))


def gamma2(t, a):
    return t * np.exp(-t / a) / a ** 2


def synthetic(cells, rng):
    T, lam, need = GRIDS["main"]
    A1, A2 = 0.005 * 15 * math.e, 0.005 * 30 * math.e
    shapes = {"A": lambda t: -A2 * gamma2(t, 30.0),
              "B": lambda t: -A1 * gamma2(t, 15.0) + 2.64 * A1 * gamma2(t, 40.0)}
    tf = np.linspace(0, T, 120001)
    out = {}
    for k, f in shapes.items():
        truth = sign_change(rhat(tf, f(tf), lam))
        ps, labs = [], []
        for c in cells:
            p = prep(c, T, need)
            if p is None:
                continue
            yp = p["y_pre"]; dev = yp - yp.mean()
            ys = yp.mean() + f(p["t"]) + dev[blocks(len(yp), len(p["t"]), rng)]
            q = dict(y_pre=yp, t=p["t"], y=ys)
            ps.append(q)
            labs.append(label_cell(q, lam, rng)[0])
        want = "calm B" if truth else "calm A"
        wrong = "calm A" if want == "calm B" else "calm B"
        n = len(labs); cnt = Counter(labs)
        m = label_mean(ps, T, lam, rng)
        out[k] = dict(true_label=want, n=n, counts=dict(cnt), right_or_unres=(cnt[want] + cnt["unresolved"]) / n,
                      wrong=cnt[wrong] / n, mean_label=m["label"])
        print("K8-s", k, out[k], flush=True)
    ok = all(out[k]["mean_label"] == out[k]["true_label"] and out[k]["right_or_unres"] >= 0.95
             and out[k]["wrong"] <= 0.02 for k in shapes)
    out["verdict"] = "pass" if ok else "fail"
    return out


def strat_test(rows, outcome, nsim=100000, seed=0):
    """rows: (conc, label, outcome 0/1) of resolved cells. T = number of outcome-1 cells among calm B, labels permuted
    within each concentration (done by the equivalent hypergeometric draws)."""
    rng = np.random.default_rng(seed)
    strata = sorted(set(r[0] for r in rows))
    Tobs, ET, sims = 0, 0.0, np.zeros(nsim)
    tab = {}
    for s in strata:
        rs = [r for r in rows if r[0] == s]
        n = len(rs); nB = sum(r[1] == "calm B" for r in rs); D = sum(r[2] for r in rs)
        dB = sum(r[2] for r in rs if r[1] == "calm B")
        tab[str(s)] = dict(n=n, calmB=nB, events=D, events_calmB=dB)
        Tobs += dB; ET += nB * D / n if n else 0.0
        if n and nB and D:
            sims += rng.hypergeometric(D, n - D, nB, size=nsim)
    p = float(np.mean(np.abs(sims - ET) >= abs(Tobs - ET) - 1e-12))
    nB_all = sum(r[1] == "calm B" for r in rows); D_all = sum(r[2] for r in rows)
    return dict(T_obs=Tobs, E_T=ET, p=p, n=len(rows), calmB=nB_all, events=D_all, by_conc=tab)


def main():
    rng = np.random.default_rng(20261215)
    cells = load()
    res, v = {}, {}
    res["K8_s"] = synthetic(cells, rng)
    v["K8_s"] = res["K8_s"]["verdict"]

    concs = sorted(set(c["conc"] for c in cells))
    k1, LAB = {}, {"main": {}, "wide": {}}
    for gname, (T, lam, need) in GRIDS.items():
        per = {}
        for cc in concs + ["all"]:
            idx = [i for i, c in enumerate(cells) if (cc == "all" or c["conc"] == cc)]
            ps, labs = [], []
            for i in idx:
                p = prep(cells[i], T, need)
                if p is None:
                    continue
                if cc == "all":
                    lab = LAB[gname][i]
                else:
                    lab = label_cell(p, lam, rng)[0]
                    LAB[gname][i] = lab
                ps.append(p); labs.append(lab)
            cnt = Counter(labs); n = len(labs)
            per[str(cc)] = dict(n_cells=len(idx), n_enter=n, counts=dict(cnt),
                                frac={k: cnt[k] / n for k in ("calm A", "calm B", "unresolved")} if n else None,
                                mean=label_mean(ps, T, lam, rng) if n >= 2 else None)
            print("K8-1", gname, cc, per[str(cc)]["n_enter"], per[str(cc)]["counts"],
                  per[str(cc)]["mean"]["label"] if per[str(cc)]["mean"] else None, flush=True)
        k1[gname] = per
    res["K8_1"] = k1
    v["K8_1"] = "descriptive"

    # survival
    rows2, rows3 = [], []
    for i, lab in LAB["main"].items():
        if lab == "unresolved":
            continue
        c = cells[i]
        tdeath = 4.0 * (c["last"] + 1) - T0
        died = int(c["aod"] < 350 and 120 < tdeath <= 270)
        rows2.append((c["conc"], lab, died))
        rows3.append((c["conc"], lab, int(c["aod"] == 350)))
    t2 = strat_test(rows2, "death in (120, 270]")
    res["K8_2"] = t2
    v["K8_2"] = ("not testable" if (t2["calmB"] < 10 or t2["events"] < 10)
                 else ("depends" if t2["p"] < 0.05 else "no evidence"))
    res["K8_3"] = strat_test(rows3, "alive at the end")
    v["K8_3"] = "descriptive"
    print("K8-2", v["K8_2"], t2, flush=True)
    print("K8-3", res["K8_3"], flush=True)

    out = dict(rules="docs/K8.md", data="Dryad doi:10.5061/dryad.rr4xgxdbj, COMPLETE_DATA_1_2_EXP_06.csv",
               verdicts=v, results=res)
    (ROOT / "results" / "e50_k8.json").write_text(json.dumps(out, indent=1, default=float))
    print(v)


if __name__ == "__main__":
    main()
