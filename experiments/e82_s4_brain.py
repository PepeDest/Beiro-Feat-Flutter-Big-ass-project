"""S4C (phase 7, step S4): where in the mouse visual system do cells waste bits?

Rules: docs/S4C.md (committed before the run). Data: DANDI 000563 (Allen OpenScope "Barcoding", CC BY 4.0), the 14
"_ogen.nwb" files in data_s4/raw/ (not in git), downloaded by experiments/e82_s4_download.py.

Usage:
  python experiments/e82_s4_brain.py --check               # S4C-0
  python experiments/e82_s4_brain.py --synthetic           # S4C-s
  python experiments/e82_s4_brain.py --run [--workers 3]   # all sessions -> cluster_out_s4/<session>.json
  python experiments/e82_s4_brain.py --analyze             # results/e82_s4_brain.json
"""
import json
import pathlib
import re
import sys
import time
import zlib

import h5py
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from e77_s1_retina import R_GRID, THETA, allpass_witness, kernel_label, ktilde, phi_d  # noqa: E402

ROOT = HERE.parent
DATA = ROOT / "data_s4" / "raw"
OUT = ROOT / "cluster_out_s4"
RES = ROOT / "results"
DT = 1.0 / 60.0
NK = 30
NEG = 10
NCOL = 1 + NEG + NK                 # intercept, lags -10..-1, lags 0..NK-1
CHUNK = 480
GAP = 0.05
Z_MIN = 8.0
NBOOT = 200
NBOOT_H = 2000
SEED = 20261219
TAU = np.array([0.03, 0.1, 0.3, 1.0, 3.0])
R_J = np.exp(-DT / TAU)
C_W = {"C1": np.full(5, 0.2), "C2": TAU / TAU.sum()}
P_TH = (1 - R_J[:, None] ** 2) / (1 - 2 * R_J[:, None] * np.cos(THETA)[None, :] + R_J[:, None] ** 2)   # (5, 2001)
RPOW = R_J[:, None] ** np.arange(NK)[None, :]                                                          # (5, NK)
GROUPS = ("LGd", "VISp", "HVA", "LP", "SC")


def group_of(loc):
    if loc.startswith("LGd"):
        return "LGd"
    if re.match(r"VISp(\d|$)", loc):
        return "VISp"
    if loc.startswith("VIS"):
        return "HVA"
    if loc == "LP":
        return "LP"
    if loc.startswith("SC"):
        return "SC"
    return None


def layer_of(loc):
    m = re.search(r"(2/3|4|5|6a|6b|1)$", loc)
    if not m:
        return None
    return {"6a": "6", "6b": "6"}.get(m.group(1), m.group(1))


def _dec(a):
    return [x.decode() if isinstance(x, bytes) else str(x) for x in a]


# --------------------------------------------------------------------------------------------- data
def load_frames(f):
    st, sp, col = [], [], []
    for k in ("UniqueFFF_presentations", "RepeatFFF_presentations"):
        g = f["intervals"][k]
        st.append(g["start_time"][:]); sp.append(g["stop_time"][:])
        col.append(np.array([float(x) for x in _dec(g["color"][:])]))
    st, sp, col = map(np.concatenate, (st, sp, col))
    o = np.argsort(st)
    st, sp, col = st[o], sp[o], col[o]
    seg = np.concatenate([[0], np.cumsum(st[1:] - sp[:-1] > GAP)])
    return st, sp, col, seg


def design(col, seg):
    """Rows n with lags -NEG..NK-1 inside the segment. Returns row index, X (rows, NCOL), chunk id of each row."""
    n = len(col)
    rows = []
    chunk = []
    cid = 0
    for s in np.unique(seg):
        idx = np.where(seg == s)[0]
        a, b = idx[0], idx[-1]
        for c0 in range(a, b + 1, CHUNK):
            r = np.arange(max(c0, a + NK - 1), min(c0 + CHUNK, b + 1 - NEG))
            if len(r):
                rows.append(r); chunk.append(np.full(len(r), cid))
            cid += 1
    rows = np.concatenate(rows); chunk = np.concatenate(chunk)
    lags = np.arange(-NEG, NK)
    X = np.empty((len(rows), NCOL))
    X[:, 0] = 1.0
    X[:, 1:] = col[rows[:, None] - lags[None, :]]
    _, chunk = np.unique(chunk, return_inverse=True)
    return rows, X, chunk


def load_units(f):
    u = f["units"]
    e = f["general/extracellular_ephys/electrodes"]
    locmap = dict(zip(e["id"][:], _dec(e["location"][:])))
    q = _dec(u["quality"][:])
    ok = ((np.array(q) == "good") & (u["isi_violations"][:] < 0.5) & (u["amplitude_cutoff"][:] < 0.1)
          & (u["presence_ratio"][:] > 0.9))
    loc = [locmap.get(p, "?") for p in u["peak_channel_id"][:]]
    ids = u["id"][:]
    sel = [i for i in range(len(ids)) if ok[i] and group_of(loc[i]) is not None]
    return [(i, int(ids[i]), loc[i]) for i in sel]


def spike_counts(f, units, st, sp, rows):
    u = f["units"]
    ends = u["spike_times_index"][:]
    Y = np.empty((len(rows), len(units)), np.float32)
    for j, (i, _, _) in enumerate(units):
        a = 0 if i == 0 else int(ends[i - 1])
        t = u["spike_times"][a:int(ends[i])]
        Y[:, j] = np.searchsorted(t, sp[rows]) - np.searchsorted(t, st[rows])
    return Y


def chunk_sums(X, Y, chunk):
    nc = chunk.max() + 1
    XtX = np.zeros((nc, NCOL, NCOL))
    XtY = np.zeros((nc, NCOL, Y.shape[1]))
    for c in range(nc):
        m = chunk == c
        XtX[c] = X[m].T @ X[m]
        XtY[c] = X[m].T @ Y[m]
    return XtX, XtY


# --------------------------------------------------------------------------------------------- labels
def natural_parts(k, cw):
    """k: (..., NK). Returns w0 (...), Phi (..., 2001) in closed form (Corollary 4.1d)."""
    kt = k @ RPOW.T                       # (..., 5)
    a = kt * cw
    return a.sum(-1), a @ P_TH


def w_series(k, cw, n=3000):
    kt = RPOW @ k                         # (5,)
    v = np.arange(n + 1)
    return (cw * kt) @ (R_J[:, None] ** v[None, :])


def witness_gain(w, theta0):
    best = -np.inf
    for eps in np.geomspace(1e-7, 0.5, 60):
        h = allpass_witness(theta0, eps, len(w))
        for eta in (0.0, 1e-4, 1e-3, 1e-2):
            best = max(best, ((1 - eta) * np.dot(h, w) - w[0]) / w[0])
    return float(best)


def label_units(XtX, XtY, rng):
    """Steps 4 to 8 for all units of one session. Returns a list of dicts."""
    nc = XtX.shape[0]
    beta = np.linalg.solve(XtX.sum(0), XtY.sum(0))                      # (NCOL, U)
    U = beta.shape[1]
    boot = np.empty((NBOOT, NCOL, U))
    for b in range(NBOOT):
        wts = np.bincount(rng.integers(0, nc, nc), minlength=nc).astype(float)
        boot[b] = np.linalg.solve(np.tensordot(wts, XtX, 1), np.tensordot(wts, XtY, 1))
    out = []
    for j in range(U):
        k = beta[1 + NEG:, j]
        sig = float(beta[1:1 + NEG, j].std())
        z = float(np.abs(k).max() / sig) if sig > 0 else np.inf
        d = dict(k=k.tolist(), sigma=sig, z=z, included=bool(z >= Z_MIN), a=float(beta[0, j]))
        if d["included"]:
            kb = boot[:, 1 + NEG:, j]                                    # (NBOOT, NK)
            d["kernel_label"], d["kernel_fB"] = kernel_label(ktilde_b(kb))
            for cname, cw in C_W.items():
                w0, ph = natural_parts(k, cw)
                sgn = 1.0 if w0 > 0 else -1.0
                w0b, phb = natural_parts(kb, cw)
                w0b, phb = sgn * w0b, sgn * phb
                mphi = np.where(w0b > 0, phb.min(1) / np.where(w0b > 0, w0b, 1.0), np.nan)
                if (w0b <= 0).mean() > 0.05:
                    lab = "unusable"
                else:
                    fneg, fpos = np.nanmean(mphi < 0), np.nanmean(mphi > 0)
                    lab = "wasted" if fneg >= 0.95 else ("every bit counts" if fpos >= 0.95 else "unresolved")
                th0 = float(THETA[np.argmin(sgn * ph)])
                nd = dict(label=lab, w0=float(sgn * w0), sign=sgn, m_phi=float((sgn * ph).min() / (sgn * w0)),
                          theta_min=th0, frac_neg=float(np.nanmean(mphi < 0)))
                if lab == "wasted":
                    nd["witness_gain"] = witness_gain(sgn * w_series(k, cw), th0)
                d[cname] = nd
            d["sum_ratio"] = float(k.sum() / np.abs(k).max())
            d["peak_lag"] = int(np.argmax(np.abs(k)))
        out.append(d)
    return out


def ktilde_b(kb):
    """K~(r) on R_GRID for each bootstrap kernel: (NBOOT, NK) -> (NBOOT, len(R_GRID))."""
    return kb @ np.vander(R_GRID, NK, increasing=True).T


# --------------------------------------------------------------------------------------------- sessions
def sessions():
    return sorted(DATA.glob("*_ogen.nwb"))


def run_session(fn, Y_override=None, units_override=None):
    f = h5py.File(fn, "r")
    st, sp, col, seg = load_frames(f)
    rows, X, chunk = design(col, seg)
    units = load_units(f) if units_override is None else units_override
    Y = spike_counts(f, units, st, sp, rows) if Y_override is None else Y_override
    XtX, XtY = chunk_sums(X, Y, chunk)
    rng = np.random.default_rng([SEED, zlib.crc32(fn.name.encode())])
    labs = label_units(XtX, XtY, rng)
    res = dict(session=fn.name, n_rows=int(len(rows)), n_chunks=int(chunk.max() + 1),
               n_segments=int(seg.max() + 1), units=[])
    for (i, uid, loc), d, y in zip(units, labs, Y.T):
        d.update(index=int(i), unit_id=uid, location=loc, group=group_of(loc), layer=layer_of(loc),
                 mean_count=float(y.mean()))
        res["units"].append(d)
    return res


def _one(fn):
    fn = pathlib.Path(fn)
    t0 = time.time()
    res = run_session(fn)
    (OUT / (fn.stem + ".json")).write_text(json.dumps(res))
    ninc = sum(d["included"] for d in res["units"])
    return f"{fn.name}: {len(res['units'])} units, {ninc} included, {time.time() - t0:.0f} s"


def run(workers=3):
    OUT.mkdir(exist_ok=True)
    todo = [str(fn) for fn in sessions() if not (OUT / (fn.stem + ".json")).exists()]
    print(f"{len(todo)} sessions to run, {workers} workers", flush=True)
    if workers <= 1:
        for fn in todo:
            print(time.strftime("%H:%M:%S"), _one(fn), flush=True)
        return
    from multiprocessing import Pool
    with Pool(workers) as p:
        for msg in p.imap_unordered(_one, todo):
            print(time.strftime("%H:%M:%S"), msg, flush=True)


# --------------------------------------------------------------------------------------------- S4C-0
def check():
    rng = np.random.default_rng(SEED + 7)
    fn = sessions()[0]
    f = h5py.File(fn, "r")
    st, sp, col, seg = load_frames(f)
    rows, X, chunk = design(col, seg)
    errs = []
    for _ in range(20):
        k = rng.normal(size=NK) * np.exp(-np.arange(NK) / rng.uniform(2, 10))
        a = rng.normal()
        y = a + X[:, 1 + NEG:] @ k
        XtX, XtY = chunk_sums(X, y[:, None], chunk)
        b = np.linalg.solve(XtX.sum(0), XtY.sum(0))[:, 0]
        errs.append(max(np.abs(b[1 + NEG:] - k).max(), np.abs(b[1:1 + NEG]).max()) / np.abs(k).max())
    part_a = float(max(errs))
    errs_b = []
    for _ in range(200):
        k = rng.normal(size=NK) * np.exp(-np.arange(NK) / rng.uniform(2, 10))
        for cw in C_W.values():
            w0, ph = natural_parts(k, cw)
            m = np.arange(NK + 6001)
            C = (cw[:, None] * R_J[:, None] ** m[None, :]).sum(0)
            w = np.array([np.dot(k, C[v:v + NK]) for v in range(6001)])
            errs_b.append(float(np.abs(phi_d(w) - ph).max() / abs(w0)))
    part_b = float(max(errs_b))
    out = dict(session=fn.name, a_max_rel_error=part_a, b_max_rel_error=part_b,
               verdict="pass" if part_a < 1e-8 and part_b < 1e-6 else "fail")
    (RES / "e82_s4c_check.json").write_text(json.dumps(out, indent=1))
    print(out)
    return out


# --------------------------------------------------------------------------------------------- S4C-s
def synthetic_kernels():
    u = np.arange(NK)
    gam = lambda tau: (u / tau) ** 3 * np.exp(-u / tau)   # noqa: E731
    kA = gam(2.0)
    k1, k2 = gam(2.0), gam(5.0)
    kB = k1 - 1.25 * k1.sum() / k2.sum() * k2
    return kA / np.abs(kA).max(), kB / np.abs(kB).max()


def included_only(fn):
    f = h5py.File(fn, "r")
    st, sp, col, seg = load_frames(f)
    rows, X, chunk = design(col, seg)
    units = load_units(f)
    Y = spike_counts(f, units, st, sp, rows)
    beta = np.linalg.solve(X.T @ X, X.T @ Y)
    out = []
    for (i, uid, loc), b, y in zip(units, beta.T, Y.T):
        sig = b[1:1 + NEG].std()
        if sig > 0 and np.abs(b[1 + NEG:]).max() >= Z_MIN * sig:
            out.append(dict(index=int(i), unit_id=uid, location=loc, group=group_of(loc), mean_count=float(y.mean())))
    return out


def true_label(k, cw):
    w0, ph = natural_parts(k, cw)
    m = (np.sign(w0) * ph).min() / abs(w0)
    return "wasted" if m < 0 else "every bit counts"


def synthetic():
    fn = DATA / "sub-681446_ses-1290510496_ogen.nwb"
    inc = included_only(fn)                 # step 5 only: no label of a real unit is computed here
    rng = np.random.default_rng(SEED + 1)
    lgd = [d for d in inc if d["group"] == "LGd"]
    ctx = [d for d in inc if d["group"] in ("VISp", "HVA")]
    pick = list(rng.choice(len(lgd), min(20, len(lgd)), replace=False))
    pick2 = list(rng.choice(len(ctx), min(20, len(ctx)), replace=False))
    chosen = [lgd[i] for i in pick] + [ctx[i] for i in pick2]
    f = h5py.File(fn, "r")
    st, sp, col, seg = load_frames(f)
    rows, X, chunk = design(col, seg)
    kA, kB = synthetic_kernels()
    Y = np.empty((len(rows), 2 * len(chosen)), np.float32)
    truth = {c: [] for c in C_W}
    units = []
    for j, d in enumerate(chosen):
        for a, k in enumerate((kA, kB)):
            g = X[:, 1 + NEG:] @ k
            g = 0.5 * (g - g.mean()) / g.std()
            lam = np.exp(g)
            lam *= d["mean_count"] / lam.mean()
            Y[:, 2 * j + a] = rng.poisson(lam)
            units.append((d["index"], d["unit_id"], d["location"]))
            for c, cw in C_W.items():
                truth[c].append(true_label(k, cw))
    res = run_session(fn, Y_override=Y, units_override=units)
    out = dict(n_synthetic=len(units), truth_C1=truth["C1"][:2])
    for c in C_W:
        labs = [d[c]["label"] if d["included"] else "not included" for d in res["units"]]
        resolved = [(l, t) for l, t in zip(labs, truth[c]) if l in ("wasted", "every bit counts")]
        right = sum(l == t for l, t in resolved)
        wrong = len(resolved) - right
        out[c] = dict(n_resolved=len(resolved), right=right, wrong=wrong, labels=labs,
                      by_kernel={kn: {l: labs[a::2].count(l) for l in set(labs[a::2])} for a, kn in enumerate("AB")},
                      verdict="pass" if resolved and right >= 0.9 * len(resolved) and wrong <= 0.05 * len(resolved)
                      else "fail")
    out["verdict"] = out["C1"]["verdict"]
    (RES / "e82_s4c_synthetic.json").write_text(json.dumps(out, indent=1))
    print({c: {k: v for k, v in out[c].items() if k != "labels"} for c in C_W})
    return out


# --------------------------------------------------------------------------------------------- analysis
def _frac(units, cname):
    w = sum(d[cname]["label"] == "wasted" for d in units)
    e = sum(d[cname]["label"] == "every bit counts" for d in units)
    return w / (w + e) if w + e else np.nan, w + e


def trend(by_mouse, cname, rng):
    """S4C-1: D1 = p_VISp - p_LGd, D2 = p_HVA - p_VISp, two-level bootstrap over mice and units."""
    mice = list(by_mouse)
    def pooled(sample):
        p = {}
        for g in ("LGd", "VISp", "HVA"):
            us = [d for m in sample for d in sample[m].get(g, [])]
            p[g] = _frac(us, cname)[0]
        return p["VISp"] - p["LGd"], p["HVA"] - p["VISp"]
    D = pooled(by_mouse)
    bs = []
    for _ in range(NBOOT_H):
        ms = rng.choice(len(mice), len(mice), replace=True)
        sample = {}
        for t, mi in enumerate(ms):
            m = mice[mi]
            sample[(t, m)] = {g: [by_mouse[m][g][i] for i in rng.integers(0, len(by_mouse[m][g]),
                                                                           len(by_mouse[m][g]))]
                              for g in by_mouse[m]}
        bs.append(pooled(sample))
    bs = np.array(bs)
    ci = [np.nanpercentile(bs[:, i], [2.5, 97.5]).tolist() for i in range(2)]
    if ci[0][0] > 0 and ci[1][0] > 0:
        v = "rises"
    elif ci[0][1] < 0 and ci[1][1] < 0:
        v = "falls"
    else:
        v = "no trend"
    return dict(D1=D[0], D2=D[1], CI_D1=ci[0], CI_D2=ci[1], verdict=v,
                n_boot_nan=int(np.isnan(bs).any(1).sum()))


def analyze():
    rng = np.random.default_rng(SEED + 2)
    files = sorted(OUT.glob("*.json"))
    by_mouse = {}
    allu = []
    for fp in files:
        r = json.loads(fp.read_text())
        m = r["session"].split("_")[0]
        inc = [d for d in r["units"] if d["included"]]
        for d in inc:
            d["mouse"] = m
        allu += inc
        by_mouse[m] = {}
        for g in ("LGd", "VISp", "HVA"):
            us = [d for d in inc if d["group"] == g]
            if us:
                by_mouse[m][g] = us
        r["n_units"] = len(r["units"])
    out = dict(n_sessions=len(files), n_units_after_filters=None, n_included=len(allu))
    tot = 0
    for fp in files:
        tot += len(json.loads(fp.read_text())["units"])
    out["n_units_after_filters"] = tot
    labs = ("wasted", "every bit counts", "unresolved", "unusable")
    for c in C_W:
        out[f"natural_{c}"] = {g: {l: sum(d[c]["label"] == l for d in allu if d["group"] == g) for l in labs}
                               for g in GROUPS}
        out[f"resolved_{c}"] = {g: _frac([d for d in allu if d["group"] == g], c)[1] for g in GROUPS}
        out[f"p_wasted_{c}"] = {g: _frac([d for d in allu if d["group"] == g], c)[0] for g in GROUPS}
        out[f"S4C_1_{c}"] = trend(by_mouse, c, rng)
        out[f"by_layer_{c}"] = {g: {L: {l: sum(d[c]["label"] == l for d in allu if d["group"] == g and d["layer"] == L)
                                        for l in labs} for L in ("2/3", "4", "5", "6")} for g in ("VISp", "HVA")}
        wg = [d[c]["witness_gain"] for d in allu if d[c]["label"] == "wasted"]
        out[f"witness_{c}"] = dict(n=len(wg), n_pos=int(sum(g > 0 for g in wg)),
                                   median=float(np.median(wg)) if wg else None)
    out["kernel_labels"] = {g: {l: sum(d["kernel_label"] == l for d in allu if d["group"] == g)
                                for l in ("calm A", "calm B", "unresolved")} for g in GROUPS}
    out["included_by_group"] = {g: sum(d["group"] == g for d in allu) for g in GROUPS}
    out["mice_by_group"] = {g: sum(g in by_mouse[m] for m in by_mouse) for g in ("LGd", "VISp", "HVA")}
    chk = json.loads((RES / "e82_s4c_check.json").read_text())
    syn = json.loads((RES / "e82_s4c_synthetic.json").read_text())
    r1 = out["S4C_1_C1"]
    gate = dict(S4C_0=chk["verdict"], S4C_s=syn["verdict"],
                min_resolved=min(out["resolved_C1"][g] for g in ("LGd", "VISp", "HVA")),
                trend_C1=r1["verdict"], trend_C2=out["S4C_1_C2"]["verdict"],
                witness_frac=(out["witness_C1"]["n_pos"] / out["witness_C1"]["n"]) if out["witness_C1"]["n"] else None)
    gate["discovery"] = bool(gate["S4C_0"] == "pass" and gate["S4C_s"] == "pass" and gate["min_resolved"] >= 50
                             and r1["verdict"] in ("rises", "falls") and gate["trend_C2"] == r1["verdict"]
                             and gate["witness_frac"] is not None and gate["witness_frac"] >= 0.95)
    out["discovery_gate"] = gate
    (RES / "e82_s4_brain.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if not k.startswith("by_layer")}, indent=1))
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--check" in a:
        check()
    if "--synthetic" in a:
        synthetic()
    if "--run" in a:
        w = int(a[a.index("--workers") + 1]) if "--workers" in a else 3
        run(w)
    if "--analyze" in a:
        analyze()
