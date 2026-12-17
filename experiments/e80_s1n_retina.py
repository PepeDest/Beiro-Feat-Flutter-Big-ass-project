"""S1N: the retina test of Theorem 4d with the target d = s(t) - a s(t - L) (rules in docs/S1N.md).

Run from variational_life/:
  .venv/Scripts/python.exe experiments/e80_s1n_retina.py --synthetic
  .venv/Scripts/python.exe experiments/e80_s1n_retina.py --run --workers 2
  .venv/Scripts/python.exe experiments/e80_s1n_retina.py --analyze
"""
import json
import sys
import time
import zlib

import h5py
import numpy as np

import e77_s1_retina as m
from s1_whitenoise import Ran1

OUT = m.ROOT / "cluster_out_s1n"
ALPHAS = (0.0, 0.25, 0.5, 0.75, 1.0)
EPS = np.geomspace(1e-8, 0.5, 60)
TRANSIENT = {("mouse", "Transient ONalpha"), ("mouse", "Transient OFFalpha"),
             ("marmoset", "ON parasol"), ("marmoset", "OFF parasol")}
SUSTAINED = {("mouse", "Sustained ONalpha"), ("mouse", "Sustained OFFalpha"),
             ("marmoset", "ON midget"), ("marmoset", "OFF midget")}


def lag_L(dt):
    return max(1, int(round(0.05 / dt)))


def w_alpha(k, C, n_w, a, L):
    """w_v = sum_u k_u [C(u+v) - a C(|u+v-L|)], v = 0..n_w."""
    nk = len(k)
    idx = np.arange(nk)[None, :] + np.arange(n_w + 1)[:, None]
    return (C[idx] - a * C[np.abs(idx - L)]) @ k


def witness_gain(w):
    ph = m.phi_d(w)
    th0 = m.THETA[np.argmin(ph)]
    best = -np.inf
    for eps in EPS:
        h = m.allpass_witness(th0, eps, len(w))
        for eta in (0.0, 1e-4, 1e-3, 1e-2):
            best = max(best, ((1 - eta) * np.dot(h, w) - w[0]) / w[0])
    return float(best)


def labels_for(k, kb, Cm, Cb, n_w, L):
    """Point estimate and bootstrap labels for all alphas. kb: list of kernels, Cb: list of C (same length)."""
    out = {}
    for a in ALPHAS:
        w = w_alpha(k, Cm, n_w, a, L)
        sgn = 1.0 if w[0] > 0 else -1.0
        ph = m.phi_d(sgn * w)
        mphi, w0s = [], []
        for kk, cc in zip(kb, Cb):
            wb = sgn * w_alpha(kk, cc, n_w, a, L)
            w0s.append(wb[0])
            mphi.append(m.phi_d(wb).min() / wb[0] if wb[0] > 0 else np.nan)
        w0s, mphi = np.array(w0s), np.array(mphi)
        if (w0s <= 0).mean() > 0.05:
            lab = "unusable"
        else:
            fneg, fpos = np.nanmean(mphi < 0), np.nanmean(mphi > 0)
            lab = "wasted" if fneg >= 0.95 else ("every bit counts" if fpos >= 0.95 else "unresolved")
        d = dict(label=lab, sign=sgn, m_phi=float(ph.min() / (sgn * w[0])) if w[0] != 0 else None,
                 theta_min=float(m.THETA[np.argmin(ph)]), frac_neg=float(np.nanmean(mphi < 0)))
        if lab == "wasted":
            d["witness_gain"] = witness_gain(sgn * w)
        out[f"{a:g}"] = d
    return out


def kernels(rec, ex, wn, rng):
    """The included cells with their point kernel and 200 bootstrap kernels, the same draws as e77."""
    T, lags = wn["T"], wn["lags"]
    boot_tr = rng.integers(0, T, size=(m.NBOOT, T))
    cells = []
    for c in range(len(wn["sta"])):
        k, w, frac, z = m.kernel_from(wn["sta"][c].sum(0), wn["nsp"][:, c].sum(), lags)
        d = dict(cell=c, type=int(ex["clus"][c]) if c < len(ex["clus"]) else 0, z=z, included=bool(z >= m.Z_MIN))
        if d["included"]:
            kb = []
            for b in range(m.NBOOT):
                kk, _, _, _ = m.kernel_from(wn["sta"][c][boot_tr[b]].sum(0), wn["nsp"][boot_tr[b], c].sum(), lags)
                kb.append(-kk if np.dot(kk, k) < 0 else kk)
            d.update(k=k, w=w, _kb=kb)
        cells.append(d)
    return cells


def run_recording(rec):
    t0 = time.time()
    ex = m.load_exp(rec)
    wn = m.wn_sta(rec, ex)
    rng = np.random.default_rng([m.SEED, zlib.crc32(rec.encode())])
    cells = kernels(rec, ex, wn, rng)
    inc = [d["cell"] for d in cells if d["included"]]
    wts = {c: np.array(cells[c]["w"], np.float32) for c in inc}
    nbl, n_k, dt = wn["nbl"], wn["n_k"], wn["dt"]
    n_w = int(round(1.0 / dt))
    L = lag_L(dt)
    n_m = n_k + n_w + 1
    f = h5py.File(m._rec_dir(rec) / "fixationmovie_data.mat", "r")
    rimg, rfix = f["runningImages"][()], f["runningfixations"][()]
    s_tr = []
    for t in range(len(rfix)):
        fr = m.movie_frames(rimg, rfix[t], wn)
        s_tr.append(m.block(m.cell_signals(fr[True], wn, inc, wts), nbl))       # the flipped mapping (S1R-c)
    del fr
    allr = np.concatenate(s_tr, 0)
    mean = allr.mean(0)
    nT = len(s_tr)
    boot_mv = rng.integers(0, nT, size=(m.NBOOT, nT))
    res = []
    for j, c in enumerate(inc):
        S, N = m.autocov_parts([s[:, j] for s in s_tr], mean[j], n_m)
        Cm = S.sum(0) / N.sum(0)
        Cb = [S[ib].sum(0) / N[ib].sum(0) for ib in boot_mv]
        lab = labels_for(cells[c]["k"], cells[c]["_kb"], Cm, Cb, n_w, L)
        res.append(dict(cell=c, type=cells[c]["type"], z=cells[c]["z"], k=cells[c]["k"].tolist(), labels=lab))
    return dict(recording=rec, animal=ex["animal"], types=ex["types"], dt=dt, L=L, n_w=n_w, cells=res,
                seconds=time.time() - t0)


def movie_recordings():
    return sorted(p.name for p in m.DATA.iterdir() if (p / "fixationmovie_data.mat").exists())


def _one(rec):
    OUT.mkdir(exist_ok=True)
    fn = OUT / f"{rec}.json"
    if fn.exists():
        return rec, "done before"
    try:
        r = run_recording(rec)
        fn.write_text(json.dumps(r))
        return rec, f"ok {r['seconds']:.0f} s"
    except Exception as e:                                  # noqa: BLE001
        return rec, f"error {e!r}"


# ------------------------------------------------------------------------------------------------ S1N-s
def synthetic(rec="20220329_60MEA_marmoset_right_i1", cref="20220301_60MEA_marmoset_left_s1", n_cells=20):
    ex = m.load_exp(rec)
    wn0 = m.wn_sta(rec, ex)
    rng0 = np.random.default_rng([m.SEED, zlib.crc32(rec.encode())])
    real = kernels(rec, ex, wn0, rng0)
    inc = [d for d in real if d["included"]][:n_cells]
    f = h5py.File(m._rec_dir(rec) / "frozencheckerflicker_data.mat", "r")
    rb = f["runningbin"][()]
    T, R, _ = rb.shape
    nx, ny, seed = wn0["nx"], wn0["ny"], int(m._s(f, "stimPara/seed"))
    kA, kB = m.synthetic_kernels(wn0["dt"], version=2)
    rng = np.random.default_rng(m.SEED + 1)
    syn = np.zeros((T, R, 2 * len(inc)), np.float32)
    g = Ran1(seed)
    drive = np.zeros((T, R, 2 * len(inc)))
    for tr in range(T):
        s = g.frames(nx, ny, R).reshape(R, -1).astype(np.float32)
        for j, d in enumerate(inc):
            x = s[:, wn0["win"][d["cell"]]] @ np.array(d["w"], np.float32)
            for a, k in enumerate((kA, kB)):
                drive[tr, :, 2 * j + a] = np.convolve(x, k)[:R]
    for j, d in enumerate(inc):
        rate = rb[:, :, d["cell"]].mean()
        for a in range(2):
            gdr = drive[:, :, 2 * j + a]
            gdr = 0.5 * (gdr - gdr.mean()) / gdr.std()
            lam = np.exp(gdr)
            lam *= rate / lam.mean()
            syn[:, :, 2 * j + a] = rng.poisson(lam)
    wn = m.wn_sta(rec, ex, spikes_override=syn)
    rng1 = np.random.default_rng([m.SEED, zlib.crc32(rec.encode())])
    est = kernels(rec, ex, wn, rng1)
    # the fixed C
    ref = json.loads((m.OUT / f"{cref}.json").read_text())
    Cs = [np.array(d["natural"]["C"]) for d in ref["cells"] if d.get("natural")]
    Cs = [c / c[0] for c in Cs if c[0] > 0]
    Cfix = np.mean(Cs, 0)
    dt = wn["dt"]
    n_w, L = int(round(1.0 / dt)), lag_L(dt)
    assert len(Cfix) >= wn["n_k"] + n_w + 1, (len(Cfix), wn["n_k"], n_w)
    rows = []
    for j, d in enumerate(est):
        kt = (kA, kB)[j % 2]
        truth = labels_for(kt, [kt] * 2, Cfix, [Cfix] * 2, n_w, L)["1"]["label"]
        if not d["included"]:
            rows.append(dict(kernel="AB"[j % 2], truth=truth, label="not included"))
            continue
        lab = labels_for(d["k"], d["_kb"], Cfix, [Cfix] * m.NBOOT, n_w, L)["1"]
        rows.append(dict(kernel="AB"[j % 2], truth=truth, label=lab["label"], m_phi=lab["m_phi"]))
    res = [r for r in rows if r["label"] in ("wasted", "every bit counts")]
    right = sum(r["label"] == r["truth"] for r in res)
    wrong = len(res) - right
    ok = bool(res) and right >= 0.9 * len(res) and wrong <= 0.05 * len(res)
    return dict(n=len(rows), resolved=len(res), right=right, wrong=wrong,
                truths=sorted({r["truth"] for r in rows}), verdict="pass" if ok else "fail", rows=rows)


# ------------------------------------------------------------------------------------------------ analysis
def analyze():
    recs = [json.loads(f.read_text()) for f in sorted(OUT.glob("*.json"))]
    rows = []
    for r in recs:
        for d in r["cells"]:
            tp = r["types"][d["type"] - 1] if d["type"] > 0 else "unclassified"
            grp = "transient" if (r["animal"], tp) in TRANSIENT else ("sustained" if (r["animal"], tp) in SUSTAINED
                                                                        else "other")
            rows.append(dict(rec=r["recording"], animal=r["animal"], type=tp, group=grp, labels=d["labels"]))
    NL = ["wasted", "every bit counts", "unresolved", "unusable"]
    res = dict(n_recordings=len(recs), n_cells=len(rows))
    s1 = {}
    for a in ALPHAS:
        key = f"{a:g}"
        tab = {}
        for grp in sorted({(x["animal"], x["type"]) for x in rows}):
            g = [x for x in rows if (x["animal"], x["type"]) == grp]
            tab[f"{grp[0]} | {grp[1]}"] = {l: sum(x["labels"][key]["label"] == l for x in g) for l in NL}
        tab["all"] = {l: sum(x["labels"][key]["label"] == l for x in rows) for l in NL}
        wasted = [x for x in rows if x["labels"][key]["label"] == "wasted"]
        tab["witness_gain_pos"] = int(sum(x["labels"][key].get("witness_gain", 0) > 0 for x in wasted))
        tab["n_wasted"] = len(wasted)
        s1[key] = tab
    res["S1N_1_by_alpha"] = s1
    rng = np.random.default_rng(m.SEED + 5)

    def compare(key):
        out = {}
        for grp in ("transient", "sustained"):
            v = [x["labels"][key]["label"] == "every bit counts" for x in rows
                 if x["group"] == grp and x["labels"][key]["label"] in ("wasted", "every bit counts")]
            out[grp] = np.array(v, float)
        nT, nS = len(out["transient"]), len(out["sustained"])
        d = dict(n_transient=nT, n_sustained=nS)
        if nT < 10 or nS < 10:
            d["verdict"] = "not testable"
            return d
        diff = out["transient"].mean() - out["sustained"].mean()
        bs = [rng.choice(out["transient"], nT).mean() - rng.choice(out["sustained"], nS).mean() for _ in range(2000)]
        lo, hi = np.percentile(bs, [2.5, 97.5])
        d.update(ebc_transient=float(out["transient"].mean()), ebc_sustained=float(out["sustained"].mean()),
                 diff=float(diff), ci=[float(lo), float(hi)],
                 verdict="higher" if lo > 0 else ("lower" if hi < 0 else "no difference"))
        return d
    res["S1N_2"] = compare("1")
    res["S1N_2_alpha0"] = compare("0")
    s3 = {}
    for grp in sorted({(x["animal"], x["type"]) for x in rows}):
        means = []
        for x in rows:
            if (x["animal"], x["type"]) != grp:
                continue
            ok = [a for a in ALPHAS if x["labels"][f"{a:g}"]["label"] == "every bit counts"]
            if ok:
                means.append(np.mean(ok))
        s3[f"{grp[0]} | {grp[1]}"] = dict(n=len(means), median_mean_alpha=float(np.median(means)) if means else None)
    res["S1N_3"] = s3
    syn = json.loads((m.ROOT / "results" / "e80_s1n_synthetic.json").read_text())
    wasted1 = [x for x in rows if x["labels"]["1"]["label"] == "wasted"]
    res["claim"] = dict(S1N_s=syn["verdict"], S1N_2=res["S1N_2"].get("verdict"),
                        alpha0=res["S1N_2_alpha0"].get("verdict"),
                        witness_all_pos=all(x["labels"]["1"].get("witness_gain", 0) > 0 for x in wasted1))
    res["claim"]["double_dissociation"] = (syn["verdict"] == "pass" and res["claim"]["S1N_2"] == "higher"
                                           and res["claim"]["alpha0"] == "lower" and res["claim"]["witness_all_pos"])
    (m.ROOT / "results" / "e80_s1n_retina.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    if "--synthetic" in sys.argv:
        r = synthetic()
        (m.ROOT / "results" / "e80_s1n_synthetic.json").write_text(json.dumps(r, indent=1))
        print(json.dumps({k: v for k, v in r.items() if k != "rows"}))
    elif "--analyze" in sys.argv:
        analyze()
    elif "--run" in sys.argv:
        from multiprocessing import Pool
        nw = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 2
        with Pool(nw) as p:
            for rec, msg in p.imap_unordered(_one, movie_recordings()):
                print(time.strftime("%H:%M:%S"), rec, msg, flush=True)
