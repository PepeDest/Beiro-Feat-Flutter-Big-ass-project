"""S1R (phase 7, step S1): do retinal ganglion cells waste bits with natural movies?

Rules: docs/S1R.md (committed before the run). Data: Karamanlis and Gollisch 2023, G-Node 10.12751/g-node.ejk8kx
(CC BY-SA 4.0), extracted to data_s1/x/<recording>/*.mat (not in git).

Usage:
  python experiments/e77_s1_retina.py --theorem            # S1R-t
  python experiments/e77_s1_retina.py --synthetic          # S1R-s
  python experiments/e77_s1_retina.py --run [--workers 3]  # all recordings -> cluster_out_s1/<rec>.json
  python experiments/e77_s1_retina.py --analyze            # results/e77_s1_retina.json
"""
import json
import pathlib
import sys
import time
import zlib

import h5py
import numpy as np
from scipy.signal import lfilter

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from s1_whitenoise import Ran1  # noqa: E402

ROOT = HERE.parent
DATA = ROOT / "data_s1" / "x"
OUT = ROOT / "cluster_out_s1"
NBOOT = 200
SEED = 20261217
NEG_LAGS = 10
Z_MIN = 8.0
THETA = np.linspace(0.0, np.pi, 2001)
R_GRID = np.unique(np.concatenate([1 - 10.0 ** -np.linspace(0.01, 3, 400), 10.0 ** -np.linspace(2, 0.01, 200)]))


# --------------------------------------------------------------------------------------------- the discrete theorem
def w_of(k, C, n_w):
    """w_v = sum_u k_u C(u + v), v = 0 .. n_w. C must have length >= len(k) + n_w."""
    nk = len(k)
    return np.array([np.dot(k, C[v:v + nk]) for v in range(n_w + 1)])


def phi_d(w, theta=THETA):
    v = np.arange(len(w))
    return w[0] + 2.0 * (np.cos(np.outer(theta, v[1:])) @ w[1:])


def allpass_witness(theta0, eps, n):
    """Impulse response (length n) of H = (1 - eps g0)/(1 + eps g0), g0 = (z^2 - 1)/(z^2 - 2 cos(theta0) z + 1)."""
    c = np.cos(theta0)
    if np.isclose(np.sin(theta0), 0.0):                 # single real kernel (z + a)/(z - a), a = +-1
        a = np.sign(c)
        b = [1 - eps, -a * (1 + eps)]
        d = [1 + eps, -a * (1 - eps)]
    else:
        b = [1 - eps, -2 * c, 1 + eps]
        d = [1 + eps, -2 * c, 1 - eps]
    x = np.zeros(n); x[0] = 1.0
    return lfilter(b, d, x)


def witness_gain(w):
    """The largest (V(H) - V(1))/V(1) over the witness grid (eps, eta), at the theta0 of min Phi_d."""
    ph = phi_d(w)
    th0 = THETA[np.argmin(ph)]
    best = -np.inf
    for eps in np.geomspace(1e-4, 0.5, 40):
        h = allpass_witness(th0, eps, len(w))
        for eta in (0.0, 1e-4, 1e-3, 1e-2):
            best = max(best, ((1 - eta) * np.dot(h, w) - w[0]) / w[0])
    return float(best)


def theorem_check(n_pairs=2000, seed=SEED):
    """S1R-t."""
    rng = np.random.default_rng(seed)
    nk, n_w = 30, 60
    m = np.arange(nk + n_w + 1)
    fa = fb = 0
    na = nb = 0
    for _ in range(n_pairs):
        k = rng.normal(size=nk) * np.exp(-np.arange(nk) / rng.uniform(3, 15))
        C = np.zeros(len(m))
        for _j in range(rng.integers(1, 5)):
            C += rng.uniform(0.1, 1) * rng.uniform(0.05, 0.98) ** m
        for _j in range(rng.integers(0, 3)):
            C += rng.uniform(0.1, 1) * rng.uniform(0.5, 0.98) ** m * np.cos(rng.uniform(0.05, 3) * m)
        w = w_of(k, C, n_w)
        if w[0] <= 0:
            k, w = -k, -w
        if w[0] <= 1e-12:
            continue
        mn = phi_d(w).min()
        if mn < -1e-9 * w[0]:
            na += 1
            fa += witness_gain(w) <= 0
        elif mn > 1e-9 * w[0]:
            nb += 1
            for _f in range(200):
                h = _random_schur(rng, n_w + 1)
                if np.dot(h, w) > w[0] * (1 + 1e-9):
                    fb += 1
                    break
    res = dict(n_case_a=na, fail_a=int(fa), n_case_b=nb, fail_b=int(fb))
    res["verdict"] = "pass" if fa == 0 and fb == 0 and na > 0 and nb > 0 else "fail"
    return res


def _random_schur(rng, n):
    """Impulse response (length n) of a random Blaschke product times a random Schur polynomial."""
    x = np.zeros(n); x[0] = 1.0
    h = x.copy()
    for _j in range(rng.integers(0, 4)):
        if rng.random() < 0.5:
            p = rng.uniform(-0.95, 0.95)
            h = lfilter([-p, 1.0], [1.0, -p], h)            # (z^-1 - p)/(1 - p z^-1)
        else:
            r, ph = rng.uniform(0, 0.95), rng.uniform(0, np.pi)
            a1, a2 = -2 * r * np.cos(ph), r * r
            h = lfilter([a2, a1, 1.0], [1.0, a1, a2], h)
    q = rng.normal(size=rng.integers(1, 6))
    mx = np.abs(np.fft.fft(q, 4096)).max()
    q = q / mx * rng.uniform(0.2, 1.0)
    return lfilter(q, [1.0], h)


# --------------------------------------------------------------------------------------------- loading
def _rec_dir(rec):
    return DATA / rec


def _s(h, key):
    return float(h[key][()].ravel()[0])


def load_exp(rec):
    e = h5py.File(_rec_dir(rec) / "expdata.mat", "r")
    animal = "".join(map(chr, e["animal"][()].ravel()))
    types = ["".join(map(chr, e[r][()].ravel())) for r in e["typelabels"][()].ravel()]
    return dict(animal=animal, types=types, clus=e["cellclus_id"][()].ravel().astype(int),
                units=e["units"][()].T.astype(int), fps=_s(e, "projector/refreshrate"),
                pixelsize=_s(e, "projector/pixelsize"))


# --------------------------------------------------------------------------------------------- white noise part
def wn_sta(rec, ex, spikes_override=None):
    """Steps 2 to 4: RF location, the per-trial window STA, the noise and the inclusion.

    spikes_override: an array (trials, frames, cells) of synthetic spike counts (S1R-s)."""
    f = h5py.File(_rec_dir(rec) / "frozencheckerflicker_data.mat", "r")
    nx, ny = int(_s(f, "stimPara/Nx")), int(_s(f, "stimPara/Ny"))
    nbl = int(_s(f, "stimPara/Nblinks"))
    R = int(_s(f, "stimPara/RunningFrames"))
    seed = int(_s(f, "stimPara/seed"))
    stix_um = _s(f, "stimPara/stixelwidth") * ex["pixelsize"] * 1e6
    rb = f["runningbin"][()] if spikes_override is None else spikes_override
    T, Rr, C = rb.shape
    R = min(R, Rr)
    dt = nbl / ex["fps"]
    L1 = max(1, int(round(0.15 / dt)))
    n_k = int(round(0.6 / dt))
    lags = np.arange(-NEG_LAGS, n_k)
    hw = int(np.floor(200.0 / stix_um))
    # pass 1: RF location
    g = Ran1(seed)
    acc = np.zeros((C, nx * ny))
    for tr in range(T):
        s = g.frames(nx, ny, R).reshape(R, -1).astype(np.float32)
        sp = rb[tr, :R].astype(np.float32)
        wsum = np.zeros_like(sp)
        for L in range(1, L1 + 1):
            wsum[:R - L] += sp[L:]
        acc += wsum.T @ s
    peak = np.abs(acc).argmax(1)
    px, py = peak // ny, peak % ny
    win = []
    for c in range(C):
        xs = np.arange(max(0, px[c] - hw), min(nx, px[c] + hw + 1))
        ys = np.arange(max(0, py[c] - hw), min(ny, py[c] + hw + 1))
        win.append((np.repeat(xs, len(ys)) * ny + np.tile(ys, len(xs))).astype(np.int64))
    # pass 2: per-trial STA in the window, all lags
    sta = [np.zeros((T, len(lags), len(win[c])), np.float32) for c in range(C)]
    nsp = rb[:, :R].sum(1)                                   # trials, cells
    g = Ran1(seed)
    for tr in range(T):
        s = g.frames(nx, ny, R).reshape(R, -1).astype(np.float32)
        sp = rb[tr, :R].astype(np.float32)
        for c in range(C):
            if nsp[tr, c] == 0:
                continue
            sw = s[:, win[c]]
            sh = np.zeros((len(lags), R), np.float32)
            for i, L in enumerate(lags):                      # spike at k + L, stimulus at k
                if L >= 0:
                    sh[i, :R - L] = sp[L:, c]
                else:
                    sh[i, -L:] = sp[:R + L, c]
            sta[c][tr] = sh @ sw
    return dict(sta=sta, nsp=nsp, lags=lags, n_k=n_k, dt=dt, win=win, nx=nx, ny=ny, nbl=nbl, T=T,
                sw=_s(f, "stimPara/stixelwidth"),
                px=px, py=py, spaceX=f["spaceVecX"][()].ravel(), spaceY=f["spaceVecY"][()].ravel(), stix_um=stix_um)


def kernel_from(sta_sum, n_spk, lags):
    """Step 5: rank-1 SVD of the STA at lags >= 0. Returns k, w (sum w > 0), the rank-1 fraction and the z-peak."""
    A = sta_sum / max(n_spk, 1)
    neg = A[lags < 0]
    pos = A[lags >= 0]
    sigma = neg.std() if neg.size else np.nan
    z = np.abs(pos).max() / sigma if sigma > 0 else 0.0
    U, S, Vt = np.linalg.svd(pos, full_matrices=False)
    k, w = U[:, 0] * S[0], Vt[0]
    if w.sum() < 0:
        k, w = -k, -w
    frac = float(S[0] ** 2 / (S ** 2).sum()) if S.sum() > 0 else 0.0
    return k, w, frac, float(z)


def ktilde(k, r=R_GRID):
    return np.vander(r, len(k), increasing=True) @ k


LABEL_RULE = 2                     # 1: step 6 of docs/S1R.md. 2: the rule S1R-r (calm A needs all points of RANGE_A)
RANGE_A = (np.exp(-1.0), 0.999)


def kernel_label(boot_kt, rule=None):
    """Step 6. boot_kt: (NBOOT, len(R_GRID))."""
    rule = LABEL_RULE if rule is None else rule
    sd = boot_kt.std(0)
    mean = boot_kt.mean(0)
    cnt = np.abs(mean) > 3 * sd
    if cnt.sum() == 0:
        return "unresolved", 0.0
    sub = boot_kt[:, cnt]
    change = (sub.max(1) > 0) & (sub.min(1) < 0)
    fB = float(change.mean())
    if fB >= 0.95:
        return "calm B", fB
    if fB <= 0.05:
        if rule == 2:
            inr = (R_GRID >= RANGE_A[0]) & (R_GRID <= RANGE_A[1])
            if not cnt[inr].all():
                return "unresolved", fB
        return "calm A", fB
    return "unresolved", fB


# --------------------------------------------------------------------------------------------- movie part
def stixel_index(wn):
    """For each stixel (index x * ny + y): its screen rows and columns (0-based, clipped to 600 x 800)."""
    sw = int(wn["sw"])
    def rng_of(c, n):
        first = int(round(c - (sw - 1) / 2.0)) - 1
        return max(0, first), min(n, first + sw)
    xr = [rng_of(c, 800) for c in wn["spaceX"]]
    yr = [rng_of(c, 600) for c in wn["spaceY"]]
    return xr, yr


def _integral(im):
    """Integral image of im[x, y] (uint8, Nx_im x Ny_im) as I[row, col], rows = y. Shape (Ny_im + 1, Nx_im + 1)."""
    I = np.zeros((im.shape[1] + 1, im.shape[0] + 1))
    I[1:, 1:] = (im.T / 255.0).cumsum(0).cumsum(1)
    return I


def movie_frames(images, fix, wn):
    """Stixel values (n, nx * ny) of a movie, for the mapping of step 7 and for the vertical flip.

    The screen is 600 x 800 and shows image pixel (trX - 400 + X, trY - 300 + Y) at screen pixel (X, Y), 0 outside
    the image (as returnFixMovie.m). A stixel value is the mean of its screen pixels. The flip shows screen row
    601 - Y at row Y. images: (N, Nx_im, Ny_im) uint8 as stored by h5py. fix: (n, 3) = (id, trX, trY), 1-based."""
    n = len(fix)
    nx, ny = wn["nx"], wn["ny"]
    xr, yr = stixel_index(wn)
    x0 = np.array([a for a, _ in xr]); x1 = np.array([b for _, b in xr])
    y0 = np.array([a for a, _ in yr]); y1 = np.array([b for _, b in yr])
    area = np.outer(x1 - x0, y1 - y0).astype(np.float64)
    area[area == 0] = np.nan
    Nxi, Nyi = images.shape[1], images.shape[2]
    out = {False: np.zeros((n, nx * ny), np.float32), True: np.zeros((n, nx * ny), np.float32)}
    cache = {}
    for i in range(n):
        iid = int(fix[i, 0]) - 1
        if iid not in cache:
            if len(cache) > 40:
                cache.pop(next(iter(cache)))
            cache[iid] = _integral(images[iid])
        I = cache[iid]
        ox = int(fix[i, 1]) - 400                               # screen column j (0-based) -> image column ox + j
        oy = int(fix[i, 2]) - 300
        cx0 = np.clip(ox + x0, 0, Nxi); cx1 = np.clip(ox + x1, 0, Nxi)
        for flip in (False, True):
            r0, r1 = (600 - y1, 600 - y0) if flip else (y0, y1)
            cy0 = np.clip(oy + r0, 0, Nyi); cy1 = np.clip(oy + r1, 0, Nyi)
            s = I[np.ix_(cy1, cx1)] - I[np.ix_(cy0, cx1)] - I[np.ix_(cy1, cx0)] + I[np.ix_(cy0, cx0)]
            out[flip][i] = (s.T / area).ravel()
    return out


def cell_signals(flat, wn, cells, wts):
    """s_c(t) = sum_p w_p stixel_p for the cells. flat (n, nx * ny) -> (n, len(cells))."""
    return np.stack([np.nan_to_num(flat[:, wn["win"][c]]) @ wts[c] for c in cells], 1)


def autocov_parts(s_trials, mean, n_m):
    """Per-trial sums of s(t) s(t+m) and counts, m = 0 .. n_m - 1."""
    S = np.zeros((len(s_trials), n_m))
    N = np.zeros((len(s_trials), n_m))
    for i, s in enumerate(s_trials):
        x = s - mean
        for m in range(n_m):
            S[i, m] = np.dot(x[:len(x) - m], x[m:])
            N[i, m] = len(x) - m
    return S, N


def block(s, nbl):
    if nbl == 1:
        return s
    n = len(s) // nbl * nbl
    return s[:n].reshape(-1, nbl, *s.shape[1:]).mean(1)


# --------------------------------------------------------------------------------------------- one recording
def run_recording(rec, spikes_override=None, movie=True):
    t0 = time.time()
    ex = load_exp(rec)
    wn = wn_sta(rec, ex, spikes_override)
    C = len(wn["sta"])
    T = wn["T"]
    lags = wn["lags"]
    rng = np.random.default_rng([SEED, zlib.crc32(rec.encode())])
    boot_tr = rng.integers(0, T, size=(NBOOT, T))
    cells = []
    for c in range(C):
        tot = wn["sta"][c].sum(0)
        k, w, frac, z = kernel_from(tot, wn["nsp"][:, c].sum(), lags)
        d = dict(cell=c, type=int(ex["clus"][c]) if c < len(ex["clus"]) else 0, z=z, rank1=frac,
                 n_spikes=int(wn["nsp"][:, c].sum()), included=bool(z >= Z_MIN))
        if d["included"]:
            kb, bkt = [], []
            for b in range(NBOOT):
                kk, _, _, _ = kernel_from(wn["sta"][c][boot_tr[b]].sum(0), wn["nsp"][boot_tr[b], c].sum(), lags)
                # align the bootstrap sign with the point kernel
                if np.dot(kk, k) < 0:
                    kk = -kk
                kb.append(kk)
                bkt.append(ktilde(kk))
            lab, fB = kernel_label(np.array(bkt), rule=2)
            lab1, _ = kernel_label(np.array(bkt), rule=1)
            d.update(k=k.tolist(), w=w.tolist(), kernel_label=lab, kernel_label_rule1=lab1, kernel_fB=fB)
            d["_kb"] = kb
        cells.append(d)
    out = dict(recording=rec, animal=ex["animal"], types=ex["types"], fps=ex["fps"], dt=wn["dt"], n_k=wn["n_k"],
               nblinks=wn["nbl"], stixel_um=wn["stix_um"], n_cells=C, n_wn_trials=T)
    mfile = _rec_dir(rec) / "fixationmovie_data.mat"
    out["has_movie"] = bool(mfile.exists()) and movie
    if out["has_movie"]:
        _movie_part(rec, wn, cells, out, rng)
    for d in cells:
        d.pop("_kb", None)
    out["cells"] = cells
    out["seconds"] = time.time() - t0
    return out


def _movie_part(rec, wn, cells, out, rng):
    m = h5py.File(_rec_dir(rec) / "fixationmovie_data.mat", "r")
    inc = [d["cell"] for d in cells if d["included"]]
    if not inc:
        return
    wts = {d["cell"]: np.array(d["w"], np.float32) for d in cells if d["included"]}
    nbl = wn["nbl"]
    n_k, dt = wn["n_k"], wn["dt"]
    n_w = int(round(1.0 / dt))
    n_m = n_k + n_w + 1
    rimg = m["runningImages"][()]
    rfix = m["runningfixations"][()]                            # trials, frames, 3
    rbin = m["runningbin"][()]                                  # trials, frames, cells
    fimg = m["frozenImages"][()]
    ffix = m["frozenfixations"][()]
    fbin = m["frozenbin"][()]
    res = {False: ([], None), True: ([], None)}
    for t in range(len(rfix)):
        fr = movie_frames(rimg, rfix[t], wn)
        for flip in (False, True):
            res[flip][0].append(block(cell_signals(fr[flip], wn, inc, wts), nbl))
    fr = movie_frames(fimg, ffix, wn)
    for flip in (False, True):
        res[flip] = (res[flip][0], block(cell_signals(fr[flip], wn, inc, wts), nbl))
    del fr
    # S1R-c: LN prediction of the frozen movie, mapping of step 7 against the flipped mapping
    corr = {False: [], True: []}
    for j, c in enumerate(inc):
        k = np.array(cells[c]["k"])
        for flip in (False, True):
            s_tr, s_fz = res[flip]
            g_run = np.concatenate([np.convolve(s[:, j], k)[n_k - 1:len(s)] for s in s_tr])
            y_run = np.concatenate([block(rbin[t, :, c], nbl)[n_k - 1:len(s_tr[t])] for t in range(len(s_tr))])
            g_fz = np.convolve(s_fz[:, j], k)[n_k - 1:len(s_fz)]
            y_fz = block(fbin[:, :, c].mean(0), nbl)[n_k - 1:len(s_fz)]
            best = None
            for q in np.linspace(0.0, 0.9, 10):
                th = np.quantile(g_run, q)
                xr = np.maximum(g_run - th, 0)
                A = np.vstack([xr, np.ones_like(xr)]).T
                coef, *_ = np.linalg.lstsq(A, y_run, rcond=None)
                err = ((A @ coef - y_run) ** 2).sum()
                if best is None or err < best[0]:
                    best = (err, th, coef)
            _, th, coef = best
            pred = coef[0] * np.maximum(g_fz - th, 0) + coef[1]
            cc = np.corrcoef(pred, y_fz)[0, 1] if pred.std() > 0 and y_fz.std() > 0 else np.nan
            corr[flip].append(float(cc))
    med0, med1 = np.nanmedian(corr[False]), np.nanmedian(corr[True])
    use_flip = bool(med1 > med0)
    out["S1R_c"] = dict(median_corr_step7=float(med0), median_corr_flipped=float(med1), use_flip=use_flip)
    s_tr, _ = res[use_flip]
    # steps 7 and 8
    allr = np.concatenate(s_tr, 0)
    mean = allr.mean(0)
    nT = len(s_tr)
    boot_mv = rng.integers(0, nT, size=(NBOOT, nT))
    for j, c in enumerate(inc):
        d = cells[c]
        d["corr_frozen"] = corr[use_flip][j]
        S, N = autocov_parts([s[:, j] for s in s_tr], mean[j], n_m)
        Cm = S.sum(0) / N.sum(0)
        k = np.array(d["k"])
        w = w_of(k, Cm, n_w)
        sgn = 1.0 if w[0] > 0 else -1.0
        ph = phi_d(sgn * w)
        d["natural"] = dict(w0=float(sgn * w[0]), sign=sgn, m_phi=float(ph.min() / (sgn * w[0])) if w[0] != 0 else None,
                            theta_min=float(THETA[np.argmin(ph)]), C=Cm.tolist())
        mphi, w0s = [], []
        for b in range(NBOOT):
            kb = d["_kb"][b]
            ib = boot_mv[b]
            Cb = S[ib].sum(0) / N[ib].sum(0)
            wb = sgn * w_of(kb, Cb, n_w)
            w0s.append(wb[0])
            mphi.append(phi_d(wb).min() / wb[0] if wb[0] > 0 else np.nan)
        w0s = np.array(w0s)
        mphi = np.array(mphi)
        if (w0s <= 0).mean() > 0.05:
            lab = "unusable"
        else:
            fneg = np.nanmean(mphi < 0)
            fpos = np.nanmean(mphi > 0)
            lab = "wasted" if fneg >= 0.95 else ("every bit counts" if fpos >= 0.95 else "unresolved")
        d["natural"].update(label=lab, frac_neg=float(np.nanmean(mphi < 0)))
        if lab == "wasted":
            d["natural"]["witness_gain"] = witness_gain(sgn * w)


# --------------------------------------------------------------------------------------------- S1R-s
def synthetic_kernels(dt, version=1):
    """version 1: the kernels of docs/S1R.md (S1R-s). version 2: the kernel B of S1R-s2 (a large first lobe, the sum
    of the kernel = -0.25 times the sum of the first gamma)."""
    u = np.arange(int(round(0.6 / dt)))
    def gam(tau):
        x = u / tau
        return x ** 3 * np.exp(-x)
    kA = gam(2.0)
    k1 = gam(2.0)
    if version == 1:
        k2 = gam(4.0)
        c = ktilde(k1, np.array([0.8]))[0] / ktilde(k2, np.array([0.8]))[0]
    else:
        k2 = gam(5.0)
        c = 1.25 * k1.sum() / k2.sum()
    kB = k1 - c * k2
    return kA / np.abs(kA).max(), kB / np.abs(kB).max()


def synthetic(rec="20220329_60MEA_marmoset_right_i1", n_cells=20, version=1):
    ex = load_exp(rec)
    real = run_recording(rec, movie=False)
    inc = [d for d in real["cells"] if d["included"]][:n_cells]
    wn0 = wn_sta(rec, ex)                                   # for the windows of the real cells
    f = h5py.File(_rec_dir(rec) / "frozencheckerflicker_data.mat", "r")
    rb = f["runningbin"][()]
    T, R, Creal = rb.shape
    nx, ny, seed = wn0["nx"], wn0["ny"], int(_s(f, "stimPara/seed"))
    kA, kB = synthetic_kernels(wn0["dt"], version)
    rng = np.random.default_rng(SEED + 1)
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
    # run the white-noise pipeline on the synthetic cells (the expdata of the real recording gives fps and types)
    res = run_recording(rec, spikes_override=syn, movie=False)
    labs = [d.get("kernel_label", "not included") for d in res["cells"]]
    truth = ["calm A", "calm B"] * len(inc)
    resolved = [(l, t) for l, t in zip(labs, truth) if l in ("calm A", "calm B")]
    right = sum(l == t for l, t in resolved)
    wrong = len(resolved) - right
    n = len(labs)
    out = dict(n_synthetic=n, n_resolved=len(resolved), right=right, wrong=wrong,
               labels=labs, truth=truth,
               verdict="pass" if resolved and right >= 0.9 * len(resolved) and wrong <= 0.05 * len(resolved) else "fail")
    return out


# --------------------------------------------------------------------------------------------- analysis
def analyze():
    recs = [json.loads(f.read_text()) for f in sorted(OUT.glob("*.json"))]
    rows = []
    for r in recs:
        for d in r["cells"]:
            tp = r["types"][d["type"] - 1] if d["type"] > 0 else "unclassified"
            rows.append(dict(rec=r["recording"], animal=r["animal"], type=tp, included=d["included"],
                             klab=d.get("kernel_label"), klab1=d.get("kernel_label_rule1"),
                             nlab=d.get("natural", {}).get("label"), m_phi=d.get("natural", {}).get("m_phi"),
                             gain=d.get("natural", {}).get("witness_gain"), corr=d.get("corr_frozen"),
                             rank1=d.get("rank1")))
    def counts(sel, key, labels):
        out = {}
        for grp in sorted(set((x["animal"], x["type"]) for x in sel)):
            g = [x for x in sel if (x["animal"], x["type"]) == grp]
            out[f"{grp[0]} | {grp[1]}"] = {l: sum(x[key] == l for x in g) for l in labels}
        out["all"] = {l: sum(x[key] == l for x in sel) for l in labels}
        return out
    inc = [x for x in rows if x["included"]]
    nat = [x for x in inc if x["nlab"] is not None]
    NL = ["wasted", "every bit counts", "unresolved", "unusable"]
    KL = ["calm A", "calm B", "unresolved"]
    res = dict(n_recordings=len(recs), n_cells=len(rows), n_included=len(inc), n_with_movie=len(nat),
               S1R_c={r["recording"]: r.get("S1R_c") for r in recs if r.get("S1R_c")})
    res["S1R_1"] = counts(nat, "nlab", NL)
    resolved = [x for x in nat if x["nlab"] in ("wasted", "every bit counts")]
    fw = np.mean([x["nlab"] == "wasted" for x in resolved]) if resolved else None
    res["S1R_1"]["resolved"] = len(resolved)
    res["S1R_1"]["frac_wasted_of_resolved"] = float(fw) if fw is not None else None
    res["S1R_1"]["witness_gain_pos"] = int(sum((x["gain"] or 0) > 0 for x in nat if x["nlab"] == "wasted"))
    res["S1R_2"] = counts(inc, "klab", KL)
    res["S1R_2_rule1"] = counts(inc, "klab1", KL)
    both = [x for x in resolved if x["klab"] in ("calm A", "calm B")]
    A = np.array([x["nlab"] == "wasted" for x in both if x["klab"] == "calm A"], float)
    B = np.array([x["nlab"] == "wasted" for x in both if x["klab"] == "calm B"], float)
    s3 = dict(n_A=len(A), n_B=len(B))
    if len(A) and len(B):
        rng = np.random.default_rng(SEED + 3)
        d0 = B.mean() - A.mean()
        bs = [rng.choice(B, len(B)).mean() - rng.choice(A, len(A)).mean() for _ in range(2000)]
        lo, hi = np.percentile(bs, [2.5, 97.5])
        s3.update(frac_wasted_A=float(A.mean()), frac_wasted_B=float(B.mean()), diff=float(d0), ci=[float(lo), float(hi)],
                  verdict="higher" if lo > 0 else ("lower" if hi < 0 else "no difference"))
    else:
        s3["verdict"] = "no data"
    res["S1R_3"] = s3
    res["median_rank1"] = float(np.median([x["rank1"] for x in inc])) if inc else None
    res["median_corr_frozen"] = float(np.nanmedian([x["corr"] for x in nat if x["corr"] is not None])) if nat else None
    (ROOT / "results" / "e77_s1_retina.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))
    return res


# --------------------------------------------------------------------------------------------- main
def recordings():
    return sorted(p.name for p in DATA.iterdir() if (p / "expdata.mat").exists())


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


if __name__ == "__main__":
    if "--theorem" in sys.argv:
        r = theorem_check()
        print(json.dumps(r))
        (ROOT / "results").mkdir(exist_ok=True)
        (ROOT / "results" / "e77_s1r_theorem.json").write_text(json.dumps(r, indent=1))
    elif "--synthetic" in sys.argv:
        ver = int(sys.argv[sys.argv.index("--version") + 1]) if "--version" in sys.argv else 1
        if "--rule" in sys.argv:
            LABEL_RULE = int(sys.argv[sys.argv.index("--rule") + 1])
        r = synthetic(version=ver)
        r["label_rule"] = LABEL_RULE
        print(json.dumps({k: v for k, v in r.items() if k not in ("labels", "truth")}))
        name = "e77_s1r_synthetic.json" if ver == 1 and LABEL_RULE == 1 else f"e77_s1r_synthetic_v{ver}_rule{LABEL_RULE}.json"
        (ROOT / "results" / name).write_text(json.dumps(r, indent=1))
    elif "--analyze" in sys.argv:
        analyze()
    elif "--run" in sys.argv:
        from multiprocessing import Pool
        nw = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 3
        recs = recordings()
        with Pool(nw) as p:
            for rec, msg in p.imap_unordered(_one, recs):
                print(time.strftime("%H:%M:%S"), rec, msg, flush=True)
