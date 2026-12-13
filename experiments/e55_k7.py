"""K7: are the self-generated signals of walking flies calm? (docs/K7.md)

Input: data_open/k7/raw/ComplexPlumeNavigationPaperData.mat (Demir et al. 2020,
Dryad doi:10.5061/dryad.4j0zpc87z, CC0). MATLAB 7.3 (HDF5), read with h5py.
Output: results/e55_k7.json

Run:  python experiments/e55_k7.py smoke   (synthetic signals only)
      python experiments/e55_k7.py         (all rules)

A signal is "calm" in the sense of paper E if its autocovariance is completely
monotone (CM). A CM function is positive and non-increasing. The test rejects CM
if the normalized autocovariance rho(tau) goes below -DELTA, or rises by more than
DELTA above its running minimum, on tau in [TAU_MIN, TAU_MAX].
"""
import json, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAT = os.path.join(ROOT, 'data_open', 'k7', 'raw', 'ComplexPlumeNavigationPaperData.mat')
OUT = os.path.join(ROOT, 'results', 'e55_k7.json')

SEED = 20261213
NBOOT = 200
HI = 0.95
DELTA = 0.05        # 0.02 gave "unresolved" for the OU control of the smoke test
TAU_MIN = 0.2       # s, above the smoothing scale of the tracks
TAU_MAX = 10.0      # s
MIN_LEN = 20.0      # s, the shortest trajectory that enters


# ---------------------------------------------------------------- data
def read_group(path, names):
    import h5py
    with h5py.File(MAT, 'r') as f:
        cols = [''.join(chr(c) for c in f[r][()].ravel()) for r in f[path + '/column'][:, 0]]
        idx = {n: i for i, n in enumerate(cols)}
        X = f[path + '/expmat']
        return {n: np.asarray(X[idx[n], :], float) for n in names if n in idx}


def trajectories(d, key='trjNum'):
    trj = d[key]
    ch = np.r_[True, np.diff(trj) != 0]
    starts = np.where(ch)[0]
    ends = np.r_[starts[1:], len(trj)]
    return list(zip(starts, ends))


# ---------------------------------------------------------------- autocovariance
def lag_sums(x, m, nlag):
    """Sum over t of x(t) x(t+k) m(t) m(t+k), and the count of valid pairs, k < nlag."""
    n = len(x)
    L = 1 << int(np.ceil(np.log2(2 * n)))
    xm = np.where(m, x, 0.0)
    fx = np.fft.rfft(xm, L)
    fm = np.fft.rfft(m.astype(float), L)
    s = np.fft.irfft(fx * np.conj(fx), L)[:nlag]
    c = np.fft.irfft(fm * np.conj(fm), L)[:nlag]
    k = min(nlag, n)
    out_s = np.zeros(nlag); out_c = np.zeros(nlag)
    out_s[:k] = s[:k]; out_c[:k] = np.round(c[:k])
    return out_s, out_c


def unit_sums(series, masks, mean, nlag):
    S = np.zeros((len(series), nlag)); N = np.zeros((len(series), nlag))
    for i, (x, m) in enumerate(zip(series, masks)):
        S[i], N[i] = lag_sums(x - mean, m, nlag)
    return S, N


def rho_of(S, N):
    C = S.sum(0) / np.maximum(N.sum(0), 1)
    return C / C[0]


def violation(rho, dt):
    """The largest CM violation on [TAU_MIN, TAU_MAX]: max(-min rho, max rise above the running min)."""
    lo = int(round(TAU_MIN / dt)); hi = int(round(TAU_MAX / dt)) + 1
    r = rho[:hi]
    run_min = np.minimum.accumulate(r)
    rise = (r - run_min)[lo:]
    neg = -r[lo:]
    return float(max(neg.max(), rise.max())), float(neg.max()), float(rise.max())


def label(S, N, dt, rng):
    n = S.shape[0]
    rho0 = rho_of(S, N)
    v0 = violation(rho0, dt)
    viol = np.empty(NBOOT)
    for b in range(NBOOT):
        idx = rng.integers(0, n, n)
        viol[b] = violation(rho_of(S[idx], N[idx]), dt)[0]
    frac = float(np.mean(viol > DELTA))
    lab = 'oscillating' if frac >= HI else ('calm-compatible' if frac <= 1 - HI else 'unresolved')
    return {'label': lab, 'frac_violation': frac, 'violation': v0[0], 'neg_lobe': v0[1], 'rise': v0[2],
            'rho_min': float(rho0[int(round(TAU_MIN / dt)):int(round(TAU_MAX / dt)) + 1].min()),
            'n_units': int(n)}, rho0


# ---------------------------------------------------------------- one-mode fit (Corollary 4.2)
def fit_mode(rho, dt):
    """Least squares fit of rho(tau) = exp(-lam tau) cos(Om tau) on [0, TAU_MAX]."""
    from scipy.optimize import least_squares
    hi = int(round(TAU_MAX / dt)) + 1
    tau = dt * np.arange(hi); r = rho[:hi]
    best = None
    for lam0 in (0.1, 0.3, 1.0, 3.0):
        for om0 in (0.05, 0.3, 1.0, 3.0, 10.0):
            res = least_squares(lambda p: np.exp(-p[0] * tau) * np.cos(p[1] * tau) - r,
                                [lam0, om0], bounds=([1e-4, 0.0], [100.0, 100.0]))
            if best is None or res.cost < best.cost:
                best = res
    lam, om = best.x
    pred = np.exp(-lam * tau) * np.cos(om * tau)
    r2 = 1 - np.sum((pred - r) ** 2) / np.sum((r - r.mean()) ** 2)
    theta = float(np.arctan2(om, lam))
    dstar = float((np.pi / 2 - theta) / om) if om > 0 else float('inf')
    return {'lambda_per_s': float(lam), 'Omega_rad_per_s': float(om), 'theta_rad': theta,
            'theta_deg': float(np.degrees(theta)), 'delay_margin_s': dstar, 'r2': float(r2),
            'waste_phase_fraction': float(2 * theta / np.pi)}


def fit_boot(S, N, dt, rng, nb=50):
    n = S.shape[0]
    th, dm = [], []
    for b in range(nb):
        idx = rng.integers(0, n, n)
        f = fit_mode(rho_of(S[idx], N[idx]), dt)
        th.append(f['theta_deg']); dm.append(f['delay_margin_s'])
    return {'theta_deg_2.5_97.5': [float(np.percentile(th, 2.5)), float(np.percentile(th, 97.5))],
            'delay_margin_s_2.5_97.5': [float(np.percentile(dm, 2.5)), float(np.percentile(dm, 97.5))]}


# ---------------------------------------------------------------- smoke test
def synth(lengths, dt, kind, rng, tc=1.0):
    """Gaussian signals with the given lengths. kind 'ou': rho = exp(-tau/tc).
    kind 'osc': rho = exp(-tau) cos(2 tau), from a damped oscillator driven by noise."""
    out = []
    for n in lengths:
        if kind == 'ou':
            a = np.exp(-dt / tc)
            e = rng.standard_normal(n) * np.sqrt(1 - a * a)
            from scipy.signal import lfilter
            e[0] = rng.standard_normal() / a          # stationary start
            x = lfilter([1.0], [1.0, -a], e)
        else:
            # exact discretization of a complex OU: z' = (-1 + 2i) z + noise. Re z has rho = e^-t cos 2t
            lam, om = 1.0, 2.0
            a = np.exp((-lam + 1j * om) * dt)
            q = np.sqrt((1 - np.exp(-2 * lam * dt)))
            e = (rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2) * q
            from scipy.signal import lfilter
            e[0] = (rng.standard_normal() + 1j * rng.standard_normal()) / np.sqrt(2) / a
            z = lfilter([1.0], [1.0, -a], e)
            x = np.sqrt(2) * z.real
        out.append(x)
    return out


def smoke(lengths, dt, rng):
    nlag = int(round(TAU_MAX / dt)) + 1
    res = {}
    for key, kind, tc, true in (('ou_1s', 'ou', 1.0, 'calm-compatible'), ('ou_3s', 'ou', 3.0, 'calm-compatible'),
                                ('osc', 'osc', 1.0, 'oscillating')):
        xs = synth(lengths, dt, kind, rng, tc)
        ms = [np.ones(len(x), bool) for x in xs]
        S, N = unit_sums(xs, ms, 0.0, nlag)
        lab, rho = label(S, N, dt, rng)
        lab['true'] = true
        lab['right'] = lab['label'] == true
        if kind == 'osc':
            lab['fit'] = fit_mode(rho, dt)
        res[key] = lab
    res['pass'] = bool(res['ou_1s']['right'] and res['ou_3s']['right'] and res['osc']['right'])
    return res


# ---------------------------------------------------------------- main
NAMES = ['trjNum', 't', 'vx', 'vy', 'vx_smooth', 'vy_smooth', 'dtheta_smooth', 'signal', 'signal_mask', 'fps']


def series_of(d, segs, name, dt):
    xs, ms = [], []
    for a, b in segs:
        if (b - a) * dt < MIN_LEN:
            continue
        if name == 'upwind':
            x = -d['vx_smooth'][a:b]
        elif name == 'upwind_raw':
            x = -d['vx'][a:b]
        elif name == 'crosswind':
            x = d['vy_smooth'][a:b]
        elif name == 'turn':
            x = d['dtheta_smooth'][a:b]
        elif name == 'odor':
            x = d['signal'][a:b]
        else:
            raise KeyError(name)
        m = np.isfinite(x)
        if name == 'odor':
            m &= d['signal_mask'][a:b] > 0.5
        xs.append(np.where(m, x, 0.0)); ms.append(m)
    return xs, ms


def analyse(d, segs, dt, name, rng, fit=True):
    nlag = int(round(TAU_MAX / dt)) + 1
    xs, ms = series_of(d, segs, name, dt)
    allx = np.concatenate([x[m] for x, m in zip(xs, ms)])
    S, N = unit_sums(xs, ms, float(allx.mean()), nlag)
    lab, rho = label(S, N, dt, rng)
    lab['rho_at_s'] = {str(s): float(rho[int(round(s / dt))]) for s in (0.25, 0.5, 1, 2, 3, 5, 7.5, 10)}
    if fit and lab['label'] == 'oscillating':
        lab['fit'] = fit_mode(rho, dt)
        lab['fit'].update(fit_boot(S, N, dt, rng))
    return lab


def main(mode):
    global MIN_LEN, TAU_MIN
    rng = np.random.default_rng(SEED)
    d = read_group('ComplexPlume/Smoke', NAMES)
    segs = trajectories(d)
    dt = float(np.median(np.diff(d['t'])[np.diff(d['trjNum']) == 0]))
    lengths = [b - a for a, b in segs if (b - a) * dt >= MIN_LEN]
    out = {'dt_s': dt, 'n_trajectories': len(segs), 'n_used': len(lengths),
           'hours_used': float(sum(lengths) * dt / 3600), 'seed': SEED, 'nboot': NBOOT,
           'delta': DELTA, 'tau_range_s': [TAU_MIN, TAU_MAX]}
    out['K7-s'] = smoke(lengths, dt, rng)
    if mode == 'smoke':
        json.dump(out, sys.stdout, indent=1)
        return
    sig = {}
    for name in ('upwind', 'crosswind', 'odor', 'turn'):
        sig[name] = analyse(d, segs, dt, name, rng)
    lu, lc = sig['upwind']['label'], sig['crosswind']['label']
    if 'oscillating' in (lu, lc):
        v = 'flies oscillate'
    elif lu == lc == 'calm-compatible':
        v = 'calm'
    else:
        v = 'unclear'
    out['K7-1'] = {'upwind': sig['upwind'], 'crosswind': sig['crosswind'], 'verdict': v}
    out['K7-2'] = sig['odor']
    out['K7-3'] = {k: sig[k].get('fit') for k in sig if 'fit' in sig[k]}
    out['turn'] = sig['turn']
    # sensitivity (descriptive)
    sens = {'upwind_raw': analyse(d, segs, dt, 'upwind_raw', rng, fit=False)}
    keep = MIN_LEN
    MIN_LEN = 10.0
    sens['min_len_10s'] = {k: analyse(d, segs, dt, k, rng, fit=False)['label'] for k in ('upwind', 'crosswind', 'odor')}
    MIN_LEN = keep
    keep = TAU_MIN
    TAU_MIN = 0.5
    sens['tau_min_0.5s'] = {k: analyse(d, segs, dt, k, rng, fit=False)['label'] for k in ('upwind', 'crosswind', 'odor')}
    TAU_MIN = keep
    out['sensitivity'] = sens
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({'K7-s': out['K7-s']['pass'], 'K7-1': v, 'upwind': lu, 'crosswind': lc,
                      'odor': sig['odor']['label'], 'turn': sig['turn']['label']}, indent=1))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'all')
