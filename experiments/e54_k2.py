"""K2: calm labels of E. coli kinase step responses, cell by cell (docs/K2.md).

Input: data_open/k2/k2_table.npz (from e54_k2_load.py).
Output: results/e54_k2.json.

Run:  python experiments/e54_k2.py smoke   (synthetic cells only)
      python experiments/e54_k2.py         (all rules)
"""
import json, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLE = os.path.join(ROOT, 'data_open', 'k2', 'k2_table.npz')
OUT = os.path.join(ROOT, 'results', 'e54_k2.json')

SEED = 20261213
NBOOT = 200
NPOST = 9            # samples after the step: t = 0, 0.5, ..., 4.0 s
NPRE = 6             # samples before the step for the baseline (3 s)
DT = 0.5
TJ = DT * np.arange(NPOST)
TWIN = TJ[-1]
LAM = 10 ** np.linspace(np.log10(3 / TWIN), np.log10(2 / DT), 101)   # 0.75 to 4 per s
# trapezoid weights times exp(-lambda t)
_w = np.full(NPOST, DT); _w[0] = _w[-1] = DT / 2
W = np.exp(-np.outer(LAM, TJ)) * _w          # [n_lambda, NPOST]
TINY = 1e-8
HI = 0.95


def load():
    z = np.load(TABLE, allow_pickle=False)
    return {k: z[k] for k in z.files}


def step_index(s):
    """First sample where s goes above its first value. -1 if none."""
    d = s - s[..., :1]
    up = d > 1e-9 * np.maximum(1.0, np.abs(s[..., :1]))
    return np.where(up.any(-1), up.argmax(-1), -1)


def responses(a, k):
    """r_j = a[k+j] - mean(a[k-NPRE:k]) for j < NPOST. NaN rows if k does not fit."""
    n = a.shape[0]
    r = np.full((n, NPOST), np.nan)
    ok = (k >= NPRE) & (k + NPOST <= a.shape[1])
    idx = np.where(ok)[0]
    for i in idx:
        kk = k[i]
        r[i] = a[i, kk:kk + NPOST] - a[i, kk - NPRE:kk].mean()
    return r


def label_from_boot(Rb):
    """Rb: [NBOOT, n_lambda] transforms of the bootstrap means."""
    m = np.max(np.abs(Rb), axis=1, keepdims=True)
    keep = np.abs(Rb) > TINY * m
    pos = ((Rb > 0) & keep).any(1)
    neg = ((Rb < 0) & keep).any(1)
    change = pos & neg
    fb = change.mean()
    if fb >= HI:
        lab = 'calm B'
    elif fb <= 1 - HI:
        lab = 'calm A'
    else:
        lab = 'unresolved'
    return lab, float(fb)


def boot_label(Runits, rng):
    """Runits: [n_units, n_lambda]. Resample the units, label the mean."""
    n = Runits.shape[0]
    if n < 2:
        return 'too few', float('nan')
    idx = rng.integers(0, n, size=(NBOOT, n))
    Rb = Runits[idx].mean(1)
    return label_from_boot(Rb)


def trial_table(D):
    """One row for each (cell, trial): level, step index, r."""
    a, s = D['a'], D['s']
    nc, ntr, ns = a.shape
    k = step_index(s)                          # [nc, ntr]
    first = s[:, :, 0]; last = s[:, :, -1]
    kind = np.where(np.isclose(first, last), 'flat', np.where(first < last, 'up', 'down'))
    lev = np.round(last - first, 9)
    return k, kind, lev


def kernels(h=0.3):
    """The two synthetic responses of the smoke test (units of a)."""
    rA = -h * (1 - np.exp(-TJ / 0.2)) * np.exp(-TJ / 10.0)       # drop, slow return, no crossing
    # drop, fast return and overshoot: R-hat changes sign inside the grid
    rB = -h * np.exp(-TJ / 0.3) + 0.9 * h * (1 - np.exp(-TJ / 1.0))
    return rA, rB


def unit_table(D):
    """For each (cell, level) of the up trials with a full window: the transforms
    R-hat of its trials [n_rep, n_lambda] and the residuals (trial minus the mean of
    its repeats). Returns a list of dicts."""
    a = D['a']; fi = D['file_index']
    k, kind, lev = trial_table(D)
    units = []
    for c in range(a.shape[0]):
        ok = (kind[c] == 'up') & (k[c] >= NPRE) & (k[c] + NPOST <= a.shape[2])
        if not ok.any():
            continue
        r = responses(a[c][ok], k[c][ok])
        L = lev[c][ok]
        for v in np.unique(L):
            sel = L == v
            if sel.sum() < 3:
                continue
            units.append({'cell': c, 'file': int(fi[c]), 'level': float(v),
                          'r': r[sel], 'resid': r[sel] - r[sel].mean(0)})
    return units


def level_rank(units):
    """Rank 0..4 of each unit level inside its file (lowest = 0)."""
    byf = {}
    for u in units:
        byf.setdefault(u['file'], set()).add(u['level'])
    for u in units:
        lv = sorted(byf[u['file']])
        u['rank'] = lv.index(u['level'])
    return units


def count(lab, true, cc):
    if lab == true:
        cc['right'] += 1
    elif lab in ('unresolved', 'too few'):
        cc['unresolved'] += 1
    else:
        cc['wrong'] += 1


def smoke(units, rng, h=0.3):
    """Synthetic cells: the residuals of the real up trials of each (cell, level)
    plus a known response. Group = (file, level)."""
    rA, rB = kernels(h)
    RA0, RB0 = W @ rA, W @ rB
    labA0 = 'calm B' if (RA0.max() > 0 and RA0.min() < 0) else 'calm A'
    labB0 = 'calm B' if (RB0.max() > 0 and RB0.min() < 0) else 'calm A'
    res = {'h': h, 'kernel_A_true': labA0, 'kernel_B_true': labB0}
    if labB0 == 'calm B':
        j = np.where(np.diff(np.sign(RB0)) != 0)[0][0]
        res['kernel_B_sign_change_lambda'] = float(LAM[j])
    cells = {n: {'right': 0, 'wrong': 0, 'unresolved': 0} for n in 'AB'}
    groups = {n: {'right': 0, 'wrong': 0, 'unresolved': 0} for n in 'AB'}
    G = {}
    for u in units:
        for n, kern, true in (('A', rA, labA0), ('B', rB, labB0)):
            Rt = (u['resid'] + kern) @ W.T
            lab, _ = boot_label(Rt, rng)
            count(lab, true, cells[n])
            G.setdefault((n, u['file'], u['level']), []).append(Rt.mean(0))
    for (n, f, v), lst in G.items():
        true = labA0 if n == 'A' else labB0
        lab, _ = boot_label(np.array(lst), rng)
        count(lab, true, groups[n])
    res['cells'] = cells
    res['groups'] = groups
    return res


def down_index(s):
    d = s - s[..., :1]
    dn = d < -1e-9 * np.maximum(1.0, np.abs(s[..., :1]))
    return np.where(dn.any(-1), dn.argmax(-1), -1)


def special_units(D, which):
    """Units of the 'down' trials, or of the 'flat' trials (no change of s).
    A flat trial gets the median step index of the down trials of its cell."""
    a, s = D['a'], D['s']; fi = D['file_index']
    k, kind, lev = trial_table(D)
    kd = down_index(s)
    units = []
    for c in range(a.shape[0]):
        isd = kind[c] == 'down'
        if not isd.any():
            continue
        if which == 'down':
            kk = kd[c]
            ok = isd & (kk >= NPRE) & (kk + NPOST <= a.shape[2])
            L = lev[c]
        else:
            kk = np.full(kind[c].shape, int(np.median(kd[c][isd])))
            ok = (kind[c] == 'flat') & (kk >= NPRE) & (kk + NPOST <= a.shape[2])
            L = np.zeros(kind[c].shape)
        if not ok.any():
            continue
        r = responses(a[c][ok], kk[ok])
        for v in np.unique(L[ok]):
            sel = L[ok] == v
            if sel.sum() < 3:
                continue
            units.append({'cell': c, 'file': int(fi[c]), 'level': float(v), 'r': r[sel]})
    return units


def label_units(units, rng):
    """Cell labels and group (file, level) labels of the mean."""
    G, cells = {}, []
    for u in units:
        Rt = u['r'] @ W.T
        lab, fb = boot_label(Rt, rng)
        cells.append(lab)
        u['label'] = lab
        G.setdefault((u['file'], u['level']), []).append((Rt.mean(0), u['r'].mean(0), lab))
    groups = []
    for (f, v), lst in sorted(G.items()):
        R = np.array([x[0] for x in lst]); r = np.array([x[1] for x in lst])
        lab, fb = boot_label(R, rng)
        cc = {'calm A': 0, 'calm B': 0, 'unresolved': 0, 'too few': 0}
        for x in lst:
            cc[x[2]] += 1
        groups.append({'file': int(f), 'level': v, 'n_cells': len(lst), 'label': lab,
                       'frac_change': fb, 'mean_r': [round(float(x), 4) for x in r.mean(0)],
                       'cells': cc})
    return groups


def verdict_k2_2(groups):
    res = [g for g in groups if g['label'] in ('calm A', 'calm B')]
    nb = sum(g['label'] == 'calm B' for g in res)
    na = len(res) - nb
    fb = nb / len(res) if res else float('nan')
    v = 'calm A' if fb <= 0.05 else ('calm B common' if fb >= 0.25 else 'mixed')
    return {'resolved': len(res), 'calm A': na, 'calm B': nb,
            'unresolved': len(groups) - len(res), 'frac_B': fb, 'verdict': v}


def verdict_k2_3(groups, units):
    lab_by_group = {(g['file'], g['level']): g['label'] for g in groups}
    n_res = n_b = 0
    for u in units:
        if lab_by_group.get((u['file'], u['level'])) != 'calm A':
            continue
        if u['label'] in ('calm A', 'calm B'):
            n_res += 1
            n_b += u['label'] == 'calm B'
    fb = n_b / n_res if n_res else float('nan')
    return {'resolved_cells_in_calmA_groups': n_res, 'calm_B_cells': n_b, 'frac_B': fb,
            'verdict': 'some cells calm B' if fb >= 0.01 else 'cells calm A'}


def main(mode):
    rng = np.random.default_rng(SEED)
    D = load()
    out = {'grid_lambda_per_s': [float(LAM[0]), float(LAM[-1]), len(LAM)],
           'window_s': float(TWIN), 'seed': SEED, 'nboot': NBOOT}
    units = level_rank(unit_table(D))
    out['units'] = len(units)
    s = smoke(units, rng, 0.3)
    s['pass'] = (s['groups']['A']['right'] >= 0.95 * sum(s['groups']['A'].values())
                 and s['groups']['B']['right'] >= 0.95 * sum(s['groups']['B'].values())
                 and s['groups']['A']['wrong'] == 0 and s['groups']['B']['wrong'] == 0)
    out['K2-s'] = s
    if mode == 'smoke':
        out['K2-s_h0.1'] = smoke(units, rng, 0.1)
        json.dump(out, sys.stdout, indent=1)
        return
    names = D['names']
    # K2-0: the flat trials
    fu = special_units(D, 'flat')
    fg = label_units(fu, rng)
    for g in fg:
        g['name'] = str(names[g['file']])
    out['K2-0'] = {'groups': fg, 'pass': all(g['label'] != 'calm B' for g in fg),
                   'cells': {lab: sum(u['label'] == lab for u in fu)
                             for lab in ('calm A', 'calm B', 'unresolved')}}
    # K2-1: the up steps
    groups = label_units(units, rng)
    rank = {(u['file'], u['level']): u['rank'] for u in units}
    for g in groups:
        g['name'] = str(names[g['file']])
        g['background'] = str(D['background'][g['file']])
        g['foreground'] = str(D['foreground'][g['file']])
        g['rank'] = rank[(g['file'], g['level'])]
    out['K2-1'] = groups
    out['K2-2'] = verdict_k2_2(groups)
    out['K2-2_by_rank'] = {r: verdict_k2_2([g for g in groups if g['rank'] == r]) for r in range(5)}
    out['K2-3'] = verdict_k2_3(groups, units)
    # K2-d: the down steps (descriptive)
    du = special_units(D, 'down')
    dg = label_units(du, rng)
    for g in dg:
        g['name'] = str(names[g['file']])
    out['K2-d'] = dg
    # Sensitivity (descriptive): a baseline of 3 samples, and a window of 3.5 s
    sens = {}
    global NPRE
    keep = NPRE
    NPRE = 3
    u3 = level_rank(unit_table(D))
    sens['baseline_3'] = verdict_k2_2(label_units(u3, np.random.default_rng(SEED)))
    NPRE = keep
    sens['window_3.5s'] = window_sensitivity(D)
    out['sensitivity'] = sens
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: out[k] for k in ('K2-2', 'K2-3')}, indent=1))
    print('K2-s pass', s['pass'], ' K2-0 pass', out['K2-0']['pass'])


def window_sensitivity(D):
    """The K2-2 count with the first 8 samples only (t = 0 to 3.5 s)."""
    global W, LAM, TJ, TWIN, NPOST
    saved = (W, LAM, TJ, TWIN, NPOST)
    NPOST = 8
    TJ = DT * np.arange(NPOST); TWIN = TJ[-1]
    LAM = 10 ** np.linspace(np.log10(3 / TWIN), np.log10(2 / DT), 101)
    w = np.full(NPOST, DT); w[0] = w[-1] = DT / 2
    W = np.exp(-np.outer(LAM, TJ)) * w
    try:
        u = level_rank(unit_table(D))
        return verdict_k2_2(label_units(u, np.random.default_rng(SEED)))
    finally:
        W, LAM, TJ, TWIN, NPOST = saved


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'all')
