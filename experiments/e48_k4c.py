"""K4c: the calm A / calm B label of the NF-kB response to one TNF step, by cell-cycle phase.

Rules: docs/K4c.md (written before this script ran). Data: Dryad th18q (Ankers et al. 2016, CC0).
Usage: python experiments/e48_k4c.py            (from the repository root)
Output: results/e48_k4c.json
"""
import csv, json, math, os, sys
from collections import Counter
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from e48_k4c_load import load  # noqa: E402

XLS = 'data_open/k4c/raw/BAC+BAC+Stable+cell+phase+Meta+data_Dryad.xls'
BOOK1 = 'data_open/k4c/origin_dump/spread_Book1.tsv'
OUT = 'results/e48_k4c.json'
NB = 200
PHASES = ['G1', 'G1/S', 'S', 'G2']
GRIDS = {'main': (120.0, np.logspace(math.log10(1 / 40), -1, 61)),
         'wide': (360.0, np.logspace(math.log10(1 / 120), -1, 101))}


def prep(cell, T, pre=60.0, maxgap=50.0):
    """Pre-TNF points, the post-TNF window [0, T] (end points by interpolation), or None if not usable."""
    t, y = cell['t_min'], cell['y']
    mp = (t >= -pre) & (t < 0)
    # rules: at least 5 points before TNF and data from at least 60 min before TNF. The baseline window needs at
    # least 3 points for the blocks of 3 (clarification after the first run, see docs/K4c.md).
    if (t < 0).sum() < 5 or mp.sum() < 3 or t.min() > -pre or t.max() < T:
        return None
    w = (t >= -pre) & (t <= T)
    if np.any(np.diff(t[w]) > maxgap):
        return None
    tq = t[(t > 0) & (t < T)]
    tt = np.concatenate([[0.0], tq, [T]])
    yy = np.interp(tt, t, y)
    return dict(y_pre=y[mp], t=tt, y=yy)


def rhat(t, r, lam):
    return np.trapezoid(np.exp(-np.outer(lam, t)) * r[None, :], t, axis=1)


def sign_change(R):
    m = np.abs(R) > 1e-8 * np.max(np.abs(R))
    s = np.sign(R[m])
    return bool(s.min() < 0 < s.max())


def blocks(n_src, n_out, rng, L=3):
    """Indices of a block bootstrap: blocks of L consecutive points of a series of length n_src."""
    starts = rng.integers(0, n_src - L + 1, size=int(math.ceil(n_out / L)))
    return np.concatenate([np.arange(s, s + L) for s in starts])[:n_out]


def label_cell(p, lam, rng):
    yp = p['y_pre']; dev = yp - yp.mean()
    ch = 0
    for _ in range(NB):
        b = yp[blocks(len(yp), len(yp), rng)].mean()
        e = dev[blocks(len(yp), len(p['y']), rng)]
        ch += sign_change(rhat(p['t'], p['y'] + e - b, lam))
    f = ch / NB
    lab = 'calm B' if f >= 0.95 else ('calm A' if 1 - f >= 0.95 else 'unresolved')
    R0 = rhat(p['t'], p['y'] - yp.mean(), lam)
    return lab, f, sign_change(R0)


def label_mean(ps, T, lam, rng):
    g = np.arange(0.0, T + 1e-9, 1.0)
    rs = np.array([np.interp(g, p['t'], p['y'] - p['y_pre'].mean()) for p in ps])
    point = sign_change(rhat(g, rs.mean(0), lam))
    ch = 0
    for _ in range(NB):
        idx = rng.integers(0, len(ps), size=len(ps))
        ch += sign_change(rhat(g, rs[idx].mean(0), lam))
    f = ch / NB
    lab = 'calm B' if f >= 0.95 else ('calm A' if 1 - f >= 0.95 else 'unresolved')
    return dict(label=lab, frac_change=f, point_change=point, n=len(ps))


def gamma2(t, a):
    return t * np.exp(-t / a) / a ** 2


def synthetic(cells, rng):
    T, lam = GRIDS['main']
    a, b = 10.0, 25.0
    A = 0.2 * a * math.e
    shapes = {'A': lambda t: A * gamma2(t, a),
              'B': lambda t: A * gamma2(t, a) - 2 * A * gamma2(t, b)}
    truth = {'A': sign_change(A / (1 + a * lam) ** 2),
             'B': sign_change(A / (1 + a * lam) ** 2 - 2 * A / (1 + b * lam) ** 2)}
    out = {}
    for k, f in shapes.items():
        ps, labs = [], []
        for c in cells:
            p = prep(c, T)
            if p is None:
                continue
            yp = p['y_pre']; dev = yp - yp.mean()
            ys = yp.mean() + f(p['t']) + dev[blocks(len(yp), len(p['t']), rng)]
            q = dict(y_pre=yp, t=p['t'], y=ys)
            ps.append(q)
            labs.append(label_cell(q, lam, rng)[0])
        want = 'calm B' if truth[k] else 'calm A'
        wrong = 'calm A' if want == 'calm B' else 'calm B'
        n = len(labs); cnt = Counter(labs)
        m = label_mean(ps, T, lam, rng)
        out[k] = dict(true_label=want, n=n, counts=dict(cnt), right_or_unres=(cnt[want] + cnt['unresolved']) / n,
                      wrong=cnt[wrong] / n, mean=m)
    ok = all(out[k]['mean']['label'] == out[k]['true_label'] and out[k]['right_or_unres'] >= 0.95
             and out[k]['wrong'] <= 0.02 for k in out)
    out['verdict'] = 'pass' if ok else 'fail'
    return out


def ffh_mc(table, nsim=100000, seed=0):
    """Fisher-Freeman-Halton exact test by Monte Carlo: permute the labels with the margins fixed."""
    rng = np.random.default_rng(seed)
    rows = np.repeat(np.arange(table.shape[0]), table.sum(1))
    cols = np.repeat(np.arange(table.shape[1]), table.sum(0))
    lf = lambda tb: float(np.sum([math.lgamma(x + 1) for x in tb.ravel()]))
    obs = lf(table)
    hit = 0
    for _ in range(nsim):
        tb = np.zeros_like(table)
        np.add.at(tb, (rows, rng.permutation(cols)), 1)
        hit += lf(tb) >= obs - 1e-9
    return (hit + 1) / (nsim + 1)


def book1():
    rows = list(csv.reader(open(BOOK1, encoding='latin-1'), delimiter='\t'))
    names = rows[0]; data = rows[2:]
    want = {'A': 'non treated', 'C1': 'treated late G1', 'B': 'treated early S'}
    rng = np.random.default_rng(0); out = {}
    for col, lab in want.items():
        j = names.index(col)
        v = []
        for r in data:
            try:
                v.append(float(r[j]))
            except (ValueError, IndexError):
                pass
        v = np.array(v)
        bs = [np.median(rng.choice(v, len(v))) for _ in range(2000)]
        out[lab] = dict(n=len(v), median_h=float(np.median(v)), ci95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))])
    return out


def main():
    rng = np.random.default_rng(20261212)
    cells = load(XLS)
    res = dict(n_traces=len(cells), traces_by_phase=dict(Counter(c['phase'] for c in cells)))
    res['K4c-s'] = synthetic(cells, rng)
    print('K4c-s', res['K4c-s']['verdict'], {k: (v['counts'], v['mean']['label']) for k, v in res['K4c-s'].items() if k != 'verdict'})
    per = {}
    for gname, (T, lam) in GRIDS.items():
        cl, groups = [], {ph: [] for ph in PHASES}
        for i, c in enumerate(cells):
            p = prep(c, T)
            if p is None:
                continue
            lab, f, pt = label_cell(p, lam, rng)
            cl.append(dict(i=i, sheet=c['sheet'], col=c['col'], name=c['name'], phase=c['phase'],
                           certain=not c['note'], label=lab, frac_change=f, point_change=pt))
            groups[c['phase']].append(p)
        summ = {}
        for ph in PHASES + ['all']:
            sel = [x for x in cl if ph == 'all' or x['phase'] == ph]
            ps = [p for q in PHASES for p in groups[q]] if ph == 'all' else groups[ph]
            cnt = Counter(x['label'] for x in sel)
            summ[ph] = dict(n=len(sel), frac={k: cnt[k] / len(sel) if sel else None for k in ['calm A', 'calm B', 'unresolved']},
                            mean=label_mean(ps, T, lam, rng) if len(ps) >= 2 else None)
        per[gname] = dict(T_min=T, lam_min=float(lam[0]), lam_max=float(lam[-1]), cells=cl, summary=summ)
        print(gname, {ph: (s['n'], {k: round(v, 2) for k, v in s['frac'].items() if v is not None}, s['mean']['label'] if s['mean'] else None) for ph, s in summ.items()})
    res['K4c-1'] = per
    sel = [x for x in per['main']['cells'] if x['certain'] and x['label'] != 'unresolved']
    nB = sum(x['label'] == 'calm B' for x in sel)
    tab = np.array([[sum(1 for x in sel if x['phase'] == ph and x['label'] == L) for L in ['calm A', 'calm B']] for ph in PHASES])
    tab = tab[tab.sum(1) > 0]
    if nB < 10:
        k2 = dict(verdict='not testable', n_calmB=nB, table=tab.tolist())
    else:
        p = ffh_mc(tab)
        k2 = dict(verdict='depends' if p < 0.05 else 'no evidence', p=p, n_calmB=nB, table=tab.tolist())
    res['K4c-2'] = k2
    print('K4c-2', k2)
    res['K4c-3'] = dict(book1=book1(), labels_main={ph: per['main']['summary'][ph]['mean']['label'] if per['main']['summary'][ph]['mean'] else None for ph in ['G1/S', 'S']},
                        labels_wide={ph: per['wide']['summary'][ph]['mean']['label'] if per['wide']['summary'][ph]['mean'] else None for ph in ['G1/S', 'S']})
    print('K4c-3', res['K4c-3'])
    json.dump(res, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
