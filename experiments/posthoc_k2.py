"""K2 post-hoc checks (2026-12-13). NOT pre-registered rules.

1. A null from the samples before the step: in the up trials with the step at
   sample 11, a false step at sample 2. Baseline = samples 0 and 1, window =
   samples 2 to 10 (4.0 s, the same grid). There is no change of s in these samples.
2. Where are the "calm B" cells of K2-3? The same draws as the main run
   (seed, order), then the count by step size rank.
3. The 240202 files: the first value of s is 2, but the background is 1 uM
   maltose. Their "down" and "flat" trials, read as steps up from 1 uM.

Output: results/e54_k2_posthoc.json
"""
import json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e54_k2 as K

OUT = os.path.join(K.ROOT, 'results', 'e54_k2_posthoc.json')


def null_units(D):
    a, s = D['a'], D['s']; fi = D['file_index']
    k, kind, lev = K.trial_table(D)
    units = []
    for c in range(a.shape[0]):
        ok = (kind[c] == 'up') & (k[c] == 11)
        if not ok.any():
            continue
        x = a[c][ok]
        r = x[:, 2:2 + K.NPOST] - x[:, 0:2].mean(1, keepdims=True)
        L = lev[c][ok]
        for v in np.unique(L):
            sel = L == v
            if sel.sum() < 3:
                continue
            units.append({'cell': c, 'file': int(fi[c]), 'level': float(v), 'r': r[sel]})
    return units


def main():
    D = K.load()
    out = {}
    # 1. the null
    rng = np.random.default_rng(K.SEED + 1)
    nu = null_units(D)
    ng = K.label_units(nu, rng)
    cnt = {lab: sum(g['label'] == lab for g in ng) for lab in ('calm A', 'calm B', 'unresolved', 'too few')}
    cc = {lab: sum(u['label'] == lab for u in nu) for lab in ('calm A', 'calm B', 'unresolved')}
    out['null_pre_step'] = {'groups': cnt, 'cells': cc, 'n_groups': len(ng), 'n_units': len(nu),
                            'calm_B_groups': [{'name': str(D['names'][g['file']]), 'level': g['level'],
                                               'n_cells': g['n_cells'], 'mean_r': g['mean_r']}
                                              for g in ng if g['label'] == 'calm B']}
    # 2. the same draws as the main run
    rng = np.random.default_rng(K.SEED)
    units = K.level_rank(K.unit_table(D))
    K.smoke(units, rng, 0.3)
    K.label_units(K.special_units(D, 'flat'), rng)
    groups = K.label_units(units, rng)
    lab_g = {(g['file'], g['level']): g['label'] for g in groups}
    by_rank = {r: {'calm A': 0, 'calm B': 0} for r in range(5)}
    for u in units:
        if lab_g[(u['file'], u['level'])] == 'calm A' and u['label'] in ('calm A', 'calm B'):
            by_rank[u['rank']][u['label']] += 1
    out['k2_3_by_rank'] = by_rank
    out['k2_3_total_B'] = sum(v['calm B'] for v in by_rank.values())
    # 3. the 240202 files
    names = list(D['names'])
    res = {}
    for nm in ('240202_FOV1.mat', '240202_FOV2.mat'):
        f = names.index(nm)
        cells = np.where(D['file_index'] == f)[0]
        s = D['s'][cells]
        res[nm] = {'first_s_values': sorted(set(np.round(s[:, :, 0].ravel(), 3).tolist())),
                   'last_s_values': sorted(set(np.round(s[:, :, -1].ravel(), 3).tolist())),
                   'background': str(D['background'][f]), 'foreground': str(D['foreground'][f])}
    rng = np.random.default_rng(K.SEED + 2)
    sp = K.special_units(D, 'down') + K.special_units(D, 'flat')
    g2 = K.label_units(sp, rng)
    for g in g2:
        g['name'] = str(D['names'][g['file']])
        g['step_up_from_1uM'] = round(2.0 + g['level'] - 1.0, 3)
    res['groups'] = [{k: g[k] for k in ('name', 'step_up_from_1uM', 'n_cells', 'label', 'frac_change', 'cells')}
                     for g in g2]
    out['file_240202'] = res
    with open(OUT, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1)[:4000])


if __name__ == '__main__':
    main()
