"""K2: read the Dryad nvx0k6dzz single-cell FRET files into one table.

Input: data_open/k2/raw/*.mat (Moore, Kamino, Kottou, Shimizu, Emonet, CC0)
and data_open/k2/raw/BackgroundLIst.txt.
Output: data_open/k2/k2_table.npz and a short structure report on stdout.

Each .mat holds reorgData.resp_data, one entry for each cell. For each cell:
a, t, s are [35 x 20]: 35 trials of 20 samples at 2 Hz, with a step of the
foreground ligand inside each trial.
"""
import json, os, sys
import numpy as np
import scipy.io as sio

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, 'data_open', 'k2', 'raw')
OUT = os.path.join(ROOT, 'data_open', 'k2', 'k2_table.npz')


def read_conditions():
    cond = {}
    with open(os.path.join(RAW, 'BackgroundLIst.txt'), encoding='utf-8') as fh:
        next(fh)
        for line in fh:
            line = line.strip()
            if not line:
                continue
            # The separators are tabs, but one line uses a space after the name.
            name, rest = line.split('.mat', 1)
            parts = [p.strip() for p in rest.strip().split('\t') if p.strip()]
            if len(parts) != 2:
                raise ValueError(f'cannot read line: {line!r}')
            cond[name + '.mat'] = (parts[0], parts[1])
    return cond


def main():
    cond = read_conditions()
    files = sorted(f for f in os.listdir(RAW) if f.endswith('.mat'))
    A, S, T, FILE, CELL = [], [], [], [], []
    report = {'files': len(files), 'listed': len(cond), 'not_listed': [], 'shapes': {},
              'step_index': {}, 'nan_cells': 0, 'cells': 0}
    for fi, f in enumerate(files):
        if f not in cond:
            report['not_listed'].append(f)
        m = sio.loadmat(os.path.join(RAW, f), squeeze_me=True, struct_as_record=False)
        R = np.atleast_1d(m['reorgData'].resp_data)
        for ci, c in enumerate(R):
            a, s, t = np.asarray(c.a, float), np.asarray(c.s, float), np.asarray(c.t, float)
            key = str(a.shape)
            report['shapes'][key] = report['shapes'].get(key, 0) + 1
            if a.shape != (35, 20):
                continue
            for row in s:
                k = int(np.argmax(row > 0)) if np.any(row > 0) else -1
                report['step_index'][str(k)] = report['step_index'].get(str(k), 0) + 1
            if not np.all(np.isfinite(a)):
                report['nan_cells'] += 1
            A.append(a); S.append(s); T.append(t); FILE.append(fi); CELL.append(ci)
            report['cells'] += 1
    names = np.array(files)
    bg = np.array([cond.get(f, ('?', '?'))[0] for f in files])
    fg = np.array([cond.get(f, ('?', '?'))[1] for f in files])
    np.savez_compressed(OUT, a=np.array(A), s=np.array(S), t=np.array(T),
                        file_index=np.array(FILE), cell=np.array(CELL),
                        names=names, background=bg, foreground=fg)
    levels = {}
    for fi, f in enumerate(files):
        sel = np.array(FILE) == fi
        lv = np.unique(np.round(np.array(S)[sel][:, :, -1], 6))
        levels[f] = lv.tolist()
    report['levels_per_file'] = levels
    report['cells_per_file'] = {f: int(np.sum(np.array(FILE) == i)) for i, f in enumerate(files)}
    json.dump(report, sys.stdout, indent=1)


if __name__ == '__main__':
    main()
