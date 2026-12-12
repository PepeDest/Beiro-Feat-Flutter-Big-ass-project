"""K4c: read the single-cell NF-kB traces of Ankers et al. 2016 (Dryad th18q, CC0).

Source: BAC+BAC+Stable+cell+phase+Meta+data_Dryad.xls, the six phase sheets. Each cell has a column triplet
(time in h from TNF, p65 nuclear:total, nuclear E2F). The value 42 marks a missing point. The notes in the rows
above a cell (for example "g1s?") mark a cell with an uncertain phase.
"""
import sys, hashlib, json
import numpy as np, xlrd

SHEETS = {'G1 Part 1': 'G1', 'G1 Part 2': 'G1', 'G1S Part 1': 'G1/S', 'G1S Part 2': 'G1/S',
          'S Phase Part 1': 'S', 'G2': 'G2'}
MISSING = 42.0


def load(path):
    wb = xlrd.open_workbook(path)
    cells, seen = [], set()
    for sname, phase in SHEETS.items():
        ws = wb.sheet_by_name(sname)
        # header rows: a row with 'Time(h)' or 'Time' followed by a p65 column
        for r in range(min(6, ws.nrows)):
            row = ws.row_values(r)
            for c in range(ws.ncols - 1):
                h, h2 = row[c], row[c + 1]
                if not (isinstance(h, str) and h.strip() in ('Time(h)', 'Time')):
                    continue
                if not (isinstance(h2, str) and h2.strip().lower().startswith('p65')):
                    continue
                t, y = [], []
                for rr in range(r + 1, ws.nrows):
                    a, b = ws.cell_value(rr, c), ws.cell_value(rr, c + 1)
                    if isinstance(a, float) and isinstance(b, float) and b != MISSING and a != MISSING:
                        t.append(a); y.append(b)
                    elif isinstance(a, str) and a.strip():
                        break
                if len(t) < 10:
                    continue
                t, y = np.array(t), np.array(y)
                o = np.argsort(t); t, y = t[o], y[o]
                key = hashlib.md5(np.round(y, 10).tobytes()).hexdigest()
                if key in seen:
                    continue
                seen.add(key)
                name = row[c - 1] if c > 0 and isinstance(row[c - 1], str) else ''
                note = ' '.join(str(ws.cell_value(q, cc)) for q in range(0, r) for cc in range(max(0, c - 1), min(ws.ncols, c + 3))
                                if str(ws.cell_value(q, cc)).strip())
                cells.append(dict(sheet=sname, col=c, phase=phase, name=name.strip(), note=note.strip(),
                                  t_min=60 * t, y=y))
    return cells


def usable(cell, pre=60.0, post=240.0, maxgap=30.0):
    t = cell['t_min']
    tp, tq = t[t < 0], t[t >= 0]
    if len(tp) < 5 or -tp.min() < pre or len(tq) < 2 or tq.max() < post:
        return False
    w = t[(t >= -pre) & (t <= post)]
    return bool(np.all(np.diff(w) <= maxgap))


if __name__ == '__main__':
    cells = load(sys.argv[1])
    from collections import Counter
    print('cells', len(cells), Counter(c['phase'] for c in cells))
    ok = [c for c in cells if usable(c)]
    print('usable', len(ok), Counter(c['phase'] for c in ok))
    print('with a note', Counter(c['phase'] for c in ok if c['note']))
    dts = Counter(round(float(np.median(np.diff(c['t_min']))), 1) for c in ok); print('steps', dts)
    print('post window (min) quartiles', np.percentile([c['t_min'].max() for c in ok], [0, 25, 50, 75, 100]).round())
    print('pre window (min) quartiles', np.percentile([-c['t_min'].min() for c in ok], [0, 25, 50, 75, 100]).round())
    for c in ok[:3] + ok[-3:]:
        print(c['sheet'], c['col'], c['name'], '|', c['note'][:60])
