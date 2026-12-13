"""K7 post-hoc check (2026-12-13). NOT a pre-registered rule.

Can each fly oscillate, while the mean over the flies looks calm? (Flies that cast
at different rhythms give a mean autocovariance with no negative lobe.)

For each trajectory of at least 20 s: its own rho_i(tau) (its own mean removed),
and its deepest negative lobe on [0.2 s, 10 s]. The same for synthetic OU signals
(1 s and 3 s) with the same lengths. If real flies have deep lobes much more often
than the OU signals, single flies oscillate.

Output: results/e55_k7_posthoc.json
"""
import json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e55_k7 as K

OUT = os.path.join(K.ROOT, 'results', 'e55_k7_posthoc.json')
LEVELS = (-0.2, -0.3, -0.5)


def lobes(xs, ms, dt):
    nlag = int(round(K.TAU_MAX / dt)) + 1
    lo = int(round(K.TAU_MIN / dt))
    out = []
    for x, m in zip(xs, ms):
        mu = x[m].mean()
        s, c = K.lag_sums(x - mu, m, nlag)
        C = s / np.maximum(c, 1)
        rho = C / C[0]
        out.append(float(rho[lo:].min()) if C[0] > 0 else np.nan)
    v = np.array(out)
    return v[np.isfinite(v)]      # a trajectory with no valid odor sample does not count


def frac(v):
    return {str(l): float(np.mean(v < l)) for l in LEVELS}


def main():
    rng = np.random.default_rng(K.SEED + 7)
    d = K.read_group('ComplexPlume/Smoke', K.NAMES)
    segs = K.trajectories(d)
    dt = float(np.median(np.diff(d['t'])[np.diff(d['trjNum']) == 0]))
    out = {}
    lengths = None
    for name in ('upwind', 'crosswind', 'odor'):
        xs, ms = K.series_of(d, segs, name, dt)
        lengths = [len(x) for x in xs]
        v = lobes(xs, ms, dt)
        out[name] = {'n': len(v), 'median_min_rho': float(np.median(v)), 'frac_below': frac(v)}
    for tc in (1.0, 3.0):
        xs = K.synth(lengths, dt, 'ou', rng, tc)
        ms = [np.ones(len(x), bool) for x in xs]
        v = lobes(xs, ms, dt)
        out[f'ou_{tc:g}s'] = {'n': len(v), 'median_min_rho': float(np.median(v)), 'frac_below': frac(v)}
    xs = K.synth(lengths, dt, 'osc', rng)
    ms = [np.ones(len(x), bool) for x in xs]
    v = lobes(xs, ms, dt)
    out['osc'] = {'n': len(v), 'median_min_rho': float(np.median(v)), 'frac_below': frac(v)}
    with open(OUT, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
