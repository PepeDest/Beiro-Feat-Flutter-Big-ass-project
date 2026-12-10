"""Post-hoc check of K5a (docs/K.md). NOT a pre-registered rule.

For the 3 J1 systems with the largest K5a error, the same check (the same random filters) with the frequency grid of
semcontrols (28 000 points over [1e-6, 1e9]) and with a grid 10 times finer (280 000 points over [1e-8, 1e10]).

    python experiments/posthoc_k5a.py
"""
import os, pathlib, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e41_k5_criterion as e41
import semcontrols.usedflow as uf

FINE = dict(n=280_000, lo=1e-8, hi=1e10)

if __name__ == "__main__":
    base = dict(uf.GRID)
    for fam, i in (("R", 1391), ("R", 1068), ("R", 97)):
        uf.GRID = base
        a = e41.run_j1(fam, [i])[0]["k5a_err"]
        uf.GRID = FINE
        b = e41.run_j1(fam, [i])[0]["k5a_err"]
        uf.GRID = base
        print(f"{fam}{i}: K5a error {a:.3g} on the grid of J, {b:.3g} on the fine grid", flush=True)
