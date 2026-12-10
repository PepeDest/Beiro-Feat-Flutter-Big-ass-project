"""Probe the unexplained K1c points (post hoc): input size, non-normality and the spread of K between two
arithmetic paths (LU solve and complex Schur)."""
import json, os, pathlib, sys
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.linalg import schur, solve_triangular
sys.path.insert(0, "experiments")
import e42_k1_biomodels as e42

summ = json.loads(pathlib.Path("results/e42_k1_posthoc.json").read_text())
todo = {}
for mid, fam, *_ in summ["K1c"]["still_not_noisy"]:
    todo.setdefault(mid, set()).add(fam)
rows = []
for mid, fams in sorted(todo.items()):
    r = json.loads(pathlib.Path(f"cluster_out_k/posthoc_k1/cd_{mid}.json").read_text())
    res, st = e42.load_model(e42.DATA / f"{mid}.xml")
    A, Q = res["A"], res["Q"]
    n = A.shape[0]
    ev, V = np.linalg.eig(A)
    condV = float(np.linalg.cond(V))
    T, Z = schur(A.astype(complex), output="complex")
    for fam in sorted(fams):
        Bz = res["fam"]["I" if fam == "famI" else "II"][0]
        colmax = float(np.max(np.linalg.norm(Bz, axis=0)))
        for i, p in enumerate(r[fam]):
            if not (p["k1c_err"] > 1e-6 and p["k1c_err_log"] > 1e-6 and p["noise_ratio"] * 1e-10 <= 1e-6
                    and not p["cancel"] > 1e6):
                continue
            yo, ii, lam, Om, t0, eps = p["point"]
            c, b = Q[yo], Bz[:, ii]
            K1 = lambda s: c @ np.linalg.solve(s * np.eye(n) - A, b)
            zb, cz = Z.conj().T @ b, c @ Z
            K2 = lambda s: cz @ solve_triangular(s * np.eye(n) - T, zb)
            z = lam + 1j * Om
            ws = np.geomspace(1e-6, 1e6, 241) * abs(z)
            k1 = np.array([K1(1j * w) for w in ws]); k2 = np.array([K2(1j * w) for w in ws])
            spread_axis = float(np.max(np.abs(k1 - k2)) / np.max(np.abs(k1)))
            spread_z = float(abs(np.real(K1(z)) - np.real(K2(z))) / abs(np.real(K1(z))))
            # the size of K at z against the largest K of all inputs of the same output (the scale of this output)
            row = dict(id=mid, fam=fam, i=i, err=p["k1c_err"], err_log=p["k1c_err_log"],
                       b_rel=float(np.linalg.norm(b) / colmax), condV=condV, spread_axis=spread_axis,
                       spread_z=spread_z, ReKz=float(np.real(K1(z))), absK_max=float(np.max(np.abs(k1))),
                       cb=float(c @ b), norm_b=float(np.linalg.norm(b)))
            rows.append(row)
            print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
pathlib.Path("cluster_out_k/posthoc_k1/k1c_unexplained.json").write_text(json.dumps(rows, indent=1))
