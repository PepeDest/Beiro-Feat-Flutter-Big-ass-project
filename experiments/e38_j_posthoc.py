"""Checks after the data of the niche J cluster run (docs/J.md, "J3, J4 and J4c. Results"). Not pre-registered.

    python experiments/e38_j_posthoc.py cluster_out_j

1. J3a and J4c-a fail. For the 8 worst networks of each, we compute tr(M_XX) and q_X again with exact rational
   arithmetic (fractions.Fraction) from the float values of B and D. This shows which value is wrong: l(1) of the code
   or the check value l_M = tr(B - D inv(S)) in floats.
2. J3d gives NaN. We count the NaN simulations and give the median without them.
3. J4c-e and J4c-f. We count the final networks that never leave the band, and how often the speed limit binds.
Writes results/e38_j_posthoc.{json,md}.
"""
import json, pathlib, sys
from fractions import Fraction as Fr
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "src"), str(HERE.parent / "semcontrols" / "src")]
import e35_j3_crn as j3
import e37_j4c_chem as c
from semcontrols.scores import used_flow

N_WORST = 8


def _solve(A, b):
    """Gauss-Jordan elimination in exact fractions."""
    n = len(A)
    A = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        inv = 1 / A[col][col]
        A[col] = [v * inv for v in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [a - f * p for a, p in zip(A[r], A[col])]
    return [A[i][n] for i in range(n)]


def exact_l_q(B, D, X):
    """Exact tr(M_XX) and q_X = tr(D_XX^-1 (B S M^T)_XX) for the float matrices B and D. S solves B S + S B^T = 2 D."""
    n = B.shape[0]
    Bm = [[Fr(float(v)) for v in r] for r in B]
    Dm = [[Fr(float(v)) for v in r] for r in D]
    A = [[Fr(0)] * (n * n) for _ in range(n * n)]
    rhs = [Fr(0)] * (n * n)
    for i in range(n):
        for j in range(n):
            r = i * n + j
            rhs[r] = 2 * Dm[i][j]
            for k in range(n):
                A[r][k * n + j] += Bm[i][k]
                A[r][i * n + k] += Bm[j][k]
    v = _solve(A, rhs)
    S = [[v[i * n + j] for j in range(n)] for i in range(n)]
    cols = [_solve(S, [Fr(int(i == col)) for i in range(n)]) for col in range(n)]
    Si = [[cols[col][r] for col in range(n)] for r in range(n)]
    mm = lambda P, Q: [[sum(P[i][k] * Q[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    DSi = mm(Dm, Si)
    M = [[Bm[i][j] - DSi[i][j] for j in range(n)] for i in range(n)]
    BSMt = mm(mm(Bm, S), [list(r) for r in zip(*M)])
    Dx = [[Dm[a][b] for b in X] for a in X]
    q = sum(_solve(Dx, [BSMt[a][jc] for a in X])[col] for col, jc in enumerate(X))
    return float(sum(M[i][i] for i in X)), float(q)


def check_system(s, stored):
    r = used_flow(s, details=True)
    lM, q, _ = j3.block_thermo(s)
    le, qe = exact_l_q(s.B, s.D, s.agent)
    ev = np.abs(np.linalg.eigvals(s.B))
    return dict(stored_l1=stored["l1"], stored_l_M=stored["l_M"], stored_q_X=stored["q_X"], l1=r["l1"], l_M=lM, q_X=q,
                exact_l=le, exact_q=qe, rel_err_l1=abs(r["l1"] - le) / abs(le), rel_err_l_M=abs(lM - le) / abs(le),
                rel_err_q=abs(q - qe) / abs(qe), cond_S=float(np.linalg.cond(s.S)), eig_ratio=float(ev.max() / ev.min()))


def rel_dev(r):
    return abs(r["l1"] - r["l_M"]) / max(abs(r["l_M"]), 1e-300)


def j3_part(out):
    rows = [r for f in sorted((out / "j3n").glob("*.json")) for r in json.loads(f.read_text())["result"]]
    ok = [r for r in rows if r["ok"]]
    dev = np.array([rel_dev(r) for r in ok])
    worst = [ok[i] for i in np.argsort(-dev)[:N_WORST]]
    nets = []
    for r in worst:
        net = j3.draw(r["k"])
        s, _, _ = j3.lna(net, j3.steady(net))
        nets.append(dict(k=r["k"], **check_system(s, r)))
        print("J3a", nets[-1], flush=True)
    sims = [x for f in sorted((out / "j3s").glob("*.json")) for x in json.loads(f.read_text())["result"]]
    so = [x for x in sims if x["ok"] and x["Omega"] >= j3.CHECK_SD_OMEGA]
    ratio = np.array([x["var_ln_sim"] / x["var_ln_lna"] for x in so])
    fin = ratio[np.isfinite(ratio)]
    return dict(J3a=dict(n=len(ok), n_dev_1e6=int((dev > 1e-6).sum()), n_dev_1e4=int((dev > 1e-4).sum()),
                         n_dev_1e2=int((dev > 1e-2).sum()), worst=nets),
                J3d=dict(n=len(so), n_nan=int((~np.isfinite(ratio)).sum()), median_without_nan=float(np.median(fin)),
                         q10_q90=[float(v) for v in np.quantile(fin, [0.1, 0.9])]))


def j4c_part(out):
    L = []
    for f in sorted((out / "j4c").glob("*.json")):
        for p, l in enumerate(json.loads(f.read_text())["result"]):
            L.append((int(f.stem.split("_")[1]) + p, l))
    recs = [(j, i, x) for j, l in L if l["ok"] for i, x in enumerate(l["records"])]
    dev = np.array([rel_dev(x) for _, _, x in recs])
    bad_lin = {j for (j, _, _), d in zip(recs, dev) if d > 1e-6}
    # the 8 worst final records with |l_M| > 1e-6 (the genome of a final record is in the output)
    fin = [(rel_dev(l["records"][-1]), j, l) for j, l in L if l["ok"] and abs(l["records"][-1]["l_M"]) > 1e-6]
    fin.sort(key=lambda t: -t[0])
    nets = []
    for _, j, l in fin[:N_WORST]:
        par, net0, g0, x0 = c.lineage_start(j)
        net = c.net_with(net0, np.array(l["g_final"]))
        s, _, _ = j3.lna(net, c.steady_from(net, x0))
        nets.append(dict(j=j, **check_system(s, l["records"][-1])))
        print("J4c-a", nets[-1], flush=True)
    ok = [l for _, l in L if l["ok"]]
    steps = np.array([l["sim_final"]["steps"] for l in ok])
    exit_f = np.array([l["sim_final"]["frac_exit_intact"] for l in ok])
    exit_0 = np.array([l["sim_start"]["frac_exit_intact"] for l in ok])
    voi = np.array([l["sim_final"]["voi_sim"] for l in ok])
    return dict(J4c_a=dict(n_records=len(recs), n_dev_1e6=int((dev > 1e-6).sum()), n_lineages_dev=len(bad_lin),
                           n_lineages=len(L), worst_final=nets),
                speed=dict(frac_final_steps_ge_0p9_cap=float(np.mean(steps >= 0.9 * c.SIM_CAP)),
                           frac_final_steps_ge_0p99_cap=float(np.mean(steps >= 0.99 * c.SIM_CAP))),
                band=dict(frac_final_no_exit=float(np.mean(exit_f == 0)), frac_start_no_exit=float(np.mean(exit_0 == 0)),
                          median_frac_exit_start=float(np.median(exit_0)), frac_final_voi_zero=float(np.mean(voi == 0))))


def main(out):
    from common import RES, save_json
    out = pathlib.Path(out)
    res = dict(j3=j3_part(out), j4c=j4c_part(out))
    save_json("e38_j_posthoc.json", res)
    (RES / "e38_j_posthoc.md").write_text("# E38: checks after the data of the niche J run (not pre-registered)\n\n```\n"
                                          + json.dumps(res, indent=1) + "\n```\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1])
