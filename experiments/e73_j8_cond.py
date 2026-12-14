"""J8 (docs/J8.md): the condition number of S on all J3 networks, and q_X, l, U_C again in a scaled frame.

The referee: q_X can be wrong by 15 % (the worst J3 network, cond(S) = 8e13, docs/J.md, E38). q_X, l = tr(M_XX) and
sigma_X do not change under a diagonal change of coordinates x -> L x. With L = diag(1/sqrt(S_ii)) the covariance
becomes a correlation matrix, which is much better conditioned. So the scaled values are a more precise computation of
the same quantities. U_C is computed in both frames where cond(S) > COND_U. q_X is also computed in exact fractions
where cond(S) > COND_EXACT.

    python cluster/run_cluster.py --jobs j8 --out cluster_out_j13    # on the cluster (job j8, 2000 tasks)
    python experiments/e73_j8_cond.py --invariance                   # J8-a, on the home PC
    python experiments/e73_j8_cond.py --analyze cluster_out_j13      # on the home PC, after the run
"""
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "src"), str(HERE.parent / "semcontrols" / "src")]
import e35_j3_crn as j3  # noqa: E402
from semcontrols.linear import LinearSystem  # noqa: E402
from semcontrols.usedflow import used_flow  # noqa: E402

ROOT = HERE.parent
N_NET, N_BATCH = j3.N_NET, j3.N_BATCH
COND_U = 1e6
COND_EXACT = 1e10
N_EXACT_MAX = 8                      # exact fractions only for systems with at most this many variables


def scaled(s):
    L = 1.0 / np.sqrt(np.diag(s.S))
    return LinearSystem(name=s.name + " scaled", B=(L[:, None] * s.B) / L[None, :], D=L[:, None] * s.D * L[None, :],
                        agent=s.agent, env=s.env, target=s.target, uses_information=False)


def analyze_network(k, force_u=False):
    net = j3.draw(k)
    x = j3.steady(net)
    if x is None:
        return dict(k=k, ok=False)
    s, _, _ = j3.lna(net, x)
    if np.min(np.linalg.eigvalsh(s.S)) <= 0:
        return dict(k=k, ok=False)
    s2 = scaled(s)
    c1, c2 = float(np.linalg.cond(s.S)), float(np.linalg.cond(s2.S))
    l, q, sig = j3.block_thermo(s)
    l2, q2, sig2 = j3.block_thermo(s2)
    row = dict(k=k, ok=True, n_var=int(s.B.shape[0]), cond_S=c1, cond_S_scaled=c2, l_M=l, q_X=q, sigma_X=sig,
               l_M_s=l2, q_X_s=q2, sigma_X_s=sig2)
    if c1 > COND_U or force_u:
        r1, r2 = used_flow(s, details=True), used_flow(s2, details=True)
        row.update(U=r1["U"], l0=r1["l0"], l1=r1["l1"], U_s=r2["U"], l0_s=r2["l0"], l1_s=r2["l1"],
                   l_min_s=r2["l_min_seen"], p_s=r2["p"], theta_s=r2["theta"])
    if c1 > COND_EXACT and s.B.shape[0] <= N_EXACT_MAX:
        import e38_j_posthoc as e38
        t0 = time.time()
        le, qe = e38.exact_l_q(s.B, s.D, s.agent)
        row.update(l_exact=le, q_exact=qe, exact_seconds=time.time() - t0)
    return row


def tasks(smoke=False):
    n = 2 * 20 if smoke else N_NET
    step = 20 if smoke else N_BATCH
    return [dict(job="j8", name=f"j8_{a:07d}", first=a, count=step, smoke=smoke, cost=0.05 * step)
            for a in range(0, n, step)]


def run_task(t):
    return [analyze_network(k) for k in range(t["first"], t["first"] + t["count"])]


# --------------------------------------------------------------------------------------------- analysis (home PC)
def _rows(d):
    return {r["k"]: (f, r) for f in sorted(d.glob("*.json")) for r in json.loads(f.read_text())["result"]}


def analyze(run_dir, base_dir=ROOT / "cluster_out_j", base="j3n_tolfix"):
    """run_dir holds j8/ (the cluster output). base_dir holds the J3 outputs (j3n_tolfix/, j3s/)."""
    out_dir = pathlib.Path(base_dir)
    j8 = [r for f in sorted((pathlib.Path(run_dir) / "j8").glob("*.json")) for r in json.loads(f.read_text())["result"]]
    ok = [r for r in j8 if r["ok"]]
    res, v = {}, {}
    # J8-a: invariance on well-conditioned networks (the forced sample, see check_invariance)
    inv = json.loads((ROOT / "results" / "e73_j8_invariance.json").read_text())
    res["J8a"] = inv
    v["J8a"] = inv["verdict"]
    # J8-1: the condition numbers
    c = np.array([r["cond_S"] for r in ok]); cs = np.array([r["cond_S_scaled"] for r in ok])
    qs = lambda a: {p: float(np.quantile(a, p)) for p in (0.5, 0.9, 0.99, 0.999, 1.0)}
    res["J8_1"] = dict(n=len(ok), cond_S=qs(c), cond_S_scaled=qs(cs),
                       frac_above={f"{t:.0e}": float((c > t).mean()) for t in (1e6, 1e8, 1e10, 1e12)},
                       frac_above_scaled={f"{t:.0e}": float((cs > t).mean()) for t in (1e6, 1e8, 1e10, 1e12)})
    # J8-2: q_X against the exact value
    ex = [r for r in ok if "q_exact" in r]
    rel = lambda a, b: abs(a - b) / max(abs(b), 1e-300)
    e_st = np.array([rel(r["q_X"], r["q_exact"]) for r in ex]); e_sc = np.array([rel(r["q_X_s"], r["q_exact"]) for r in ex])
    res["J8_2"] = dict(n_exact=len(ex), n_cond_above=int((c > COND_EXACT).sum()),
                       stored_frame=dict(frac_above_1pct=float((e_st > 0.01).mean()) if ex else None,
                                         max=float(e_st.max()) if ex else None),
                       scaled_frame=dict(frac_above_1pct=float((e_sc > 0.01).mean()) if ex else None,
                                         max=float(e_sc.max()) if ex else None))
    v["J8_2"] = ("scaled frame exact" if ex and e_sc.max() <= 1e-6 else "scaled frame not exact") if ex else "no network"
    # all networks: the change of q_X between the two frames
    dq = np.array([rel(r["q_X"], r["q_X_s"]) for r in ok])
    res["J8_2"]["all_networks_rel_change_q"] = dict(frac_above_1pct=float((dq > 0.01).mean()), max=float(dq.max()))
    # J8-3: the J3 analysis again with the scaled values
    base_rows = _rows(out_dir / base)
    new_dir = out_dir / "j3n_j8"
    new_dir.mkdir(exist_ok=True)
    by8 = {r["k"]: r for r in ok}
    files = {}
    for k, (f, r) in base_rows.items():
        r = dict(r)
        if r.get("ok") and k in by8:
            a = by8[k]
            r.update(q_X=a["q_X_s"], l_M=a["l_M_s"], sigma_X=a["sigma_X_s"])
            if "U_s" in a:
                r.update(U=a["U_s"], l0=a["l0_s"], l1=a["l1_s"], l_min=a["l_min_s"])
        files.setdefault(f.name, []).append(r)
    for name, rows in files.items():
        (new_dir / name).write_text(json.dumps(dict(result=rows)))
    v0, r0 = j3.analyze(out_dir, j3n=base)
    v1, r1 = j3.analyze(out_dir, j3n="j3n_j8")
    rho0, rho1 = r0["J3h"]["U"], r1["J3h"]["U"]
    res["J8_3"] = dict(verdicts_base=v0, verdicts_j8=v1, J3h_base=rho0, J3h_j8=rho1, J3c_base=r0["J3c"], J3c_j8=r1["J3c"],
                       J3g_base=r0["J3g"], J3g_j8=r1["J3g"], J3f_base=r0["J3f"]["trend"], J3f_j8=r1["J3f"]["trend"])
    drho = abs(rho1["rho"] - rho0["rho"]) if "rho" in rho0 else None
    same = all(v0[k] == v1[k] for k in v0 if k not in ("J3a",))
    v["J8_3"] = "unchanged" if (same and drho is not None and drho <= 0.01) else "changed"
    res["J8_3"]["abs_change_rho_J3h"] = drho
    out = dict(verdicts=v, results=res)
    (ROOT / "results" / "e73_j8_cond.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(v, indent=1))
    return out


def check_invariance(n=200, seed=8):
    """J8-a: on n random J3 networks with cond(S) < 1e4, U_C, q_X and l1 in the two frames. Runs on the home PC."""
    rng = np.random.default_rng(seed)
    rows, tried = [], 0
    while len(rows) < n and tried < 50 * n:
        k = int(rng.integers(0, N_NET)); tried += 1
        r = analyze_network(k, force_u=True)
        if r["ok"] and r["cond_S"] < 1e4:
            rows.append(r)
    rel = lambda a, b, scale: abs(a - b) / max(abs(scale), 1e-300)
    dq = max(rel(r["q_X"], r["q_X_s"], r["q_X"]) for r in rows)
    dl = max(rel(r["l1"], r["l1_s"], r["l1"]) for r in rows)
    dU = max(rel(r["U"], r["U_s"], r["q_X"]) for r in rows)        # U_C relative to the heat scale q_X
    verdict = "pass" if max(dq, dl, dU) <= 1e-8 else "fail"
    out = dict(n=len(rows), max_rel_q=dq, max_rel_l1=dl, max_U_over_qX=dU, verdict=verdict)
    (ROOT / "results" / "e73_j8_invariance.json").write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    if "--analyze" in sys.argv:
        analyze(sys.argv[sys.argv.index("--analyze") + 1])
    elif "--invariance" in sys.argv:
        print(check_invariance())
