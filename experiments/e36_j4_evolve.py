"""Niche J, step J4 (docs/J.md): linear agents that evolve in a fluctuating environment. Does the used flow U_C rise
before the fitness, and does it predict the fitness in new environments? Rules J4a-J4f and the expectations are in
docs/J.md (fixed before the cluster run).

Cluster job "j4" (cluster/run_cluster.py): one task is a batch of lineages. The analysis on the home PC:

    python experiments/e36_j4_evolve.py cluster_out_j       # reads cluster_out_j/j4
    python experiments/e36_j4_evolve.py --time              # the timing test

The model (docs/J.md, J4). z = (h, s, m, T): the environment h (OU, Var 1, time tau_E), a sensor s that follows h with
its own noise, a memory m and a target T. The environment pushes T (B_Th = -push). The genome holds the rates k_s, k_m,
k_T and the couplings c_ms (s -> m), c_Tm (m -> T), c_Ts (s -> T). Fitness F = -ln Var(T) - lam q_X, with q_X the heat
rate of the agent (docs/H.md, H1). Truncation selection with Gaussian mutations. The start has no couplings, so T does
not read the sensor and U_C = 0.
"""
import pathlib
import sys
import time

import numpy as np
from scipy.linalg import solve_continuous_lyapunov

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "semcontrols" / "src"))
from semcontrols.linear import LinearSystem  # noqa: E402
from semcontrols.usedflow import used_flow  # noqa: E402

SEED = 3700
POP, GEN, KEEP, REC = 64, 500, 16, 10            # population, generations, parents kept, record every REC generations
MUT = 0.1
N_LIN = 20_000                                   # lineages (docs/J.md, J4 sizes)
L_BATCH = 10
NEW_ENVS = [dict(tau=0.25), dict(tau=0.5), dict(tau=2.0), dict(tau=4.0), dict(push=0.5), dict(push=2.0)]
D_M, D_T = 0.01, 0.05


def lineage_params(j):
    rng = np.random.default_rng([SEED, j])
    lu = lambda lo, hi: float(np.exp(rng.uniform(np.log(lo), np.log(hi))))
    return dict(j=j, tau_E=lu(1, 20), lam=lu(1e-3, 1.0), sigma_s=lu(0.1, 1.0))


def system(g, par, tau_mult=1.0, push_mult=1.0):
    """g = (log k_s, log k_m, log k_T, c_ms, c_Tm, c_Ts). Order (h, s, m, T)."""
    ks, km, kT = np.exp(g[:3]); cms, cTm, cTs = g[3:]
    tau = par["tau_E"] * tau_mult
    B = np.zeros((4, 4)); d = np.zeros(4)
    B[0, 0] = d[0] = 1.0 / tau
    B[1, 1] = ks; B[1, 0] = -ks; d[1] = par["sigma_s"] ** 2 * ks
    B[2, 2] = km; B[2, 1] = -cms; d[2] = D_M
    B[3, 3] = kT; B[3, 2] = -cTm; B[3, 1] = -cTs; B[3, 0] = -1.0 * push_mult; d[3] = D_T
    return B, np.diag(d)


def fitness(g, par, **kw):
    B, D = system(g, par, **kw)
    if np.max(np.abs(g[:3])) > 6 or np.max(np.abs(g[3:])) > 50:
        return -np.inf, None
    if np.linalg.eigvals(B).real.min() <= 1e-6:
        return -np.inf, None
    S = solve_continuous_lyapunov(B, 2.0 * D)
    if not np.all(np.isfinite(S)) or S[3, 3] <= 0:
        return -np.inf, None
    Dd = np.diag(D); M = B - D @ np.linalg.inv(S)
    q = float((np.diag(B @ S @ M.T) / Dd)[1:].sum())
    return float(-np.log(S[3, 3]) - par["lam"] * q), (B, D, S, q)


def record(g, par, gen):
    F, aux = fitness(g, par)
    B, D, S, q = aux
    s = LinearSystem(name="j4", B=B, D=D, agent=[1, 2, 3], env=[0], target=[3], uses_information=True, S=S)
    r = used_flow(s, details=True)
    X = [1, 2, 3]; Sx = S[np.ix_(X, X)]; c = S[X, 0]
    I = float(0.5 * (np.linalg.slogdet(Sx)[1] - np.linalg.slogdet(Sx - np.outer(c, c) / S[0, 0])[1]))
    M = B - D @ np.linalg.inv(S)
    return dict(gen=gen, F=F, lnvarT=float(np.log(S[3, 3])), q_X=q, U=r["U"], l0=r["l0"], l1=r["l1"],
                l_M=float(np.trace(M[np.ix_(X, X)])), l_min=r["l_min_seen"], I_Xh=I, g=[float(v) for v in g])


def evolve(j, smoke=False):
    par = lineage_params(j)
    rng = np.random.default_rng([SEED + 1, j])
    gen_n = 20 if smoke else GEN
    g0 = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    pop = [g0.copy() for _ in range(POP)]
    fit = np.array([fitness(g, par)[0] for g in pop])
    recs = [record(g0, par, 0)]
    for gen in range(1, gen_n + 1):
        order = np.argsort(-fit)[:KEEP]
        parents = [pop[i] for i in order]
        kids = [parents[0].copy()]                                   # the best one stays (elitism)
        while len(kids) < POP:
            p = parents[int(rng.integers(0, KEEP))]
            kids.append(p + MUT * rng.normal(size=p.size))
        pop = kids
        fit = np.array([fitness(g, par)[0] for g in pop])
        if gen % REC == 0 or gen == gen_n:
            recs.append(record(pop[int(np.argmax(fit))], par, gen))
    best = pop[int(np.argmax(fit))]
    new = []
    for e in NEW_ENVS:
        kw = dict(tau_mult=e.get("tau", 1.0), push_mult=e.get("push", 1.0))
        new.append(dict(env=e, F_final=fitness(best, par, **kw)[0], F_start=fitness(g0, par, **kw)[0]))
    return dict(par=par, records=recs, new_envs=new)


def tasks(smoke=False):
    n = 2 * L_BATCH if smoke else N_LIN
    return [dict(job="j4", name=f"j4_{a:05d}", first=a, count=(2 if smoke else L_BATCH), smoke=smoke,
                 cost=(3.0 if smoke else 30.0) * (2 if smoke else L_BATCH)) for a in range(0, n, L_BATCH)]


def run_task(t):
    return [evolve(j, smoke=t.get("smoke", False)) for j in range(t["first"], t["first"] + t["count"])]


def timing():
    t0 = time.time(); out = [evolve(j) for j in range(4)]; t1 = time.time()
    print(f"j4: {(t1 - t0) / 4:.1f} s per lineage")
    return out


# --------------------------------------------------------------------------------------------- analysis (home PC)
def _partial_spearman(a, y, c):
    """Spearman correlation of a and y after the removal of the ranks of c (linear, on ranks)."""
    from scipy.stats import rankdata
    ra, ry, rc = rankdata(a), rankdata(y), rankdata(c)
    X = np.c_[np.ones_like(rc), rc]
    ea = ra - X @ np.linalg.lstsq(X, ra, rcond=None)[0]
    ey = ry - X @ np.linalg.lstsq(X, ry, rcond=None)[0]
    return float(np.corrcoef(ea, ey)[0, 1])


def _boot(fn, n, n_boot=2000, seed=0):
    rng = np.random.default_rng(seed)
    pt = fn(np.arange(n))
    bs = [fn(rng.integers(0, n, n)) for _ in range(n_boot)]
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return dict(value=float(pt), ci=[float(lo), float(hi)])


def g50(gens, y):
    """The first recorded generation where y has made half of its total change."""
    y = np.asarray(y); tot = y[-1] - y[0]
    prog = (y - y[0]) / tot
    return float(gens[int(np.argmax(prog >= 0.5))])


def analyze(out_dir):
    import json
    from scipy.stats import spearmanr
    out_dir = pathlib.Path(out_dir)
    L = [r for f in sorted((out_dir / "j4").glob("*.json")) for r in json.loads(f.read_text())["result"]]
    v, res = {}, dict(n_lineages=len(L))
    recs = [x for l in L for x in l["records"]]
    d_l = max(abs(x["l1"] - x["l_M"]) / max(abs(x["l_M"]), 1e-300) for x in recs)
    lmin = min(x["l_min"] for x in recs)
    marg = min(x["q_X"] - x["l0"] - x["U"] for x in recs)
    res["J4a"] = dict(n_records=len(recs), max_rel_dev_l=d_l, min_l=lmin, min_margin=marg)
    v["J4a"] = "pass" if (d_l <= 1e-6 and lmin >= -1e-9 and marg >= -1e-9) else "fail"
    # J4b: does U rise before F?
    both, dlt = 0, []
    for l in L:
        gens = np.array([x["gen"] for x in l["records"]]); F = [x["F"] for x in l["records"]]
        U = [x["U"] for x in l["records"]]
        if F[-1] - F[0] > 0.1 and U[-1] - U[0] > 1e-3:
            both += 1
            dlt.append(g50(gens, U) - g50(gens, F))
    dlt = np.array(dlt)
    res["J4b"] = dict(n_both_rise=both, frac_U_rises=float(np.mean([l["records"][-1]["U"] - l["records"][0]["U"] > 1e-3
                                                                   for l in L])),
                      median_delta=_boot(lambda i: np.median(dlt[i]), len(dlt)) if len(dlt) else None,
                      frac_U_first=float(np.mean(dlt < 0)) if len(dlt) else None,
                      frac_same=float(np.mean(dlt == 0)) if len(dlt) else None)
    if len(dlt):
        ci = res["J4b"]["median_delta"]["ci"]
        v["J4b"] = "U before F" if ci[1] < 0 else ("U after F" if ci[0] > 0 else "same time")
    # J4c: does U_C predict the fitness in new environments?
    ok = [l for l in L if all(np.isfinite(e["F_final"]) and np.isfinite(e["F_start"]) for e in l["new_envs"])]
    y = np.array([np.mean([e["F_final"] - e["F_start"] for e in l["new_envs"]]) for l in ok])
    fin = lambda l: l["records"][-1]
    c = np.array([fin(l)["F"] - l["records"][0]["F"] for l in ok])
    U = np.array([fin(l)["U"] for l in ok]); dl = np.array([fin(l)["l1"] - fin(l)["l0"] for l in ok])
    I = np.array([fin(l)["I_Xh"] for l in ok])
    res["J4c"] = dict(n=len(ok), rho_U=float(spearmanr(U, y)[0]), rho_train=float(spearmanr(c, y)[0]),
                      partial_U=_boot(lambda i: _partial_spearman(U[i], y[i], c[i]), len(ok)),
                      partial_dl=_boot(lambda i: _partial_spearman(dl[i], y[i], c[i]), len(ok)),
                      partial_I=_boot(lambda i: _partial_spearman(I[i], y[i], c[i]), len(ok)))
    v["J4c"] = "yes" if res["J4c"]["partial_U"]["ci"][0] > 0 else "no"
    # J4d: the heat price and the final U
    lam = np.array([l["par"]["lam"] for l in L]); Uf = np.array([fin(l)["U"] for l in L])
    pos = [fin(l)["U"] / fin(l)["q_X"] for l in L if fin(l)["U"] > 1e-9]
    res["J4d"] = dict(rho_lam_U=_boot(lambda i: spearmanr(lam[i], Uf[i])[0], len(L)),
                      frac_U_pos=float(np.mean(Uf > 1e-9)),
                      U_over_qX=[float(np.median(pos)), float(np.quantile(pos, 0.1)), float(np.quantile(pos, 0.9))]
                      if pos else None)
    return v, res


def main_analysis(out_dir, name="e36_j4_evolve"):
    import json
    sys.path.insert(0, str(pathlib.Path(__file__).parent))
    from common import RES, save_json
    v, res = analyze(out_dir)
    save_json(name + ".json", dict(verdicts=v, results=res))
    lines = ["# E36: agents that evolve (docs/J.md, J4)", "", "| Rule | Verdict |", "|---|---|"]
    lines += [f"| {k} | {x} |" for k, x in v.items()] + ["", "```", json.dumps(res, indent=1, default=float), "```"]
    (RES / (name + ".md")).write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines[:4 + len(v)]))


if __name__ == "__main__":
    if "--time" in sys.argv:
        timing()
    elif len(sys.argv) > 1:
        main_analysis(sys.argv[1], "e36_j4_evolve" + ("_smoke" if "smoke" in sys.argv[1] else ""))
