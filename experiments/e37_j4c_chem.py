"""Niche J, step J4c (docs/J.md): chemical reaction networks that evolve. This is the nonlinear version of J4. The
genome holds the rate constants of a J3 network (fixed reactions). The fitness comes from the linear noise
approximation (LNA) around the steady state, and the steady state moves nonlinearly with the genome. At the end, the
chemical Langevin simulation (nonlinear) checks the start network and the final network. Rules J4c-a to J4c-f and the
expectations are in docs/J.md (fixed before the cluster run).

Cluster job "j4c" (cluster/run_cluster.py): one task is a batch of lineages. The analysis on the home PC:

    python experiments/e37_j4c_chem.py cluster_out_j       # reads cluster_out_j/j4c
    python experiments/e37_j4c_chem.py --time              # the timing test

The model (docs/J.md, J4c).
- Lineage j takes the first J3 network k >= K0 + 50 j (the J3 draw, docs/J.md J3) that has a path from X_1 to X_n,
  at least one internal reaction, and a stable start state with at least N_MOL molecules of each species.
- The genes are ln kf and ln kb of all reactions except the push (the push is the environment, not the agent).
- The start genome is the drawn network with the sensor reaction slowed by exp(-SENSOR_START) in both directions, so
  the target reads the environment only weakly at the start (as in J4, where the start has no couplings).
- Fitness F = -ln(Var(x_T) / x_T*^2) - lam q_X. q_X is the heat rate of the LNA agent (docs/J.md, J3, block noise).
- Truncation selection with Gaussian mutations of sd MUT on every gene, as in J4. A genome with a gene outside
  [ln 1e-4, ln 1e4], no stable steady state, fewer than N_MOL molecules of a species, or (in the training environment)
  tau_E times the largest rate of B above SPEED has F = -inf.
"""
import pathlib
import sys
import time

import numpy as np
from scipy.linalg import solve_continuous_lyapunov
from scipy.optimize import root

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "semcontrols" / "src"))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from semcontrols.usedflow import used_flow  # noqa: E402
import e35_j3_crn as j3  # noqa: E402

SEED = 3800
K0 = 10_000_000                                  # J3 networks k >= K0 (J3 itself uses k < 1 000 000)
POP, GEN, KEEP, REC = 64, 500, 16, 10            # as in J4
MUT = 0.1
SENSOR_START = 5.0
N_MOL = 10.0
G_MAX = float(np.log(1e4))
SPEED = 2500.0                                   # the limit of tau_E times the largest rate of B (training)
SIM_CAP = 1_000_000                              # = T_MULT * SPEED / DT_FRAC, so each allowed genome can be simulated
N_LIN = 10_000                                   # lineages (docs/J.md, J4c sizes)
L_BATCH = 5
NEW_ENVS = [dict(tau=0.25), dict(tau=0.5), dict(tau=2.0), dict(tau=4.0), dict(push=0.5), dict(push=2.0)]


# --------------------------------------------------------------------------------------------- the network and the genes
def genes_of(net):
    return np.flatnonzero(np.array([kd != "push" for kd in net["kind"]]))


def net_with(net0, g, tau_mult=1.0, push_mult=1.0):
    gi = genes_of(net0)
    net = dict(net0)
    kf, kb = net0["kf"].copy(), net0["kb"].copy()
    kf[gi] = np.exp(g[:len(gi)]); kb[gi] = np.exp(g[len(gi):])
    pi = [i for i, kd in enumerate(net0["kind"]) if kd == "push"]
    kf[pi] *= push_mult; kb[pi] *= push_mult
    net.update(kf=kf, kb=kb, tau_E=net0["tau_E"] * tau_mult)
    return net


def steady_from(net, xg):
    """The steady state found by a root search from the guess xg (the parent's state). If it fails: the full search of
    J3 (an ODE run from the bath values, then a root search)."""
    x = None
    if xg is not None:
        try:
            r = root(lambda x: j3.drift(net, x), xg, jac=lambda x: j3.jac(net, x)[0], method="hybr", tol=1e-14)
            x = r.x
        except Exception:
            x = None
        if x is not None:
            ok = (np.all(np.isfinite(x)) and np.all(x > 1e-8)
                  and np.max(np.abs(j3.drift(net, x))) <= 1e-9 * (1 + np.max(np.abs(x)))
                  and np.max(np.linalg.eigvals(j3.jac(net, x)[0]).real) <= -1e-6)
            if not ok:
                x = None
    return j3.steady(net) if x is None else x


def lna_BD(net, x):
    """B and D of the LNA (the same as j3.lna, without the LinearSystem object)."""
    n = net["n"]
    J, dE = j3.jac(net, x)
    B = np.zeros((n + 1, n + 1)); D = np.zeros((n + 1, n + 1))
    B[0, 0] = D[0, 0] = 1.0 / net["tau_E"]
    B[1:, 1:] = -J
    B[1:, 0] = -dE * net["eps"]
    ap, am = j3.rates(net, x, 1.0)
    D[1:, 1:] = 0.5 * net["nu"].T @ np.diag(ap + am) @ net["nu"] / net["Omega"]
    return B, D


def fitness(net0, g, xg, lam, limit=True, **kw):
    """(F, x). F = -inf for a genome that is not allowed. limit: apply the speed limit (the training environment)."""
    if np.max(np.abs(g)) > G_MAX:
        return -np.inf, None
    net = net_with(net0, g, **kw)
    x = steady_from(net, xg)
    if x is None or np.min(net["Omega"] * x) < N_MOL:
        return -np.inf, None
    B, D = lna_BD(net, x)
    if limit and net0["tau_E"] * np.max(np.abs(np.linalg.eigvals(B))) > SPEED:
        return -np.inf, None
    S = solve_continuous_lyapunov(B, 2.0 * D)
    if not np.all(np.isfinite(S)) or np.min(np.linalg.eigvalsh(0.5 * (S + S.T))) <= 0:
        return -np.inf, None
    X = slice(1, None)
    M = B - D @ np.linalg.inv(S)
    q = float(np.trace(np.linalg.solve(D[X, X], (B @ S @ M.T)[X, X])))
    T = net["n"]
    return float(-np.log(S[T, T] / x[-1] ** 2) - lam * q), x


def record(net0, g, x, lam, gen):
    net = net_with(net0, g)
    s, ap, am = j3.lna(net, x)
    r = used_flow(s, details=True)
    lM, q, sig = j3.block_thermo(s)
    T = s.target[0]
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where((ap > 0) & (am > 0), (ap - am) * np.log(ap / am), 0.0)
    return dict(gen=gen, F=float(-np.log(s.S[T, T] / x[-1] ** 2) - lam * q), lnvar=float(np.log(s.S[T, T] / x[-1] ** 2)),
                q_X=q, sigma_X=sig, sigma_chem=float(net["Omega"] * terms.sum()), U=r["U"], l0=r["l0"], l1=r["l1"],
                l_M=lM, l_min=r["l_min_seen"], I_Xh=j3.mi_xh(s), min_mol=float(np.min(net["Omega"] * x)))


def lineage_start(j):
    """The network, the start genome and its steady state, and lam for lineage j."""
    rng = np.random.default_rng([SEED, j])
    lam = float(np.exp(rng.uniform(np.log(1e-3), np.log(1.0))))
    for t in range(50):
        k = K0 + 50 * j + t
        net0 = j3.draw(k)
        if net0["m"] < 1 or not j3.path_exists(net0):
            continue
        gi = genes_of(net0)
        g0 = np.r_[np.log(net0["kf"][gi]), np.log(net0["kb"][gi])]
        si = int(np.flatnonzero(np.array(net0["kind"])[gi] == "sensor")[0])
        g0[si] -= SENSOR_START; g0[len(gi) + si] -= SENSOR_START
        F0, x0 = fitness(net0, g0, None, lam)
        if np.isfinite(F0):
            return dict(j=j, k=k, lam=lam, n=net0["n"], m=net0["m"], push=net0["push"], Omega=net0["Omega"],
                        tau_E=net0["tau_E"], eps=net0["eps"], n_genes=len(g0), tries=t + 1), net0, g0, x0
    return dict(j=j, k=None, lam=lam, tries=50), None, None, None


def _sim(net0, g, x, band_ln, k, smoke, tag):
    net = net_with(net0, g)
    s, _, _ = j3.lna(net, x)
    rng = np.random.default_rng([SEED + 1, k, tag])
    return j3.simulate_net(net, x, s, rng, smoke=smoke, band_ln=band_ln, cap=SIM_CAP)


def evolve(j, smoke=False):
    par, net0, g0, x0 = lineage_start(j)
    if net0 is None:
        return dict(par=par, ok=False)
    lam = par["lam"]
    rng = np.random.default_rng([SEED + 2, j])
    gen_n = 10 if smoke else GEN
    pop = [g0.copy() for _ in range(POP)]
    xs = [x0.copy() for _ in range(POP)]
    fit = np.full(POP, fitness(net0, g0, x0, lam)[0])
    recs = [record(net0, g0, x0, lam, 0)]
    for gen in range(1, gen_n + 1):
        order = np.argsort(-fit)[:KEEP]
        kids, kx = [pop[order[0]].copy()], [xs[order[0]]]          # the best one stays (elitism)
        while len(kids) < POP:
            i = order[int(rng.integers(0, KEEP))]
            kids.append(pop[i] + MUT * rng.normal(size=pop[i].size)); kx.append(xs[i])
        new_fit, new_x = [fit[order[0]]], [kx[0]]
        for g, xg in zip(kids[1:], kx[1:]):
            F, x = fitness(net0, g, xg, lam)
            new_fit.append(F); new_x.append(x if x is not None else xg)
        pop, xs, fit = kids, new_x, np.array(new_fit)
        if gen % REC == 0 or gen == gen_n:
            b = int(np.argmax(fit))
            recs.append(record(net0, pop[b], xs[b], lam, gen))
    b = int(np.argmax(fit))
    best, xb = pop[b], xs[b]
    new = []
    for e in NEW_ENVS:
        kw = dict(tau_mult=e.get("tau", 1.0), push_mult=e.get("push", 1.0))
        new.append(dict(env=e, F_final=fitness(net0, best, xb, lam, limit=False, **kw)[0],
                        F_start=fitness(net0, g0, x0, lam, limit=False, **kw)[0]))
    # the nonlinear check: the simulation of the start network and of the final network, with the same band in ln
    # units (BAND times the LNA sd of the start network)
    s0, _, _ = j3.lna(net_with(net0, g0), x0)
    T = s0.target[0]
    band = j3.BAND * float(np.sqrt(s0.S[T, T]) / x0[-1])
    sim_start = _sim(net0, g0, x0, band, par["k"], smoke, 0)
    sim_final = _sim(net0, best, xb, band, par["k"], smoke, 1)
    return dict(par=par, ok=True, records=recs, new_envs=new, sim_start=sim_start, sim_final=sim_final,
                g_start=[float(v) for v in g0], g_final=[float(v) for v in best])


# --------------------------------------------------------------------------------------------- cluster interface
def tasks(smoke=False):
    n = 2 * L_BATCH if smoke else N_LIN
    return [dict(job="j4c", name=f"j4c_{a:05d}", first=a, count=(1 if smoke else L_BATCH), smoke=smoke,
                 cost=(20.0 if smoke else 200.0) * (1 if smoke else L_BATCH)) for a in range(0, n, L_BATCH)]


def run_task(t):
    return [evolve(j, smoke=t.get("smoke", False)) for j in range(t["first"], t["first"] + t["count"])]


def timing(n=4):
    j3.simulate_network(0, smoke=True)                                # numba compile
    out = []
    for j in range(n):
        t0 = time.time(); r = evolve(j); t1 = time.time()
        out.append(r)
        print(f"j4c lineage {j}: {t1 - t0:.1f} s, ok {r['ok']}, genes {r['par'].get('n_genes')}, "
              f"sim {r.get('sim_start', {}).get('seconds', 0):.1f} + {r.get('sim_final', {}).get('seconds', 0):.1f} s")
    return out


# --------------------------------------------------------------------------------------------- analysis (home PC)
def analyze(out_dir):
    import json
    from scipy.stats import spearmanr
    from e36_j4_evolve import _boot, _partial_spearman, g50
    out_dir = pathlib.Path(out_dir)
    A = [r for f in sorted((out_dir / "j4c").glob("*.json")) for r in json.loads(f.read_text())["result"]]
    L = [l for l in A if l["ok"]]
    v, res = {}, dict(n_lineages=len(A), n_ok=len(L))
    fin = lambda l: l["records"][-1]
    st = lambda l: l["records"][0]
    # J4c-a: checks
    recs = [x for l in L for x in l["records"]]
    d_l = max(abs(x["l1"] - x["l_M"]) / max(abs(x["l_M"]), 1e-300) for x in recs)
    lmin = min(x["l_min"] for x in recs)
    marg = min(x["q_X"] - x["l0"] - x["U"] for x in recs)
    res["J4c-a"] = dict(n_records=len(recs), max_rel_dev_l=d_l, min_l=lmin, min_margin=marg)
    v["J4c-a"] = "pass" if (d_l <= 1e-6 and lmin >= -1e-9 and marg >= -1e-9) else "fail"
    # J4c-b: does U rise before F?
    both, dlt = 0, []
    for l in L:
        gens = np.array([x["gen"] for x in l["records"]]); F = [x["F"] for x in l["records"]]
        U = [x["U"] for x in l["records"]]
        if F[-1] - F[0] > 0.1 and U[-1] - U[0] > 1e-3:
            both += 1
            dlt.append(g50(gens, U) - g50(gens, F))
    dlt = np.array(dlt)
    res["J4c-b"] = dict(n_both_rise=both, frac_U_rises=float(np.mean([fin(l)["U"] - st(l)["U"] > 1e-3 for l in L])),
                        median_delta=_boot(lambda i: np.median(dlt[i]), len(dlt)) if len(dlt) else None,
                        frac_U_first=float(np.mean(dlt < 0)) if len(dlt) else None,
                        frac_same=float(np.mean(dlt == 0)) if len(dlt) else None)
    if len(dlt):
        ci = res["J4c-b"]["median_delta"]["ci"]
        v["J4c-b"] = "U before F" if ci[1] < 0 else ("U after F" if ci[0] > 0 else "same time")
    # J4c-c: does U_C predict the fitness in new environments?
    ok = [l for l in L if all(np.isfinite(e["F_final"]) and np.isfinite(e["F_start"]) for e in l["new_envs"])]
    y = np.array([np.mean([e["F_final"] - e["F_start"] for e in l["new_envs"]]) for l in ok])
    c = np.array([fin(l)["F"] - st(l)["F"] for l in ok])
    U = np.array([fin(l)["U"] for l in ok]); dl = np.array([fin(l)["l1"] - fin(l)["l0"] for l in ok])
    I = np.array([fin(l)["I_Xh"] for l in ok])
    res["J4c-c"] = dict(n=len(ok), rho_U=float(spearmanr(U, y)[0]), rho_train=float(spearmanr(c, y)[0]),
                        partial_U=_boot(lambda i: _partial_spearman(U[i], y[i], c[i]), len(ok)),
                        partial_dl=_boot(lambda i: _partial_spearman(dl[i], y[i], c[i]), len(ok)),
                        partial_I=_boot(lambda i: _partial_spearman(I[i], y[i], c[i]), len(ok)))
    v["J4c-c"] = "yes" if res["J4c-c"]["partial_U"]["ci"][0] > 0 else "no"
    # J4c-d: the heat price
    lam = np.array([l["par"]["lam"] for l in L]); Uf = np.array([fin(l)["U"] for l in L])
    pos = [l for l in L if fin(l)["U"] > 1e-9]
    q3 = lambda x: [float(np.median(x)), float(np.quantile(x, 0.1)), float(np.quantile(x, 0.9))] if len(x) else None
    res["J4c-d"] = dict(rho_lam_U=_boot(lambda i: spearmanr(lam[i], Uf[i])[0], len(L)),
                        frac_U_pos=float(np.mean(Uf > 1e-9)),
                        U_over_qX=q3([fin(l)["U"] / fin(l)["q_X"] for l in pos]),
                        U_over_sigma_chem=q3([fin(l)["U"] / fin(l)["sigma_chem"] for l in pos if fin(l)["sigma_chem"] > 0]))
    # J4c-e and J4c-f: the simulation (nonlinear)
    S = [l for l in L if l["sim_start"]["ok"] and l["sim_final"]["ok"]]
    res["n_sim_both"] = len(S)
    res["n_sim_too_stiff"] = sum(1 for l in L if not (l["sim_start"]["ok"] and l["sim_final"]["ok"]))
    gF = np.array([fin(l)["F"] - st(l)["F"] for l in S])
    gS = np.array([np.log(l["sim_final"]["rmst_intact"] / l["sim_start"]["rmst_intact"]) for l in S])
    res["J4c-e"] = dict(n=len(S), rho=_boot(lambda i: spearmanr(gF[i], gS[i])[0], len(S)),
                        frac_sim_gain_pos=float(np.mean(gS > 0)) if len(S) else None)
    v["J4c-e"] = "agree" if len(S) and res["J4c-e"]["rho"]["ci"][0] > 0 else "no agreement"
    Us = np.array([fin(l)["U"] for l in S]); vs = np.array([l["sim_final"]["voi_sim"] for l in S])
    Is = np.array([fin(l)["I_Xh"] for l in S]); dls = np.array([fin(l)["l1"] - fin(l)["l0"] for l in S])
    res["J4c-f"] = dict(n=len(S), rho_U=_boot(lambda i: spearmanr(Us[i], vs[i])[0], len(S)),
                        rho_I=_boot(lambda i: spearmanr(Is[i], vs[i])[0], len(S)),
                        rho_dl=_boot(lambda i: spearmanr(dls[i], vs[i])[0], len(S)))
    v["J4c-f"] = "yes" if len(S) and res["J4c-f"]["rho_U"]["ci"][0] > 0 else "no"
    return v, res


def main_analysis(out_dir, name="e37_j4c_chem"):
    import json
    from common import RES, save_json
    v, res = analyze(out_dir)
    save_json(name + ".json", dict(verdicts=v, results=res))
    lines = ["# E37: chemical networks that evolve (docs/J.md, J4c)", "", "| Rule | Verdict |", "|---|---|"]
    lines += [f"| {k} | {x} |" for k, x in v.items()] + ["", "```", json.dumps(res, indent=1, default=float), "```"]
    (RES / (name + ".md")).write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines[:4 + len(v)]))


if __name__ == "__main__":
    if "--time" in sys.argv:
        timing()
    elif len(sys.argv) > 1:
        main_analysis(sys.argv[1], "e37_j4c_chem" + ("_smoke" if "smoke" in sys.argv[1] else ""))
