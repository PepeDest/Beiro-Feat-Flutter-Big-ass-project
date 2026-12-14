"""J13 (docs/J13.md): a new design for J4c (chemical networks that evolve). Two arms.

Arm A (job j13a): the start and final genomes of the J4c run (cluster_out_j/j4c, exported to
cluster/data/j4c_genomes.json) are simulated again with a band that each network sets for itself: BAND times the sd of
ln x_n of the same network with the sensor fully scrambled (LNA). So the band is wide enough for the scrambled network
to leave it, and VoI_sim of the final network can differ from 0.
Arm B (job j13b): evolution again with a speed limit 10 times higher (25 000), for 2000 lineages, with the LNA fitness
in the 6 new environments, and no simulation.

    python experiments/e74_j13_chem.py --export cluster_out_j       # once, on the home PC: writes the genome file
    python cluster/run_cluster.py --jobs j13a,j13b --out cluster_out_j13
    python experiments/e74_j13_chem.py --analyze cluster_out_j13     # on the home PC, after the run
"""
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "src"), str(HERE.parent / "semcontrols" / "src")]
import e35_j3_crn as j3  # noqa: E402
import e37_j4c_chem as c  # noqa: E402
from semcontrols.usedflow import used_flow  # noqa: E402

ROOT = HERE.parent
GENOMES = ROOT / "cluster" / "data" / "j4c_genomes.json"
SPEED_B = 25_000.0
N_LIN_B = 2000
L_BATCH_A, L_BATCH_B = 5, 5
SEED_A = 13000


def export(out_dir):
    rows = []
    for f in sorted(pathlib.Path(out_dir, "j4c").glob("*.json")):
        for r in json.loads(f.read_text())["result"]:
            if r.get("ok"):
                rows.append(dict(j=r["par"]["j"], k=r["par"]["k"], lam=r["par"]["lam"], g_start=r["g_start"],
                                 g_final=r["g_final"], F_final=r["records"][-1]["F"], U_final=r["records"][-1]["U"]))
    rows.sort(key=lambda r: r["j"])
    GENOMES.parent.mkdir(parents=True, exist_ok=True)
    GENOMES.write_text(json.dumps(rows))
    print(f"wrote {GENOMES} with {len(rows)} lineages")


def _net_state(net0, g, lam):
    """The steady state of genome g from the default start (no parent state), its fitness (training limit) and its
    LNA system."""
    F, x = c.fitness(net0, np.asarray(g), None, lam)
    if x is None:
        return F, None, None
    s, _, _ = j3.lna(c.net_with(net0, np.asarray(g)), x)
    return F, x, s


def sim_own_band(net0, g, x, s, k, tag, smoke):
    T = s.target[0]
    sd_scr = float(np.sqrt(j3._varT_scrambled(s)) / x[-1])
    rng = np.random.default_rng([SEED_A, k, tag])
    out = j3.simulate_net(c.net_with(net0, np.asarray(g)), x, s, rng, smoke=smoke, band_ln=j3.BAND * sd_scr,
                          cap=c.SIM_CAP)
    out.update(sd_scr=sd_scr, sd_intact=float(np.sqrt(s.S[T, T]) / x[-1]))
    return out


def lineage_a(row, smoke=False):
    net0 = j3.draw(row["k"])
    res = dict(j=row["j"], k=row["k"], lam=row["lam"])
    for tag, key in ((0, "g_start"), (1, "g_final")):
        F, x, s = _net_state(net0, row[key], row["lam"])
        name = "start" if tag == 0 else "final"
        if x is None:
            res[name] = dict(ok=False)
            continue
        r = used_flow(s, details=True)
        d = dict(ok=True, F=F, U=r["U"], l0=r["l0"], l1=r["l1"], I_Xh=j3.mi_xh(s))
        d["sim"] = sim_own_band(net0, row[key], x, s, row["k"], tag, smoke)
        res[name] = d
    res["F_final_stored"] = row["F_final"]
    return res


def evolve_b(j, smoke=False):
    """The evolution of J4c with the speed limit SPEED_B, without the simulation at the end."""
    c.SPEED = SPEED_B
    par, net0, g0, x0 = c.lineage_start(j)
    if net0 is None:
        return dict(par=par, ok=False)
    lam = par["lam"]
    rng = np.random.default_rng([c.SEED + 2, j])
    gen_n = 10 if smoke else c.GEN
    pop = [g0.copy() for _ in range(c.POP)]
    xs = [x0.copy() for _ in range(c.POP)]
    fit = np.full(c.POP, c.fitness(net0, g0, x0, lam)[0])
    recs = [c.record(net0, g0, x0, lam, 0)]
    for gen in range(1, gen_n + 1):
        order = np.argsort(-fit)[:c.KEEP]
        kids, kx = [pop[order[0]].copy()], [xs[order[0]]]
        while len(kids) < c.POP:
            i = order[int(rng.integers(0, c.KEEP))]
            kids.append(pop[i] + c.MUT * rng.normal(size=pop[i].size)); kx.append(xs[i])
        new_fit, new_x = [fit[order[0]]], [kx[0]]
        for g, xg in zip(kids[1:], kx[1:]):
            F, x = c.fitness(net0, g, xg, lam)
            new_fit.append(F); new_x.append(x if x is not None else xg)
        pop, xs, fit = kids, new_x, np.array(new_fit)
        if gen % c.REC == 0 or gen == gen_n:
            b = int(np.argmax(fit))
            recs.append(c.record(net0, pop[b], xs[b], lam, gen))
    b = int(np.argmax(fit))
    best, xb = pop[b], xs[b]
    B, _ = c.lna_BD(c.net_with(net0, best), xb)
    speed = float(net0["tau_E"] * np.max(np.abs(np.linalg.eigvals(B))))
    new = []
    for e in c.NEW_ENVS:
        kw = dict(tau_mult=e.get("tau", 1.0), push_mult=e.get("push", 1.0))
        new.append(dict(env=e, F_final=c.fitness(net0, best, xb, lam, limit=False, **kw)[0],
                        F_start=c.fitness(net0, g0, x0, lam, limit=False, **kw)[0]))
    return dict(par=par, ok=True, records=recs, new_envs=new, speed_final=speed, g_final=[float(v) for v in best])


# --------------------------------------------------------------------------------------------- cluster interface
def tasks(smoke=False):
    out = []
    n_a = 2 * L_BATCH_A if smoke else len(json.loads(GENOMES.read_text()))
    for a in range(0, n_a, L_BATCH_A):
        out.append(dict(job="j13a", name=f"j13a_{a:05d}", first=a, count=(1 if smoke else L_BATCH_A), smoke=smoke,
                        cost=(20.0 if smoke else 200.0) * L_BATCH_A))
    n_b = 2 * L_BATCH_B if smoke else N_LIN_B
    for a in range(0, n_b, L_BATCH_B):
        out.append(dict(job="j13b", name=f"j13b_{a:05d}", first=a, count=(1 if smoke else L_BATCH_B), smoke=smoke,
                        cost=(20.0 if smoke else 75.0) * L_BATCH_B))
    return out


def run_task(t):
    if t["job"] == "j13a":
        rows = json.loads(GENOMES.read_text())
        return [lineage_a(rows[i], smoke=t.get("smoke", False)) for i in range(t["first"], t["first"] + t["count"])]
    return [evolve_b(j, smoke=t.get("smoke", False)) for j in range(t["first"], t["first"] + t["count"])]


# --------------------------------------------------------------------------------------------- analysis (home PC)
def _load(d):
    return [r for f in sorted(pathlib.Path(d).glob("*.json")) for r in json.loads(f.read_text())["result"]]


def analyze(out_dir):
    out_dir = pathlib.Path(out_dir)
    A = _load(out_dir / "j13a")
    Bl = _load(out_dir / "j13b")
    res, v = {}, {}
    # J13-a: the stored final genome gives the stored fitness again
    both = [r for r in A if r["final"].get("ok")]
    dev = np.array([abs(r["final"]["F"] - r["F_final_stored"]) / max(abs(r["F_final_stored"]), 1e-12) for r in both])
    res["J13a"] = dict(n=len(both), n_not_ok=len(A) - len(both), frac_above_1e8=float((dev > 1e-8).mean()),
                       max=float(dev.max()))
    v["J13a"] = "pass" if (dev > 1e-8).mean() <= 0.01 else "fail"
    keep = [r for r, d in zip(both, dev) if d <= 1e-8 and r["final"]["sim"].get("ok")]
    # J13-1: does U_C of the final network predict its VoI_sim (own band)?
    y = [r["final"]["sim"]["voi_sim"] for r in keep]
    U = [r["final"]["U"] for r in keep]; I = [r["final"]["I_Xh"] for r in keep]
    dl = [r["final"]["l1"] - r["final"]["l0"] for r in keep]
    res["J13_1"] = dict(n=len(keep), U=j3._boot_rho(U, y), I_Xh=j3._boot_rho(I, y), dl=j3._boot_rho(dl, y))
    v["J13_1"] = "yes" if res["J13_1"]["U"]["ci"][0] > 0 else ("no" if res["J13_1"]["U"]["ci"][1] < 0 else "not decided")
    # J13-2: how often is the sensor of the final network useful in the simulation?
    sig = [r["final"]["sim"]["voi_sim"] > 2 * r["final"]["sim"]["se_voi"] for r in keep]
    res["J13_2"] = dict(frac_voi_pos=float(np.mean(sig)) if sig else None,
                        frac_exit_scr=float(np.mean([r["final"]["sim"]["rmst_scr"] < r["final"]["sim"]["t_max"]
                                                     for r in keep])) if keep else None)
    # J13-3: arm B, the partial rho of J4c-c with the higher speed limit
    ok = [r for r in Bl if r["ok"]]
    rows = []
    for r in ok:
        F_new = [e["F_final"] - e["F_start"] for e in r["new_envs"]]
        if not np.all(np.isfinite(F_new)):
            continue
        rows.append((r["records"][-1]["U"], float(np.mean(F_new)), r["records"][-1]["F"] - r["records"][0]["F"],
                     r["speed_final"]))
    a = np.array(rows)
    from e36_j4_evolve import _boot, _partial_spearman                 # the same statistic as J4c-c
    pr = _boot(lambda i: _partial_spearman(a[i, 0], a[i, 1], a[i, 2]), len(a)) if len(a) > 10 else None
    res["J13_3"] = dict(n=len(a), partial_rho=pr, J4c_c_value=-0.18)
    v["J13_3"] = ("yes" if pr["ci"][0] > 0 else "no" if pr["ci"][1] < 0 else "not decided") if pr else "no data"
    res["J13_4"] = dict(frac_speed_ge_90pct=float((a[:, 3] >= 0.9 * SPEED_B).mean()) if len(a) else None)
    out = dict(verdicts=v, results=res)
    (ROOT / "results" / "e74_j13_chem.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(v, indent=1))
    return out


def timing():
    rows = json.loads(GENOMES.read_text())
    j3.simulate_network(0, smoke=True)
    for i in range(2):
        t0 = time.time(); r = lineage_a(rows[i]); t1 = time.time()
        print(f"arm A lineage {i}: {t1 - t0:.1f} s, final ok {r['final'].get('ok')}")
    t0 = time.time(); evolve_b(0); print(f"arm B lineage 0: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    if "--export" in sys.argv:
        export(sys.argv[sys.argv.index("--export") + 1])
    elif "--analyze" in sys.argv:
        analyze(sys.argv[sys.argv.index("--analyze") + 1])
    elif "--timing" in sys.argv:
        timing()
