"""Niche J, step J3 (docs/J.md): random chemical reaction networks in a fluctuating environment. The used flow U_C,
the heat and the survival. Rules J3a-J3h and the expectations are in docs/J.md (fixed before the cluster run).

Cluster jobs (cluster/run_cluster.py): "j3n" (the linear noise approximation and U_C for each network) and "j3s"
(the chemical Langevin simulation of the survival, for a subset). The analysis on the home PC:

    python experiments/e35_j3_crn.py cluster_out_j        # reads cluster_out_j/j3n and cluster_out_j/j3s
    python experiments/e35_j3_crn.py --time               # the timing test of docs/J.md (J3, sizes)

The model (docs/J.md, J3).
- The environment h is an Ornstein-Uhlenbeck process with Var(h) = 1 and time tau_E. The environment concentration is
  E = exp(eps h - eps^2 / 2), so E has mean 1. E is a chemostat: the reactions do not change it.
- n internal species X_1 .. X_n. X_1 is the sensor: E <-> X_1. X_n is the target: the environment acts on it directly
  (supply E <-> X_n, or toxin X_n + E <-> W + E). Each species exchanges with a bath: 0 <-> X_i.
- m random reversible internal reactions: X_i <-> X_j, X_i + X_j <-> X_k, X_i + X_j <-> X_i + X_k (catalysis).
- Mass action, system size Omega. The deterministic steady state at E = 1, then the linear noise approximation (LNA):
  dz = -B z dt + sqrt(2 D) dW with z = (h, x), D block diagonal (h has its own noise).
"""
import json
import pathlib
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "semcontrols" / "src"))
from semcontrols.linear import LinearSystem  # noqa: E402
from semcontrols.usedflow import used_flow  # noqa: E402

SEED_N, SEED_S = 3500, 3600
N_BATCH = 500                      # networks in one j3n task
S_BATCH = 20                       # networks in one j3s task
K_TRAJ, T_MULT, DT_FRAC, BAND, STEP_CAP = 64, 20.0, 0.05, 2.0, 100_000
N_NET = 1_000_000                  # j3n: networks (docs/J.md, J3 sizes)
N_SIM = 500_000                    # j3s: networks with a simulation
CHECK_SD_OMEGA = 1000.0


# --------------------------------------------------------------------------------------------- the random network
def lu(rng, lo, hi):
    return float(np.exp(rng.uniform(np.log(lo), np.log(hi))))


def draw(k):
    """Network k. Reactions as rows: reactant and product stoichiometry over X_1..X_n, the power of E in the forward
    and backward rate, the rate constants, and a flag for the sensor reaction."""
    rng = np.random.default_rng([SEED_N, k])
    n = int(rng.integers(2, 7))
    m = int(rng.integers(0, 3 * n + 1))
    net = dict(k=k, n=n, m=m, Omega=lu(rng, 100, 1e4), tau_E=lu(rng, 1, 20), eps=float(rng.uniform(0.2, 1.0)))
    R, P, eF, eB, kf, kb, kind = [], [], [], [], [], [], []

    def add(r, p, ef, eb, a, b, what):
        R.append(r); P.append(p); eF.append(ef); eB.append(eb); kf.append(a); kb.append(b); kind.append(what)

    z = lambda: np.zeros(n, int)
    for i in range(n):                                   # bath exchange 0 <-> X_i
        ko = lu(rng, 0.05, 1.0); c = lu(rng, 0.3, 3.0)
        p = z(); p[i] = 1
        add(z(), p, 0, 0, ko * c, ko, "bath")
    r, p = z(), z(); p[0] = 1                            # sensor E <-> X_1
    add(r, p, 1, 0, lu(rng, 0.1, 10), lu(rng, 0.1, 10), "sensor")
    push = "supply" if rng.uniform() < 0.5 else "toxin"
    if push == "supply":                                 # E <-> X_n
        p = z(); p[n - 1] = 1
        add(z(), p, 1, 0, lu(rng, 0.1, 10), lu(rng, 0.1, 10), "push")
    else:                                                # X_n + E <-> W + E (W = 1)
        r = z(); r[n - 1] = 1
        add(r, z(), 1, 1, lu(rng, 0.1, 10), lu(rng, 0.01, 0.1), "push")
    for _ in range(m):
        t = rng.integers(0, 3)
        if t == 0:
            i, j = rng.choice(n, 2, replace=False)
            r, p = z(), z(); r[i] = 1; p[j] = 1
        elif t == 1:
            i, j, l = (rng.choice(n, 3, replace=False) if n >= 3 else (0, 1, int(rng.integers(0, 2))))
            r, p = z(), z(); r[i] += 1; r[j] += 1; p[l] += 1
        else:
            if n >= 3:
                i, j, l = rng.choice(n, 3, replace=False)
            else:
                i, j, l = 0, 0, 1
                i = int(rng.integers(0, 2)); j, l = (1 - i, i) if rng.uniform() < 0.5 else (i, 1 - i)
                if j == l:
                    continue
            r, p = z(), z(); r[i] += 1; r[j] += 1; p[i] += 1; p[l] += 1
        add(r, p, 0, 0, lu(rng, 0.1, 10), lu(rng, 0.1, 10), "internal")
    net.update(push=push, R=np.array(R), P=np.array(P), eF=np.array(eF), eB=np.array(eB), kf=np.array(kf),
               kb=np.array(kb), kind=kind, nu=np.array(P) - np.array(R))
    return net


def rates(net, x, E):
    """Forward and backward propensities per volume. E can be a scalar or a vector over the reactions."""
    xp = np.maximum(x, 0.0)
    ap = net["kf"] * E ** net["eF"] * np.prod(xp[None, :] ** net["R"], axis=1)
    am = net["kb"] * E ** net["eB"] * np.prod(xp[None, :] ** net["P"], axis=1)
    return ap, am


def drift(net, x, E=1.0):
    ap, am = rates(net, x, E)
    return net["nu"].T @ (ap - am)


def jac(net, x, E=1.0):
    """d(drift)/dx and d(drift)/dE."""
    ap, am = rates(net, x, E)
    xs = np.maximum(x, 1e-300)
    dap = ap[:, None] * net["R"] / xs[None, :]
    dam = am[:, None] * net["P"] / xs[None, :]
    J = net["nu"].T @ (dap - dam)
    dE = net["nu"].T @ (ap * net["eF"] / E - am * net["eB"] / E)
    return J, dE


def steady(net):
    """The steady state reached from the bath values, polished by a root search. None if it fails or is not stable."""
    x0 = np.array([net["kf"][i] / net["kb"][i] for i in range(net["n"])])
    try:
        sol = solve_ivp(lambda t, x: drift(net, x), (0, 2000.0), x0, method="LSODA", rtol=1e-8, atol=1e-12,
                        jac=lambda t, x: jac(net, x)[0])
        x = sol.y[:, -1]
        r = root(lambda x: drift(net, x), x, jac=lambda x: jac(net, x)[0], method="hybr", tol=1e-14)
        x = r.x
    except Exception:
        return None
    if not np.all(np.isfinite(x)) or np.any(x <= 1e-8):
        return None
    if np.max(np.abs(drift(net, x))) > 1e-9 * (1 + np.max(np.abs(x))):
        return None
    J = jac(net, x)[0]
    if np.max(np.linalg.eigvals(J).real) > -1e-6:
        return None
    return x


def lna(net, x):
    """The linear system z = (h, x) of the LNA, as a semcontrols LinearSystem."""
    n = net["n"]
    J, dE = jac(net, x)
    B = np.zeros((n + 1, n + 1)); D = np.zeros((n + 1, n + 1))
    B[0, 0] = D[0, 0] = 1.0 / net["tau_E"]
    B[1:, 1:] = -J
    B[1:, 0] = -dE * net["eps"]                            # E = 1 + eps h to first order
    ap, am = rates(net, x, 1.0)
    D[1:, 1:] = 0.5 * net["nu"].T @ np.diag(ap + am) @ net["nu"] / net["Omega"]
    return LinearSystem(name=f"crn {net['k']}", B=B, D=D, agent=list(range(1, n + 1)), env=[0], target=[n],
                        uses_information=False), ap, am


def block_thermo(s):
    """l_X = tr(M_XX), q_X = tr(D_XX^-1 (B S M^T)_XX), sigma_X = q_X - l_X (docs/J.md, J3, block noise)."""
    X = s.agent
    M = s.B - s.D @ np.linalg.inv(s.S)
    Dx = s.D[np.ix_(X, X)]
    l = float(np.trace(M[np.ix_(X, X)]))
    q = float(np.trace(np.linalg.solve(Dx, (s.B @ s.S @ M.T)[np.ix_(X, X)])))
    sig = float(np.trace(np.linalg.solve(Dx, (M @ s.S @ M.T)[np.ix_(X, X)])))
    return l, q, sig


def path_exists(net):
    """True if a chain of reactions links X_1 to X_n (an edge joins two species that share a reaction)."""
    n = net["n"]
    A = np.zeros((n, n), bool)
    for r, p, kd in zip(net["R"], net["P"], net["kind"]):
        if kd != "internal":
            continue
        idx = np.flatnonzero((r + p) > 0)
        for a in idx:
            for b in idx:
                A[a, b] = True
    seen, todo = {0}, [0]
    while todo:
        a = todo.pop()
        for b in np.flatnonzero(A[a]):
            if b not in seen:
                seen.add(int(b)); todo.append(int(b))
    return (n - 1) in seen


def mi_xh(s):
    X = s.agent; h = s.env[0]; S = s.S
    Sx = S[np.ix_(X, X)]; c = S[X, h]
    return float(0.5 * (np.linalg.slogdet(Sx)[1] - np.linalg.slogdet(Sx - np.outer(c, c) / S[h, h])[1]))


def analyze_network(k):
    net = draw(k)
    row = dict(k=k, n=net["n"], m=net["m"], push=net["push"], Omega=net["Omega"], tau_E=net["tau_E"],
               eps=net["eps"], path=bool(path_exists(net)))
    x = steady(net)
    if x is None:
        row["ok"] = False
        return row
    s, ap, am = lna(net, x)
    if np.min(np.linalg.eigvalsh(s.S)) <= 0:
        row["ok"] = False
        return row
    r = used_flow(s, details=True)
    lM, q, sig = block_thermo(s)
    T = s.target[0]
    net_flux = ap - am
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where((ap > 0) & (am > 0), net_flux * np.log(ap / am), 0.0)
    row.update(ok=True, U=r["U"], p=r["p"], theta=r["theta"], l0=r["l0"], l1=r["l1"], l_min=r["l_min_seen"],
               l_M=lM, q_X=q, sigma_X=sig, sigma_chem=float(net["Omega"] * terms.sum()),
               varT=float(s.S[T, T]), xT=float(x[-1]), I_Xh=mi_xh(s),
               helpful=bool(_varT_scrambled(s) > s.S[T, T]), lam_max=float(np.max(np.abs(np.linalg.eigvals(s.B)))))
    return row


def _varT_scrambled(s):
    """Var(target) with the channel fully scrambled (H = 0), from the J1 functionals."""
    from semcontrols.usedflow import _Spec, GRID
    X = list(s.agent); h = s.env[0]
    chan = np.array([a not in s.target for a in X])
    sp = _Spec(s.B, s.D, s.S, X, h, s.target[0], chan, GRID)
    R = sp.functionals(-np.ones_like(sp.w))[0]
    return float(sp.var_T(R))


# --------------------------------------------------------------------------------------------- the simulation (j3s)
def _sim_kernel():
    from numba import njit

    @njit(cache=True)
    def run(x0, ridx, pidx, nu, eF, eB, kf, kb, is_sensor, Omega, tau_E, eps, dt, nsteps, iT, xT, band, seed,
            scramble):
        """Euler-Maruyama for the chemical Langevin equation. ridx and pidx hold up to 2 species indices of the
        reactants and the products of each reaction (-1: none), so a rate is a product of at most 2 terms."""
        K, n = x0.shape
        r = kf.shape[0]
        np.random.seed(seed)
        x = x0.copy()
        h = np.random.standard_normal(K)
        h2 = np.random.standard_normal(K)
        a = np.exp(-dt / tau_E); b = np.sqrt(1 - a * a)
        t_exit = np.full(K, nsteps * dt)
        alive = np.ones(K, np.bool_)
        s1 = 0.0; s2 = 0.0; cnt = 0
        burn = nsteps // 10
        sq = np.sqrt(dt / Omega)
        dx = np.zeros(n)
        c = 0.5 * eps * eps
        for step in range(nsteps):
            for q in range(K):
                E = np.exp(eps * h[q] - c)
                Es = np.exp(eps * h2[q] - c) if scramble else E
                for i in range(n):
                    dx[i] = 0.0
                for j in range(r):
                    Ej = Es if is_sensor[j] else E
                    ap = kf[j]
                    if eF[j] > 0:
                        ap *= Ej
                    am = kb[j]
                    if eB[j] > 0:
                        am *= Ej
                    if ridx[j, 0] >= 0:
                        ap *= x[q, ridx[j, 0]]
                    if ridx[j, 1] >= 0:
                        ap *= x[q, ridx[j, 1]]
                    if pidx[j, 0] >= 0:
                        am *= x[q, pidx[j, 0]]
                    if pidx[j, 1] >= 0:
                        am *= x[q, pidx[j, 1]]
                    w = (ap - am) * dt + sq * (np.sqrt(ap) * np.random.standard_normal()
                                               - np.sqrt(am) * np.random.standard_normal())
                    for i in range(n):
                        if nu[j, i] != 0.0:
                            dx[i] += nu[j, i] * w
                for i in range(n):
                    v = x[q, i] + dx[i]
                    x[q, i] = v if v > 1e-12 else 1e-12
                h[q] = a * h[q] + b * np.random.standard_normal()
                h2[q] = a * h2[q] + b * np.random.standard_normal()
                lv = np.log(x[q, iT] / xT)
                if alive[q] and abs(lv) > band:
                    alive[q] = False
                    t_exit[q] = (step + 1) * dt
                if step >= burn:
                    s1 += lv; s2 += lv * lv; cnt += 1
        return t_exit, s1 / cnt, s2 / cnt
    return run


_KERNEL = None


def _idx(M):
    """Up to 2 species indices for each row of a stoichiometry matrix (a 2 means the species twice), -1 for none."""
    out = -np.ones((M.shape[0], 2), np.int64)
    for j, row in enumerate(M):
        lst = [i for i in range(M.shape[1]) for _ in range(int(row[i]))]
        out[j, :len(lst)] = lst
    return out


def simulate_network(k, smoke=False):
    """Intact and scrambled runs with the same random numbers (common random numbers). The survival measure is the
    restricted mean time in the band |ln(x_T / x_T*)| <= BAND sd, up to T_MULT tau_E. Networks that need more than
    STEP_CAP steps are skipped (and counted)."""
    net = draw(k)
    x = steady(net)
    if x is None:
        return dict(k=k, ok=False, reason="no steady state")
    s, _, _ = lna(net, x)
    return dict(k=k, **simulate_net(net, x, s, np.random.default_rng([SEED_S, k]), smoke=smoke))


def simulate_net(net, x, s, rng, smoke=False, band_ln=None, cap=STEP_CAP):
    """The two runs of simulate_network for a given network, steady state x and LNA system s. band_ln is the half
    width of the band in ln units (None: BAND times the LNA sd of ln x_T of this network). J4c uses it too."""
    global _KERNEL
    if _KERNEL is None:
        _KERNEL = _sim_kernel()
    T = s.target[0]
    sd_ln = float(np.sqrt(s.S[T, T]) / x[-1])
    lam = float(np.max(np.abs(np.linalg.eigvals(s.B))))
    dt = DT_FRAC / lam
    t_max = (2.0 if smoke else T_MULT) * net["tau_E"]
    nsteps = int(np.ceil(t_max / dt))
    if nsteps > cap:
        return dict(ok=False, reason="too stiff", steps=nsteps)
    K = 8 if smoke else K_TRAJ
    X = list(s.agent)
    x0 = x[None, :] + rng.multivariate_normal(np.zeros(len(X)), s.S[np.ix_(X, X)], size=K)
    x0 = np.maximum(x0, 1e-9)
    is_sensor = np.array([kd == "sensor" for kd in net["kind"]])
    seed = int(rng.integers(1, 2 ** 31 - 1))
    args = (x0, _idx(net["R"]), _idx(net["P"]), net["nu"].astype(np.float64), net["eF"].astype(np.int64),
            net["eB"].astype(np.int64), net["kf"], net["kb"], is_sensor, net["Omega"], net["tau_E"], net["eps"], dt,
            nsteps, net["n"] - 1, float(x[-1]), BAND * sd_ln if band_ln is None else band_ln, seed)
    t0 = time.time()
    ti, m1, m2 = _KERNEL(*args, False)
    ts, _, _ = _KERNEL(*args, True)
    d = np.log(ti) - np.log(ts)
    return dict(ok=True, rmst_intact=float(ti.mean()), rmst_scr=float(ts.mean()), t_max=t_max,
                voi_sim=float(np.log(ti.mean() / ts.mean())), se_voi=float(np.std(d) / np.sqrt(K)),
                frac_exit_intact=float(np.mean(ti < nsteps * dt)), var_ln_sim=float(m2 - m1 ** 2),
                var_ln_lna=sd_ln ** 2, Omega=net["Omega"], steps=nsteps, K=K, seconds=time.time() - t0)


# --------------------------------------------------------------------------------------------- cluster interface
def sim_ids(n_sim=N_SIM):
    """The networks with a simulation: the first n_sim networks of the j3n list that have a steady state are not known
    before j3n runs, so we take the networks 0 .. n_sim - 1 (each one is a random draw), and skip those without one."""
    return list(range(n_sim))


def tasks(smoke=False):
    out = []
    n_net = 2 * N_BATCH if smoke else N_NET
    for a in range(0, n_net, N_BATCH):
        out.append(dict(job="j3n", name=f"j3n_{a:07d}", first=a, count=(20 if smoke else N_BATCH), smoke=smoke,
                        cost=1.1 * (20 if smoke else N_BATCH)))
    ids = sim_ids(8 if smoke else N_SIM)
    for a in range(0, len(ids), S_BATCH):
        out.append(dict(job="j3s", name=f"j3s_{a:06d}", ids=ids[a:a + S_BATCH], smoke=smoke,
                        cost=(1.0 if smoke else 8.0) * S_BATCH))
    return out


def run_task(t):
    if t["job"] == "j3n":
        return [analyze_network(k) for k in range(t["first"], t["first"] + t["count"])]
    return [simulate_network(k, smoke=t.get("smoke", False)) for k in t["ids"]]


# --------------------------------------------------------------------------------------------- timing (home PC)
def timing():
    t0 = time.time(); rows = [analyze_network(k) for k in range(200)]; t1 = time.time()
    ok = [r for r in rows if r["ok"]]
    print(f"j3n: {(t1 - t0) / len(rows):.3f} s per network, {len(ok)} of {len(rows)} with a steady state")
    simulate_network(0, smoke=True)                                   # numba compile
    t0 = time.time(); sims = [simulate_network(k) for k in range(12)]; t1 = time.time()
    print(f"j3s: {(t1 - t0) / len(sims):.1f} s per network, steps median {np.median([s.get('steps', 0) for s in sims])}")
    return rows, sims




# --------------------------------------------------------------------------------------------- analysis (home PC)
def _boot_spearman_diff(a, b, y, n_boot=2000, seed=0):
    """rho(a, y), rho(b, y) and the 95 % CI of their difference, from bootstrap resamples of the networks."""
    from scipy.stats import spearmanr
    rng = np.random.default_rng(seed)
    a, b, y = map(np.asarray, (a, b, y))
    ra, rb = spearmanr(a, y)[0], spearmanr(b, y)[0]
    d = []
    for _ in range(n_boot):
        i = rng.integers(0, len(y), len(y))
        d.append(spearmanr(a[i], y[i])[0] - spearmanr(b[i], y[i])[0])
    lo, hi = np.nanpercentile(d, [2.5, 97.5])
    return dict(rho_a=float(ra), rho_b=float(rb), diff=float(ra - rb), ci=[float(lo), float(hi)])


def _boot_rho(a, y, n_boot=2000, seed=0):
    from scipy.stats import spearmanr
    rng = np.random.default_rng(seed)
    a, y = np.asarray(a), np.asarray(y)
    bs = [spearmanr(a[i], y[i])[0] for i in (rng.integers(0, len(y), len(y)) for _ in range(n_boot))]
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return dict(rho=float(spearmanr(a, y)[0]), ci=[float(lo), float(hi)])


def analyze(out_dir, j3n="j3n"):
    out_dir = pathlib.Path(out_dir)
    rows = [r for f in sorted((out_dir / j3n).glob("*.json")) for r in json.loads(f.read_text())["result"]]
    sims = [r for f in sorted((out_dir / "j3s").glob("*.json")) for r in json.loads(f.read_text())["result"]]
    ok = [r for r in rows if r["ok"]]
    v, res = {}, dict(n_networks=len(rows), n_steady=len(ok), n_sim=len(sims))
    # J3a-J3c: checks
    d_l = max(abs(r["l1"] - r["l_M"]) / max(abs(r["l_M"]), 1e-300) for r in ok)
    s_min = min(r["sigma_X"] for r in ok)
    res["J3a"] = dict(max_rel_dev_l=d_l, min_sigma_X=s_min)
    v["J3a"] = "pass" if (d_l <= 1e-6 and s_min >= -1e-9) else "fail"
    lmin = min(r["l_min"] for r in ok if r["l_min"] is not None)
    res["J3b"] = dict(min_l=lmin); v["J3b"] = "pass" if lmin >= -1e-9 else "fail"
    marg = min(r["q_X"] - r["l0"] - r["U"] for r in ok)
    res["J3c"] = dict(min_margin=marg); v["J3c"] = "pass" if marg >= -1e-9 else "fail"
    # J3d: the simulation against the LNA
    so = [s for s in sims if s["ok"]]
    big = [s["var_ln_sim"] / s["var_ln_lna"] for s in so if s["Omega"] >= CHECK_SD_OMEGA]
    med = float(np.median(big)) if big else float("nan")
    res["J3d"] = dict(n=len(big), median_ratio=med, q10_q90=[float(np.quantile(big, 0.1)), float(np.quantile(big, 0.9))]
                      if big else None, n_too_stiff=sum(1 for s in sims if s.get("reason") == "too stiff"),
                      n_no_steady=sum(1 for s in sims if s.get("reason") == "no steady state"))
    v["J3d"] = "pass" if 0.9 <= med <= 1.1 else "fail"
    # J3e: no path from the sensor to the target
    by = {r["k"]: r for r in ok}
    nopath = [r for r in ok if not r["path"]]
    u_np = max((abs(r["U"]) for r in nopath), default=0.0)
    s_np = [s for s in so if s["k"] in by and not by[s["k"]]["path"]]
    voi_np = max((abs(s["voi_sim"]) for s in s_np), default=0.0)
    res["J3e"] = dict(n=len(nopath), max_abs_U=u_np, n_sim=len(s_np), max_abs_voi_sim=voi_np)
    v["J3e"] = "pass" if (u_np <= 1e-9 and voi_np <= 1e-12) else "fail"
    # J3f: when does chemistry start to use information?
    m = np.array([r["m"] for r in ok]); use = np.array([r["U"] > 1e-9 for r in ok])
    helpful = np.array([r["helpful"] for r in ok]); nn = np.array([r["n"] for r in ok])
    res["J3f"] = dict(by_m={int(k): dict(n=int((m == k).sum()), frac_use=float(use[m == k].mean()),
                                         frac_helpful=float(helpful[m == k].mean())) for k in np.unique(m)},
                      by_n={int(k): dict(n=int((nn == k).sum()), frac_use=float(use[nn == k].mean())) for k in np.unique(nn)},
                      trend=_boot_rho(m, use.astype(float)), frac_use=float(use.mean()), frac_helpful=float(helpful.mean()))
    v["J3f"] = "rises with m" if res["J3f"]["trend"]["ci"][0] > 0 else (
        "falls with m" if res["J3f"]["trend"]["ci"][1] < 0 else "no trend")
    # J3g: the price
    pos = [r for r in ok if r["U"] > 1e-9]
    q = lambda x: [float(np.median(x)), float(np.quantile(x, 0.1)), float(np.quantile(x, 0.9))] if len(x) else None
    res["J3g"] = dict(n=len(pos), U_over_qX=q([r["U"] / r["q_X"] for r in pos]),
                      U_over_sigma_chem=q([r["U"] / r["sigma_chem"] for r in pos if r["sigma_chem"] > 0]))
    # J3h: does U_C predict the survival gain?
    sp = [(by[s["k"]], s) for s in so if s["k"] in by and by[s["k"]]["path"]]
    y = [s["voi_sim"] for _, s in sp]
    U = [r["U"] for r, _ in sp]; dl = [r["l1"] - r["l0"] for r, _ in sp]; I = [r["I_Xh"] for r, _ in sp]
    res["J3h"] = dict(n=len(sp), U=_boot_rho(U, y), vs_dl=_boot_spearman_diff(U, dl, y),
                      vs_I=_boot_spearman_diff(U, I, y),
                      n_voi_pos_U_zero=sum(1 for (r, s) in sp if s["voi_sim"] > 2 * s["se_voi"] and r["U"] <= 1e-9),
                      n_U_pos_voi_not=sum(1 for (r, s) in sp if r["U"] > 1e-9 and s["voi_sim"] <= 2 * s["se_voi"]))
    v["J3h_predicts"] = "yes" if res["J3h"]["U"]["ci"][0] > 0 else "no"
    v["J3h_vs_dl"] = "U_C better" if res["J3h"]["vs_dl"]["ci"][0] > 0 else (
        "U_C worse" if res["J3h"]["vs_dl"]["ci"][1] < 0 else "no difference")
    v["J3h_vs_I"] = "U_C better" if res["J3h"]["vs_I"]["ci"][0] > 0 else (
        "U_C worse" if res["J3h"]["vs_I"]["ci"][1] < 0 else "no difference")
    return v, res


def main_analysis(out_dir, name="e35_j3_crn", j3n="j3n"):
    sys.path.insert(0, str(pathlib.Path(__file__).parent))
    from common import RES, save_json
    v, res = analyze(out_dir, j3n)
    save_json(name + ".json", dict(verdicts=v, results=res))
    lines = [f"# E35: random chemical reaction networks (docs/J.md, J3)", "", "| Rule | Verdict |", "|---|---|"]
    lines += [f"| {k} | {x} |" for k, x in v.items()] + ["", "```", json.dumps(res, indent=1, default=float), "```"]
    (RES / (name + ".md")).write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines[:4 + len(v)]))


if __name__ == "__main__":
    if "--time" in sys.argv:
        timing()
    elif len(sys.argv) > 1:
        main_analysis(sys.argv[1], "e35_j3_crn" + ("_smoke" if "smoke" in sys.argv[1] else ""))
