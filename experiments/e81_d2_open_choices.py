"""D2 (docs/D2open.md): the open choices of the Rochester models.

    .venv/Scripts/python.exe experiments/e81_d2_open_choices.py --check            # D2-0
    .venv/Scripts/python.exe experiments/e81_d2_open_choices.py --run --workers 3  # resumable
    .venv/Scripts/python.exe experiments/e81_d2_open_choices.py --analyze
"""
import argparse
import itertools
import json
import pathlib
import sys
import time
from multiprocessing import Pool

import numpy as np
from numba import njit

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))
from vlife.rochester import (forager_batch, forager_eta_grid, seeds_for, kuramoto_run, graph_csr, _rhs)  # noqa: E402

OUT = ROOT / "cluster_out_k" / "d2open"
N_BOOT = 500
ALPHA, BETA = 0.5, 0.16
ETA_F = np.concatenate([forager_eta_grid()[:100:2], [1.0]])     # 50 values on [0, 0.15) and 1
K_FC = np.linspace(0.0, 4.0, 32)
S_SF = np.linspace(0.0, 1.0, 32)
F_VARIANTS = list(itertools.product((0, 1), (0, 1), (0, 1)))     # (wall, fuel, aim); 0 = base
K_VARIANTS = list(itertools.product((0, 1), (0, 1)))             # (integrator, jumps); 0 = base
T_RUN = (0.0098, 0.0096, 0.0167, 0.0188, 0.0118, 0.0147, 0.084, 0.74)   # s/run at eta = 0.05 (cost test)


# ------------------------------------------------------------------ forager with the open choices
@njit(cache=True)
def forager_v(v, R, eta, seed, wall, nocap, reaim, t_max=1.0e4, r=1.0, mu=1.0, eps=0.1, gamma=0.1, Gamma=0.001,
              L=100.0, dt=0.02, s0=0.5, n0=1000):
    """forager_run of vlife.rochester (mode 0) with: wall 0 reflect / 1 periodic (torus distances), nocap 0 / 1,
    reaim 0 lock / 1 a new aim and a new noise draw at each step with a resource within R."""
    np.random.seed(seed)
    s_cap = np.inf if nocap == 1 else 1.0
    cap = 8 * n0 + 64
    rx = np.empty(cap); ry = np.empty(cap)
    n = n0
    for k in range(n):
        rx[k] = np.random.random() * L; ry[k] = np.random.random() * L
    x = 0.5 * L; y = 0.5 * L
    a = np.random.random() * 2.0 * np.pi
    hx = np.cos(a); hy = np.sin(a)
    s = s0; tau = 0; t = 0.0
    p_decay = 1.0 - np.exp(-gamma * dt)
    lam = Gamma * L * L * dt / eps
    r2 = r * r; R2 = R * R
    max_steps = int(t_max / dt)
    half = 0.5 * L
    for _ in range(max_steps):
        if s <= 0.0:
            return t, False
        kb = -1; db = 1e300; bdx = 0.0; bdy = 0.0
        for k in range(n):
            dx = rx[k] - x; dy = ry[k] - y
            if wall == 1:
                if dx > half:
                    dx -= L
                elif dx < -half:
                    dx += L
                if dy > half:
                    dy -= L
                elif dy < -half:
                    dy += L
            d = dx * dx + dy * dy
            if d < db:
                db = d; kb = k; bdx = dx; bdy = dy
        if kb >= 0 and db <= r2:
            s = min(s + eps, s_cap); tau = 0
            n -= 1; rx[kb] = rx[n]; ry[kb] = ry[n]
        else:
            if kb >= 0 and db <= R2 and (tau == 0 or reaim == 1):
                tau = 1
                a = np.arctan2(bdy, bdx)
                if eta > 0.0:
                    a += (2.0 * np.random.random() - 1.0) * np.pi * eta
                hx = np.cos(a); hy = np.sin(a)
            s -= mu * dt
            x += v * hx * dt; y += v * hy * dt
            if wall == 0:
                if x < 0.0:
                    x = -x; hx = -hx
                elif x > L:
                    x = 2.0 * L - x; hx = -hx
                if y < 0.0:
                    y = -y; hy = -hy
                elif y > L:
                    y = 2.0 * L - y; hy = -hy
            else:
                if x < 0.0:
                    x += L
                elif x >= L:
                    x -= L
                if y < 0.0:
                    y += L
                elif y >= L:
                    y -= L
        k = 0
        while k < n:
            if np.random.random() < p_decay:
                n -= 1; rx[k] = rx[n]; ry[k] = ry[n]
            else:
                k += 1
        m = np.random.poisson(lam)
        for _j in range(m):
            if n < cap:
                rx[n] = np.random.random() * L; ry[n] = np.random.random() * L; n += 1
        t += dt
    return t, True


@njit(cache=True)
def forager_v_batch(v, R, eta, seeds, wall, nocap, reaim):
    T = np.empty(seeds.size); C = np.zeros(seeds.size, np.bool_)
    for i in range(seeds.size):
        T[i], C[i] = forager_v(v, R, eta, seeds[i], wall, nocap, reaim)
    return T, C


# ------------------------------------------------------------------ Kuramoto with the open choices
@njit(cache=True)
def kuramoto_v(coup, fc, indptr, indices, N, eta, alpha, beta, agent, seed, euler, even, n_trans=1500, n_avg=512,
               dt=1.0 / 16):
    """kuramoto_run of vlife.rochester with: euler 0 RK4 / 1 Euler, even 0 Poisson jumps / 1 an even rate."""
    np.random.seed(seed)
    theta = np.empty(N); omega = np.empty(N)
    for i in range(N):
        theta[i] = (2.0 * np.random.random() - 1.0) * np.pi
        omega[i] = np.random.standard_normal()
    k1 = np.empty(N); k2 = np.empty(N); k3 = np.empty(N); k4 = np.empty(N); tmp = np.empty(N)
    c = np.empty(N); sn = np.empty(N)
    node = np.random.randint(N)
    lam = beta * N * dt
    acc = 0.0
    r_sum = 0.0
    for step in range(n_trans + n_avg):
        _rhs(theta, omega, coup, fc, indptr, indices, k1, c, sn)
        if euler == 1:
            for i in range(N):
                theta[i] += dt * k1[i]
        else:
            for i in range(N):
                tmp[i] = theta[i] + 0.5 * dt * k1[i]
            _rhs(tmp, omega, coup, fc, indptr, indices, k2, c, sn)
            for i in range(N):
                tmp[i] = theta[i] + 0.5 * dt * k2[i]
            _rhs(tmp, omega, coup, fc, indptr, indices, k3, c, sn)
            for i in range(N):
                tmp[i] = theta[i] + dt * k3[i]
            _rhs(tmp, omega, coup, fc, indptr, indices, k4, c, sn)
            for i in range(N):
                theta[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
        if agent > 0:
            Zr = 0.0; Zi = 0.0
            if fc:
                for j in range(N):
                    Zr += np.cos(theta[j]); Zi += np.sin(theta[j])
            if even == 1:
                acc += lam
                nj = int(acc)
                acc -= nj
            else:
                nj = np.random.poisson(lam)
            for _j in range(nj):
                zr = 0.0; zi = 0.0
                if fc:
                    zr = Zr - np.cos(theta[node]); zi = Zi - np.sin(theta[node])
                else:
                    for p in range(indptr[node], indptr[node + 1]):
                        zr += np.cos(theta[indices[p]]); zi += np.sin(theta[indices[p]])
                phi = np.arctan2(zi, zr)
                phih = phi + (2.0 * np.random.random() - 1.0) * np.pi * eta
                kh = 1.0 if np.sin(theta[node] - phih) > 0.0 else -1.0
                if agent == 1:
                    if fc:
                        Zr -= np.cos(theta[node]); Zi -= np.sin(theta[node])
                    theta[node] += alpha * kh
                    if fc:
                        Zr += np.cos(theta[node]); Zi += np.sin(theta[node])
                if fc:
                    nxt = np.random.randint(N - 1)
                    node = nxt if nxt < node else nxt + 1
                else:
                    deg = indptr[node + 1] - indptr[node]
                    node = indices[indptr[node] + np.random.randint(deg)]
        if step >= n_trans:
            zr = 0.0; zi = 0.0
            for j in range(N):
                zr += np.cos(theta[j]); zi += np.sin(theta[j])
            r_sum += np.sqrt(zr * zr + zi * zi) / N
    return r_sum / n_avg


def graph_ba(N, m, rng):
    import networkx as nx
    from scipy.sparse.csgraph import connected_components
    G = nx.barabasi_albert_graph(N, m, seed=int(rng.integers(2 ** 31)))
    A = nx.to_scipy_sparse_array(G, format="csr").astype(np.int8)
    nc, lab = connected_components(A, directed=False)
    idx = np.flatnonzero(lab == np.argmax(np.bincount(lab)))
    A = A[idx][:, idx].tocsr()
    return A.indptr.astype(np.int64), A.indices.astype(np.int64), len(idx)


# ------------------------------------------------------------------ tasks
def tasks():
    out = []
    for vi, (w, f, a) in enumerate(F_VARIANTS):
        slow = (w == 1 and f == 1)      # periodic and no cap: long lives, fewer runs (cost test in docs/D2open.md)
        for k, eta in enumerate(ETA_F):
            end = k in (0, len(ETA_F) - 1)
            n = (2000 if end else 500) if slow else (10_000 if end else 2000)
            out.append(dict(job="f", name=f"f20_v{vi}_e{k:02d}", v=20.0, vi=vi, k=k, eta=float(eta), n=n,
                            cost=n * T_RUN[vi] * (1.0 if eta < 0.1 else 0.4)))
        for k, eta in ((0, 0.0), (len(ETA_F) - 1, 1.0)):
            out.append(dict(job="f", name=f"f05_v{vi}_e{k:02d}", v=5.0, vi=vi, k=k, eta=eta, n=10_000, cost=6.0))
    for ii in (0, 1):
        for ik, K in enumerate(K_FC):
            out.append(dict(job="k", name=f"kfc_i{ii}_k{ik:02d}_none", topo="fc", ii=ii, jj=0, ik=ik, K=float(K),
                            ie=-1, eta=0.0, agent=0, n=128, cost=128 * (0.25 if ii == 0 else 0.08)))
    for vi, (ii, jj) in enumerate(K_VARIANTS):
        for ik, K in enumerate(K_FC):
            for ie, eta in ((0, 0.0), (1, 1.0)):
                out.append(dict(job="k", name=f"kfc_v{vi}_k{ik:02d}_e{ie}", topo="fc", ii=ii, jj=jj, ik=ik,
                                K=float(K), ie=ie, eta=eta, agent=1, n=64, cost=64 * (0.27 if ii == 0 else 0.09)))
    for g in ("cm", "ba"):
        for ik, s in enumerate(S_SF):
            out.append(dict(job="k", name=f"ksf_{g}_k{ik:02d}_none", topo=g, ii=0, jj=0, ik=ik, K=float(s), ie=-1,
                            eta=0.0, agent=0, n=64, cost=64 * 0.3))
            for ie, eta in ((0, 0.0), (1, 1.0)):
                out.append(dict(job="k", name=f"ksf_{g}_k{ik:02d}_e{ie}", topo=g, ii=0, jj=0, ik=ik, K=float(s),
                                ie=ie, eta=eta, agent=1, n=32, cost=32 * 0.3))
    return sorted(out, key=lambda t: -t["cost"])


def run_task(t):
    f = OUT / f"{t['name']}.json"
    if f.exists():
        return t["name"], 0.0
    t0 = time.time()
    if t["job"] == "f":
        w, fu, a = F_VARIANTS[t["vi"]]
        seeds = seeds_for((81, 1, int(t["v"]), t["vi"], t["k"]), t["n"])
        T, C = forager_v_batch(t["v"], 4.0, t["eta"], seeds, w, fu, a)
        rng = np.random.default_rng([81, 2, int(t["v"]), t["vi"], t["k"]])
        boot = np.array([T[rng.integers(0, T.size, T.size)].mean() for _ in range(N_BOOT)])
        res = dict(mean=float(T.mean()), se=float(T.std(ddof=1) / np.sqrt(T.size)), n=int(T.size),
                   censored=int(C.sum()), boot=boot.tolist())
    else:
        topo = t["topo"]
        fc = topo == "fc"
        tid = {"fc": 0, "cm": 1, "ba": 2}[topo]
        vtag = t["ii"] * 2 + t["jj"] if t["agent"] else t["ii"]
        r = []
        dummy = np.zeros(1, np.int64)
        for j in range(t["n"]):
            key = (81, 3, tid, vtag, t["ik"], t["ie"] + 10, j)
            rng = np.random.default_rng(list(key))
            if fc:
                ip, ix, n_used, coup = dummy, dummy, 1024, t["K"] / 1024
            elif topo == "cm":
                ip, ix, n_used = graph_csr("sf", 1000, 4.0, rng); coup = t["K"]
            else:
                ip, ix, n_used = graph_ba(1000, 2, rng); coup = t["K"]
            seed = int(seeds_for(key, 1)[0])
            r.append(float(kuramoto_v(coup, fc, ip, ix, n_used, t["eta"], ALPHA, BETA, t["agent"], seed,
                                      t["ii"], t["jj"])))
        res = dict(r=r)
    f.write_text(json.dumps(dict(task=t, result=res)))
    return t["name"], time.time() - t0


def check():
    out = {}
    seeds = seeds_for((81, 9, 0), 30)
    a = forager_batch(20.0, 4.0, 0.05, 0, seeds)[0]
    b = forager_v_batch(20.0, 4.0, 0.05, seeds, 0, 0, 0)[0]
    out["forager"] = bool(np.array_equal(a, b))
    dummy = np.zeros(1, np.int64)
    r1 = kuramoto_run(2.0 / 1024, True, dummy, dummy, 1024, 0.3, ALPHA, BETA, 1, 12345)[0]
    r2 = kuramoto_v(2.0 / 1024, True, dummy, dummy, 1024, 0.3, ALPHA, BETA, 1, 12345, 0, 0)
    out["kuramoto_fc"] = bool(r1 == r2)
    ip, ix, n = graph_csr("sf", 1000, 4.0, np.random.default_rng(7))
    r1 = kuramoto_run(0.5, False, ip, ix, n, 0.3, ALPHA, BETA, 1, 54321)[0]
    r2 = kuramoto_v(0.5, False, ip, ix, n, 0.3, ALPHA, BETA, 1, 54321, 0, 0)
    out["kuramoto_sf"] = bool(r1 == r2)
    out["verdict"] = "pass" if all(out.values()) else "fail"
    # timing of the other choices (one short call each, not a result)
    t0 = time.time(); forager_v_batch(20.0, 4.0, 0.05, seeds[:10], 1, 1, 1); out["t_f_alt_10runs"] = time.time() - t0
    t0 = time.time(); kuramoto_v(2.0 / 1024, True, dummy, dummy, 1024, 0.3, ALPHA, BETA, 1, 1, 1, 1)
    out["t_k_euler"] = time.time() - t0
    t0 = time.time(); ip, ix, n = graph_ba(1000, 2, np.random.default_rng(1))
    kuramoto_v(0.5, False, ip, ix, n, 0.3, ALPHA, BETA, 1, 1, 0, 0); out["t_k_ba"] = time.time() - t0
    out["n_ba"] = int(n); out["kmean_ba"] = float(len(ix) / n)
    return out


def run(workers):
    OUT.mkdir(parents=True, exist_ok=True)
    ts = tasks()
    todo = [t for t in ts if not (OUT / f"{t['name']}.json").exists()]
    print(f"start {time.strftime('%H:%M:%S')} tasks {len(todo)} of {len(ts)} workers {workers}", flush=True)
    done = 0
    with Pool(workers) as p:
        for name, sec in p.imap_unordered(run_task, todo):
            done += 1
            if done % 50 == 0 or done == len(todo):
                print(f"{time.strftime('%H:%M:%S')} {done}/{len(todo)} last {name} {sec:.0f} s", flush=True)


# ------------------------------------------------------------------ analysis
def _load():
    return {json.loads(p.read_text())["task"]["name"]: json.loads(p.read_text()) for p in OUT.glob("*.json")}


def analyze():
    import e27_d_rochester as e27
    from scipy.optimize import curve_fit
    res = _load()
    s0, out = 0.5, {"forager": {}, "kuramoto_fc": {}, "kuramoto_sf": {}}
    lin = ETA_F < 0.15
    e1 = len(ETA_F) - 1
    for vi, (w, fu, a) in enumerate(F_VARIANTS):
        rows = [res[f"f20_v{vi}_e{k:02d}"]["result"] for k in range(len(ETA_F))]
        V = np.array([r["mean"] for r in rows]); B = np.array([r["boot"] for r in rows])
        bc = e27.two_segment(ETA_F[lin], V[lin])[0]
        bb = [e27.two_segment(ETA_F[lin], B[lin, b], 300)[0] for b in range(N_BOOT)]
        ci = np.percentile(bb, [2.5, 97.5]).tolist()
        Fb = (B[e1] - s0) / (B[0] - s0)
        r5 = [res[f"f05_v{vi}_e{k:02d}"]["result"] for k in (0, e1)]
        F5b = (np.array(r5[1]["boot"]) - s0) / (np.array(r5[0]["boot"]) - s0)
        out["forager"][f"W{w}F{fu}A{a}"] = dict(
            wall=["reflect", "periodic"][w], fuel=["cap", "nocap"][fu], aim=["lock", "reaim"][a],
            eta_c=bc, ci=ci, V0=float(V[0]), V1=float(V[e1]), V1_eq11=float(V[e1] / (s0 / (1 - 20 / 50))),
            F_free=[float((V[e1] - s0) / (V[0] - s0))] + np.percentile(Fb, [2.5, 97.5]).tolist(),
            F_free_v5=[float((r5[1]["mean"] - s0) / (r5[0]["mean"] - s0))] + np.percentile(F5b, [2.5, 97.5]).tolist(),
            censored=int(sum(r["censored"] for r in rows)), censored_v5=int(sum(r["censored"] for r in r5)),
            curve=V.tolist())
    rng = np.random.default_rng(8102)

    def eff(none, ag):
        r0 = np.array([np.mean(x) for x in none]); B0 = np.array([e27._boot_mean(x, rng, N_BOOT) for x in none])
        E = np.array([1 - np.mean(x) / r0[i] for i, x in enumerate(ag)])
        EB = np.array([1 - e27._boot_mean(x, rng, N_BOOT) / B0[i] for i, x in enumerate(ag)])
        return r0, E, EB

    def kc_fit(K, r):
        m = (r > 0.25) & (r < 0.7)
        if m.sum() < 3:
            return float("nan")
        p, _ = curve_fit(lambda k, A, kc: A * np.sqrt(np.maximum(k - kc, 0.0)), K[m], r[m], p0=[0.7, 1.6])
        return float(p[1])

    hi = (K_FC >= 2.5) & (K_FC <= 4.0)
    for vi, (ii, jj) in enumerate(K_VARIANTS):
        none = [res[f"kfc_i{ii}_k{ik:02d}_none"]["result"]["r"] for ik in range(len(K_FC))]
        a0 = [res[f"kfc_v{vi}_k{ik:02d}_e0"]["result"]["r"] for ik in range(len(K_FC))]
        a1 = [res[f"kfc_v{vi}_k{ik:02d}_e1"]["result"]["r"] for ik in range(len(K_FC))]
        r0, E0, EB0 = eff(none, a0)
        _, E1, EB1 = eff(none, a1)
        kc, kca = kc_fit(K_FC, r0), kc_fit(K_FC, r0 * (1 - E0))
        out["kuramoto_fc"][f"I{ii}J{jj}"] = dict(
            integrator=["rk4", "euler"][ii], jumps=["poisson", "even"][jj], Kc=kc, KcA=kca, shift=kca - kc,
            E_sync=float(E0[hi].mean()),
            F_free=[float(E1.mean() / E0.mean())] + np.percentile(EB1.mean(0) / EB0.mean(0), [2.5, 97.5]).tolist(),
            r_none=r0.tolist(), E0=E0.tolist(), E1=E1.tolist())
    for g in ("cm", "ba"):
        none = [res[f"ksf_{g}_k{ik:02d}_none"]["result"]["r"] for ik in range(len(S_SF))]
        a0 = [res[f"ksf_{g}_k{ik:02d}_e0"]["result"]["r"] for ik in range(len(S_SF))]
        a1 = [res[f"ksf_{g}_k{ik:02d}_e1"]["result"]["r"] for ik in range(len(S_SF))]
        r0, E0, EB0 = eff(none, a0)
        _, E1, EB1 = eff(none, a1)
        out["kuramoto_sf"][g] = dict(
            F_free=[float(E1.mean() / E0.mean())] + np.percentile(EB1.mean(0) / EB0.mean(0), [2.5, 97.5]).tolist(),
            V0=float(E0.mean()), r_none=r0.tolist(), E0=E0.tolist(), E1=E1.tolist())
    # verdicts
    fo, kf, ks = out["forager"], out["kuramoto_fc"], out["kuramoto_sf"]
    inside = lambda o: o["ci"][0] <= 0.0804 <= o["ci"][1]
    v = {}
    if inside(fo["W0F0A0"]):
        v["D2-1"] = "not testable"
    else:
        v["D2-1"] = "explained" if any(inside(o) for k, o in fo.items() if k != "W0F0A0") else "not explained"
    v["D2-2"] = "robust" if all(o["F_free"][0] < 0.1 for o in fo.values()) else "not robust"
    p_s = lambda o: abs(o["shift"] - 0.393) <= 0.1
    p_e = lambda o: 0.15 <= o["E_sync"] <= 0.25
    if p_s(kf["I0J0"]) and p_e(kf["I0J0"]):
        v["D2-3"] = "not testable"
    else:
        oth = [o for k, o in kf.items() if k != "I0J0"]
        if any(p_s(o) and p_e(o) for o in oth):
            v["D2-3"] = "explained"
        elif any(p_s(o) for o in oth):
            v["D2-3"] = "explains the shift only"
        elif any(p_e(o) for o in oth):
            v["D2-3"] = "explains the efficacy only"
        else:
            v["D2-3"] = "not explained"
    allF = [o["F_free"][0] for o in kf.values()] + [o["F_free"][0] for o in ks.values()]
    v["D2-4"] = "robust" if all(x < 0.3 for x in allF) else "not robust"
    # D2-5: main effects
    eff5 = {}
    for name, pos in (("wall", 0), ("fuel", 1), ("aim", 2)):
        on = [o for k, o in fo.items() if F_VARIANTS[list(fo).index(k)][pos] == 1]
        off = [o for k, o in fo.items() if F_VARIANTS[list(fo).index(k)][pos] == 0]
        eff5[name] = {q: float(np.mean([o[q] if q != "F_free" else o[q][0] for o in on])
                               - np.mean([o[q] if q != "F_free" else o[q][0] for o in off]))
                      for q in ("eta_c", "V1_eq11", "F_free")}
    for name, pos in (("integrator", 0), ("jumps", 1)):
        on = [o for k, o in kf.items() if K_VARIANTS[list(kf).index(k)][pos] == 1]
        off = [o for k, o in kf.items() if K_VARIANTS[list(kf).index(k)][pos] == 0]
        eff5[name] = {q: float(np.mean([o[q] if q != "F_free" else o[q][0] for o in on])
                               - np.mean([o[q] if q != "F_free" else o[q][0] for o in off]))
                      for q in ("shift", "E_sync", "F_free")}
    eff5["graph"] = {"F_free": ks["ba"]["F_free"][0] - ks["cm"]["F_free"][0]}
    out["D2-5"] = eff5
    v["claim_controls"] = (v["D2-2"] == "robust" and v["D2-4"] == "robust")
    v["claim_explained"] = (v["D2-1"] == "explained" or v["D2-3"] == "explained")
    out["verdicts"] = v
    (ROOT / "results" / "e81_d2_open_choices.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(v, indent=1))
    for k, o in fo.items():
        print(f"{k} eta_c {o['eta_c']:.4f} [{o['ci'][0]:.4f}, {o['ci'][1]:.4f}] V0 {o['V0']:.2f} V1/eq11 "
              f"{o['V1_eq11']:.3f} F_free {o['F_free'][0]:.3f} v5 {o['F_free_v5'][0]:.3f} cens {o['censored']}")
    for k, o in kf.items():
        print(f"{k} Kc {o['Kc']:.3f} KcA {o['KcA']:.3f} shift {o['shift']:.3f} E_sync {o['E_sync']:.3f} "
              f"F_free {o['F_free'][0]:.3f} [{o['F_free'][1]:.3f}, {o['F_free'][2]:.3f}]")
    for k, o in ks.items():
        print(f"sf {k} V0 {o['V0']:.4f} F_free {o['F_free'][0]:.3f} [{o['F_free'][1]:.3f}, {o['F_free'][2]:.3f}]")
    print(json.dumps(eff5, indent=1))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--analyze", action="store_true")
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()
    if a.check:
        r = check()
        print(json.dumps(r, indent=1))
        (ROOT / "results" / "e81_d2_check.json").write_text(json.dumps(r, indent=1))
    if a.run:
        run(a.workers)
    if a.analyze:
        analyze()
