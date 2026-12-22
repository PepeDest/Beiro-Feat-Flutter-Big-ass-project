"""Step PEm (docs/PEm.md): the 10 PEtab models that had fewer than 50 valid samples in PE and PEz, with a Markov chain
(MCMC) in place of the Gaussian samples.

The simulator, the nominal point, the reference condition, the prior and the labels are those of PE
(experiments/e85_pe_petab.py) with the linear system of PEz (experiments/e86_pez.py). Only the sampler is new:

- target: likelihood * the prior of PE (a Gaussian around the nominal point, sd = (upper - lower) / 4) inside the bounds;
- a random-walk Metropolis chain from the nominal point with three kinds of proposal: all directions of the adapted
  covariance (40 %), 1 to 5 of its eigenvectors (40 %), 1 to 5 eigenvectors of the first covariance, which comes from
  the Fisher information (20 %). The adapted covariance and the three step sizes change in the burn-in only;
- a proposal outside the bounds is rejected without a simulation, and it counts as a chain iteration.

    python experiments/e87_pem.py --test                  # PEm-t
    python experiments/e87_pem.py --run [--workers 3]     # the 10 models
    python experiments/e87_pem.py --analyze               # PEm-1, PEm-2, PEm-3, PEm-s
"""
import argparse, json, os, pathlib, pickle, sys, time, traceback
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import e85_pe_petab as P                      # noqa: E402
import e86_pez as Z                           # noqa: E402

OUT = P.ROOT / "cluster_out_pem"
RES = P.RES
N_SIM_TEST = 20000
# the fast models first, so that a stop of the PC loses little work
MODELS = ["Fiedler_BMCSystBiol2016", "Fujita_SciSignal2010", "Zheng_PNAS2012", "Weber_BMC2015", "Schwen_PONE2014",
          "Smith_BMCSystBiol2013", "Isensee_JCB2018", "Raimundez_PCB2020", "Alkan_SciSignal2018",
          "Lucarelli_CellSystems2018"]
SAVE_SEC = 300                                 # a checkpoint every 5 minutes. A restart continues the same chain
# PEm-t(b): (model, simulations). Blasi has "calm B" pathways and 8 sampled parameters, so a short chain is enough
TEST_MODELS = [("Boehm_JProteomeRes2014", N_SIM_TEST), ("Armistead_CellDeathDis2024", N_SIM_TEST),
               ("Blasi_CellSystems2016", 7000)]
N_SIM, N_ITER, SEC = 20000, 200000, 3 * 3600   # the chain stops at the first of the three limits
BURN = 0.4                                     # burn-in: this part of the simulations, iterations or time
ADAPT_EVERY = 100
MAX_BLOCK = 5
KIND_CUM = (0.4, 0.8, 1.0)                     # the three kinds of proposal
N_LAB = 200                                    # states of the chain that get labels
N_LAB_FIRST = 50                               # stop the labels if none of the first 50 is valid
ESS_MIN, RHAT_MAX, RHAT_FRAC = 50.0, 1.2, 0.9  # the convergence rule


# ---------------------------------------------------------------- the sampler
def run_chain(nlp, x0, f0, lb, ub, cov0, rng, n_sim_max=N_SIM, n_iter_max=N_ITER, sec=SEC, ckpt=None):
    """nlp(x) -> (minus log posterior, extra), inf for a failed simulation. Returns a dict: the visited states, the
    state index of each iteration, the end of the burn-in. ckpt: a file with the full state of the chain. If it exists,
    the chain continues from it (the same random numbers follow, so a stop does not change the result)."""
    d = len(x0)
    x, f = x0.copy(), f0[0]
    states, vals, extra = [x.copy()], [f], [f0[1]]
    idx = [0]

    def basis(c):
        e, V = np.linalg.eigh(0.5 * (c + c.T))
        return V * np.sqrt(np.clip(e, 1e-300, None))[None, :]

    H0 = basis(cov0)
    H = H0
    ls = np.zeros(3)                                          # log step sizes of the three kinds
    goal = (0.234, 0.35, 0.35)
    n_prop, n_acc = np.zeros(3, int), np.zeros(3, int)        # after the burn-in
    n_sim = n_fail = n_out = 0
    burn_iter = None
    el = 0.0

    def dump():
        tmp = ckpt.with_suffix(".tmp")
        with open(tmp, "wb") as fh:
            pickle.dump(dict(x=x, f=f, states=np.array(states), vals=vals, extra=extra, idx=np.array(idx, np.int32),
                             H=H, ls=ls, n_prop=n_prop, n_acc=n_acc, n_sim=n_sim, n_fail=n_fail, n_out=n_out,
                             burn_iter=burn_iter, el=el, rng=rng.bit_generator.state), fh)
        os.replace(tmp, ckpt)

    if ckpt is not None and ckpt.exists():
        c = pickle.loads(ckpt.read_bytes())
        x, f, vals, extra, H, ls = c["x"], c["f"], c["vals"], c["extra"], c["H"], c["ls"]
        states, idx = list(c["states"]), c["idx"].tolist()
        n_prop, n_acc, n_sim, n_fail, n_out = (c[k] for k in ("n_prop", "n_acc", "n_sim", "n_fail", "n_out"))
        burn_iter, el = c["burn_iter"], c["el"]
        rng.bit_generator.state = c["rng"]
    t_last, t_save = time.process_time(), time.time()
    while n_sim < n_sim_max and len(idx) < n_iter_max:
        now = time.process_time()                             # processor time: a sleep of the PC and the load from
        el += now - t_last                                    # other programs do not shorten the chain
        t_last = now
        if el >= sec:
            break
        if burn_iter is None and (n_sim >= BURN * n_sim_max or len(idx) >= BURN * n_iter_max or el >= BURN * sec):
            burn_iter = len(idx)
        kind = int(np.searchsorted(KIND_CUM, rng.random()))
        if kind == 0:
            k, sel = d, slice(None)
        else:
            k = int(rng.integers(1, min(MAX_BLOCK, d) + 1))
            sel = rng.choice(d, size=k, replace=False)
        y = x + np.exp(ls[kind]) * 2.38 / np.sqrt(k) * ((H0 if kind == 2 else H)[:, sel] @ rng.standard_normal(k))
        acc = 0.0
        if np.all(y >= lb) and np.all(y <= ub):
            n_sim += 1
            g, ex = nlp(y)
            if np.isfinite(g):
                acc = float(np.exp(min(0.0, f - g)))
            else:
                n_fail += 1
            if rng.random() < acc:
                x, f = y, g
                states.append(y.copy()); vals.append(g); extra.append(ex)
        else:
            n_out += 1
        moved = len(states) - 1 != idx[-1]
        idx.append(len(states) - 1)
        if burn_iter is None:
            n = len(idx)
            ls[kind] += min(0.5, 10.0 / np.sqrt(n)) * (acc - goal[kind])
            if n % ADAPT_EVERY == 0 and len(states) > 10:
                ii = np.array(idx[n // 2:])
                W = np.array([states[i] for i in ii])
                if len(np.unique(ii)) >= 5 * d:
                    H = basis(np.cov(W.T).reshape(d, d) + 1e-8 * np.diag(np.diag(cov0)))
        else:
            n_prop[kind] += 1; n_acc[kind] += int(moved)
        if ckpt is not None and time.time() - t_save > SAVE_SEC:
            dump(); t_save = time.time()
    if burn_iter is None:
        burn_iter = int(BURN * len(idx))
    if ckpt is not None:
        dump()
    return dict(states=np.array(states), vals=np.array(vals), extra=np.array(extra), idx=np.array(idx),
                burn=burn_iter, n_sim=n_sim, n_fail=n_fail, n_out=n_out, sec=el,
                acc_rate=(n_acc / np.maximum(n_prop, 1)).tolist(), log_step=ls.tolist())


def ess(v):
    """The effective sample size of a series (Geyer's initial positive sequence)."""
    v = np.asarray(v, float)
    n = len(v)
    v = v - v.mean()
    s2 = float(v @ v) / n
    if n < 8 or s2 <= 1e-300:
        return 0.0
    m = 1 << (2 * n - 1).bit_length()
    fv = np.fft.rfft(v, m)
    rho = np.fft.irfft(fv * np.conj(fv), m)[:n] / (n * s2)
    pair = rho[: 2 * (n // 2)].reshape(-1, 2).sum(axis=1)
    neg = np.nonzero(pair <= 0)[0]
    pair = pair[: neg[0]] if len(neg) else pair
    pair = np.minimum.accumulate(pair)
    tau = max(1.0, -1.0 + 2.0 * float(pair.sum()))
    return n / tau


def split_rhat(v):
    h = len(v) // 2
    a, b = np.asarray(v[:h], float), np.asarray(v[-h:], float)
    W = 0.5 * (a.var(ddof=1) + b.var(ddof=1))
    Bn = 0.5 * (a.mean() - b.mean()) ** 2
    if W <= 1e-300:
        return np.inf if Bn > 1e-300 else 1.0
    return float(np.sqrt((h - 1) / h + Bn / W))


def diagnostics(ch):
    ii = ch["idx"][ch["burn"]:]
    X, f = ch["states"][ii], ch["extra"][ii]
    e = np.array([ess(X[:, j]) for j in range(X.shape[1])])
    rh = np.array([split_rhat(X[:, j]) for j in range(X.shape[1])])
    o = dict(ess_nllh=ess(f), rhat_nllh=split_rhat(f), ess_median=float(np.median(e)), ess_min=float(e.min()),
             rhat_frac_ok=float(np.mean(rh <= RHAT_MAX)), rhat_max=float(rh.max()), n_post=len(ii))
    o["converged"] = bool(o["ess_nllh"] >= ESS_MIN and o["ess_median"] >= ESS_MIN and o["rhat_nllh"] <= RHAT_MAX
                          and o["rhat_frac_ok"] >= RHAT_FRAC)
    return o


# ---------------------------------------------------------------- one model
def _save(name, out, arrays):
    OUT.mkdir(exist_ok=True)
    np.savez_compressed(OUT / f"{name}.npz", **arrays)
    (OUT / f"{name}.json").write_text(json.dumps(out, indent=1, default=float))


def run_model(name, seed, n_sim=N_SIM, sec=SEC):
    from scipy.stats import chi2
    t0 = time.time()
    out = dict(model=name, seed=seed)
    OUT.mkdir(exist_ok=True)
    S = P.PetabSim(P.problem_yaml(name))
    x0 = S.scaled_nominal()
    th0 = S.theta_from_scaled(x0)
    h0, s0, ok0 = S.simulate(th0)
    err, nm, nr = P.reference_check(S, h0)
    out["ref_status"] = ("not_checked" if (err is None or nm < P.REF_FRAC * nr)
                         else ("pass" if err <= P.REF_TOL else "fail"))
    f0 = S.nllh(h0, s0)
    out["nllh0"] = f0
    ref, meas = P.reference_group(S), S.measured_species()
    L0 = Z.linear_system_z(S, th0, ref, meas)
    if isinstance(L0, str):
        out["status"] = L0; _save(name, out, {}); return out
    c0, b0, q0 = Z._labels_patched(L0)
    out.update(status="ok", rank=L0["rank"], r=L0["r"], n0=int(L0["n0"]), outputs=L0["out"], inputs=L0["inp"])
    # the Fisher information (the code of PE), for the first proposal covariance only
    samp, noise_only = P.sampled_parameters(S)
    pos = np.array([S.est.index(i) for i in samp])
    out["n_sampled"] = len(pos)
    lb, ub = S.scaled_bounds()
    w = 1.0 / s0
    g0 = S.transformed(h0)
    fin = np.isfinite(g0) & np.isfinite(w)
    Jm = np.zeros((int(fin.sum()), len(pos)))
    for c, j in enumerate(pos):
        dd = P.FD_STEP if S.scale[S.est[j]] in ("log10", "log") else P.FD_STEP * max(abs(x0[j]), 1.0)
        if x0[j] + dd > ub[j]:
            dd = -dd
        xp = x0.copy(); xp[j] += dd
        hp, _, _ = S.simulate(S.theta_from_scaled(xp))
        Jm[:, c] = (S.transformed(hp)[fin] - g0[fin]) / dd * w[fin]
    Jm = np.where(np.isfinite(Jm), Jm, 0.0)
    sd = (ub[pos] - lb[pos]) / P.PRIOR_DIV
    # in units of the prior sd, F + prior = J'J + 1 has all eigenvalues >= 1
    ev, V = np.linalg.eigh((Jm * sd).T @ (Jm * sd) + np.eye(len(pos)))
    half = sd[:, None] * V / np.sqrt(np.clip(ev, 1.0, None))[None, :]
    cov0 = half @ half.T
    out["prep_sec"] = time.time() - t0

    def nlp(y):
        z = x0.copy(); z[pos] = y
        h, s, ok = S.simulate(S.theta_from_scaled(z))
        if not ok or not np.all(np.isfinite(h[fin])):
            return np.inf, np.nan
        v = S.nllh(h, s)
        if not np.isfinite(v):
            return np.inf, np.nan
        return v + 0.5 * float(np.sum(((y - x0[pos]) / sd) ** 2)), v

    rng = np.random.default_rng([8701, seed])
    ch = run_chain(nlp, x0[pos].copy(), (f0, f0), lb[pos], ub[pos], cov0, rng, n_sim_max=n_sim, sec=sec,
                   ckpt=OUT / f"{name}_chain.pkl")
    dg = diagnostics(ch)
    out.update(dg)
    out.update(n_sim=ch["n_sim"], n_fail=ch["n_fail"], n_out=ch["n_out"], n_iter=len(ch["idx"]), burn=ch["burn"],
               acc_rate=ch["acc_rate"], log_step=ch["log_step"], sample_sec=ch["sec"],
               min_dnllh=float(ch["extra"].min() - f0),
               dnllh_threshold=0.5 * chi2.ppf(P.CHI2_Q, len(pos)))
    base = dict(c0=c0, b0=b0, q0=q0, x0=x0, pos=pos, lb=lb, ub=ub, states=ch["states"], nllh=ch["extra"],
                idx=ch["idx"])
    _save(name, out, base)                                    # the chain is safe before the labels start
    # the labels at N_LAB states, equal steps after the burn-in, in a random order
    n_it = len(ch["idx"])
    pick = np.unique(np.linspace(ch["burn"], n_it - 1, N_LAB).round().astype(int))
    order = rng.permutation(len(pick))
    m_, n_ = c0.shape
    Cs = np.zeros((len(pick), m_, n_), bool); Bs = np.zeros_like(Cs); Qs = np.zeros((len(pick), m_, n_), np.float32)
    st = ["not_done"] * len(pick)
    done = {}
    t1 = time.time()
    for cnt, k in enumerate(order):
        if cnt == N_LAB_FIRST and "ok" not in st:
            break
        si = int(ch["idx"][pick[k]])
        if si not in done:
            z = x0.copy(); z[pos] = ch["states"][si]
            L = Z.linear_system_z(S, S.theta_from_scaled(z), ref, meas)
            if not isinstance(L, str) and (L["out"] != L0["out"] or L["inp"] != L0["inp"]):
                L = "shape"
            done[si] = L if isinstance(L, str) else Z._labels_patched(L)
        if isinstance(done[si], str):
            st[k] = done[si]; continue
        Cs[k], Bs[k], Qs[k] = done[si]
        st[k] = "ok"
    out["sample_status"] = {s: st.count(s) for s in sorted(set(st))}
    out["n_acc"], out["n_distinct"], out["label_sec"] = len(pick), len(done), time.time() - t1
    out["sec"] = time.time() - t0
    D = ch["extra"][ch["idx"][pick]]
    _save(name, out, dict(base, Cs=Cs, Bs=Bs, Qs=Qs, ok=np.array([s == "ok" for s in st], bool), pick=pick,
                          X=ch["states"][ch["idx"][pick]], D=D - f0))
    return out


def _task(args):
    name, seed = args
    OUT.mkdir(exist_ok=True)
    jf = OUT / f"{name}.json"
    if jf.exists() and "sample_status" in json.loads(jf.read_text()):
        return None                                           # finished before a restart
    try:
        o = run_model(name, seed)
    except Exception as e:
        o = dict(model=name, status="error", error=f"{type(e).__name__}: {e}", tb=traceback.format_exc()[-1500:])
        (OUT / f"{name}.json").write_text(json.dumps(o, indent=1))
    with open(OUT / "progress.log", "a", encoding="utf-8") as fh:
        fh.write(f"{time.strftime('%H:%M:%S')} {name} {o.get('status')} sims={o.get('n_sim')} "
                 f"converged={o.get('converged')} labels={o.get('sample_status')} sec={o.get('sec', 0):.0f}\n")
    return o


# ---------------------------------------------------------------- the tables
def table(name, folder, keep=None):
    """The classes of PE for one model. keep: a mask of the samples (PEm-s)."""
    jf, nf = folder / f"{name}.json", folder / f"{name}.npz"
    if not jf.exists():
        return dict(model=name, status="missing")
    o = json.loads(jf.read_text())
    keys = ("status", "ref_status", "n0", "n_sampled", "n_sim", "n_fail", "n_out", "n_iter", "burn", "acc_rate",
            "min_dnllh", "ess_nllh", "ess_median", "ess_min", "rhat_nllh", "rhat_frac_ok", "rhat_max", "converged",
            "sample_status", "n_distinct", "prep_sec", "sample_sec", "label_sec", "sec", "error")
    row = dict(model=name, **{k: o.get(k) for k in keys})
    if o.get("status") != "ok" or not nf.exists():
        return row
    z = np.load(nf)
    c0, b0, q0 = z["c0"], z["b0"], z["q0"]
    row["n_path"], row["n_B0"] = int(c0.sum()), int((c0 & b0).sum())
    row["n_valid"] = 0
    if "Cs" not in z.files or len(z["Cs"]) == 0:
        return row
    ok = z["ok"].copy()
    if keep is not None:
        ok &= keep(z, o)
    Cs, Bs = z["Cs"][ok], z["Bs"][ok]
    row["n_valid"] = int(ok.sum())
    nv = Cs.sum(axis=0)
    fB = (Cs & Bs).sum(axis=0) / np.maximum(nv, 1)
    cls = np.full(c0.shape, "", dtype=object)
    cls[c0 & (nv < P.N_MIN)] = "too_few"
    sel = c0 & (nv >= P.N_MIN)
    cls[sel & (fB >= P.ROBUST_HI)] = "robust_B"
    cls[sel & (fB <= P.ROBUST_LO)] = "robust_A"
    cls[sel & (fB > P.ROBUST_LO) & (fB < P.ROBUST_HI)] = "depends"
    row["classes"] = {l: {k: int(((cls == k) & m).sum()) for k in ("robust_B", "robust_A", "depends", "too_few")}
                      for l, m in (("B0", c0 & b0), ("A0", c0 & ~b0))}
    rb = np.argwhere((cls == "robust_B") & (q0 >= P.CLEAR_Q))
    row["robust_clear_B"] = [dict(output=o["outputs"][i], input=o["inputs"][j], fB=float(fB[i, j]),
                                  q0=float(q0[i, j]), n=int(nv[i, j])) for i, j in rb]
    row["n_robust_clear_B"] = len(rb)
    row["_cls"] = cls
    return row


def region(z, o):
    """PEm-s: the samples inside the 95 % likelihood region around the best state of the chain."""
    return z["D"] <= (np.min(z["nllh"]) - o["nllh0"]) + o["dnllh_threshold"]


def counts(r):
    return bool(r.get("status") == "ok" and r.get("ref_status") == "pass" and r.get("converged")
                and r.get("n_valid", 0) >= P.N_MIN)


def analyze():
    rows = [table(m, OUT) for m in MODELS]
    sens = [table(m, OUT, region) for m in MODELS]
    for r, s in zip(rows, sens):
        r["counts"] = counts(r)
        a, b = r.pop("_cls", None), s.pop("_cls", None)
        r["region"] = dict(n_valid=s.get("n_valid"), classes=s.get("classes"), n_rcB=s.get("n_robust_clear_B"),
                           n_changed=int((a != b).sum()) if a is not None and b is not None else None)
    rc = sum(r.get("n_robust_clear_B", 0) for r in rows if r["counts"])
    n_counts = sum(r["counts"] for r in rows)
    v = "yes" if rc >= 1 else ("no" if n_counts else "no model counts")
    (RES / "e87_pem_results.json").write_text(json.dumps(dict(models=rows, n_models_count=n_counts, robust_clear_B=rc,
                                                              verdict_PEm1=v), indent=1, default=float))
    lines = [json.dumps({k: x for k, x in r.items() if k != "robust_clear_B"}, default=float) for r in rows]
    lines += [f"{r['model']} counts={r['counts']} {json.dumps(p)}" for r in rows for p in r.get("robust_clear_B", [])[:20]]
    lines.append(f"models that count: {n_counts}, robust and clear B: {rc}, PEm-1 verdict: {v}")
    (RES / "e87_pem_results.log").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


# ---------------------------------------------------------------- PEm-t
def test_synthetic():
    """12 parameters with known answer: 8 correlated Gaussian ones (sd from 1e-3 to 1), a bent pair (u, v + u^2), one
    Gaussian cut by its bounds, one flat between its bounds. The first covariance is wrong on purpose."""
    from scipy.stats import truncnorm
    rng = np.random.default_rng(8702)
    R = np.linalg.qr(rng.standard_normal((8, 8)))[0]
    sg = np.logspace(-3, 0, 8)
    Ci = R @ np.diag(1 / sg ** 2) @ R.T
    C = R @ np.diag(sg ** 2) @ R.T

    def nlp(x):
        u, v = x[8], x[9] - x[8] ** 2
        g = 0.5 * x[:8] @ Ci @ x[:8] + 0.5 * u ** 2 + 0.5 * (v / 0.3) ** 2 + 0.5 * x[10] ** 2
        return g, g

    lb = np.array([-20.0] * 10 + [0.5, -1.0]); ub = np.array([20.0] * 10 + [4.0, 2.0])
    x0 = np.zeros(12); x0[10] = 1.0
    cov0 = np.diag(np.r_[np.diag(C), 1, 1, 1, 1]) * 0.1 + 1e-9 * np.eye(12)
    ch = run_chain(nlp, x0, nlp(x0), lb, ub, cov0, rng, sec=1e9)
    X = ch["states"][ch["idx"][ch["burn"]:]]
    mu = np.r_[np.zeros(9), 1.0, truncnorm.mean(0.5, 4.0), 0.5]
    sd = np.r_[np.sqrt(np.diag(C)), 1.0, np.sqrt(0.09 + 2.0), truncnorm.std(0.5, 4.0), 3 / np.sqrt(12)]
    e = np.array([ess(X[:, j]) for j in range(12)])
    zmean = np.abs(X.mean(0) - mu) / (sd / np.sqrt(e))
    rsd = X.std(0) / sd
    # the smallest direction of the Gaussian block, which a poor proposal misses
    small = float((X[:, :8] @ R[:, 0]).std() / sg[0])
    o = dict(ess=e.tolist(), z_mean=zmean.tolist(), sd_ratio=rsd.tolist(), small_dir_sd_ratio=small,
             n_sim=ch["n_sim"], acc_rate=ch["acc_rate"], diag=diagnostics(ch))
    o["pass"] = bool(np.all(zmean <= 4) and np.all(np.abs(rsd - 1) <= 0.25) and abs(small - 1) <= 0.25
                     and o["diag"]["converged"])
    return o


def test_b(name, n_sim):
    """No pathway may change from robust B to robust A or back between PE and the chain."""
    global OUT
    keep, OUT = OUT, P.ROOT / "cluster_out_pem_test"
    o = run_model(name, P.MODELS.index(name), n_sim=n_sim)
    a, b = table(name, OUT), table(name, P.ROOT / "cluster_out_pe")
    OUT = keep
    ca, cb = a.pop("_cls"), b.pop("_cls")
    opp = int((((ca == "robust_B") & (cb == "robust_A")) | ((ca == "robust_A") & (cb == "robust_B"))).sum())
    return dict(model=name, n_sim=o["n_sim"], converged=o["converged"], n_valid=a["n_valid"], classes=a["classes"],
                classes_PE=b["classes"], n_rcB=a["n_robust_clear_B"], n_rcB_PE=b["n_robust_clear_B"], opposite=opp,
                changed=int((ca != cb).sum()), sec=o["sec"], ess_nllh=o["ess_nllh"], ess_median=o["ess_median"],
                rhat_max=o["rhat_max"], acc_rate=o["acc_rate"], min_dnllh=o["min_dnllh"], n_out=o["n_out"],
                n_fail=o["n_fail"])


def test():
    from multiprocessing import Pool
    with Pool(3) as pool:
        ra = pool.apply_async(test_synthetic)
        rows = pool.starmap(test_b, TEST_MODELS, chunksize=1)
        out = dict(a=ra.get(), b=rows)
    out["b_pass"] = all(r["converged"] and r["n_valid"] >= P.N_MIN and r["opposite"] == 0 for r in rows)
    out["pass"] = bool(out["a"]["pass"] and out["b_pass"])
    RES.mkdir(exist_ok=True)
    (RES / "e87_pem_test.json").write_text(json.dumps(out, indent=1, default=float))
    for r in rows:
        print(json.dumps(r))
    print("PEm-t", out["a"]["pass"], out["b_pass"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--models", default="")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--analyze", action="store_true")
    a = ap.parse_args()
    if a.test:
        test()
    if a.run:
        names = [m for m in a.models.split(",") if m] or MODELS
        jobs = [(n, P.MODELS.index(n)) for n in names]
        from multiprocessing import Pool
        with Pool(a.workers, maxtasksperchild=1) as pool:
            for _ in pool.imap_unordered(_task, jobs):
                pass
    if a.analyze:
        analyze()


if __name__ == "__main__":
    main()
