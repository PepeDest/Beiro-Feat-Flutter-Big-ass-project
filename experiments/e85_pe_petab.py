"""Step PE (docs/PE.md): does the label "calm B" stay the same for all the parameters that the measured data permit?

For each model of the PEtab benchmark collection (fixed commit, list MODELS): the nominal (best-fit) parameters, the
Fisher information from the measured data, parameter samples from a Gaussian with that information (plus a broad prior
from the parameter bounds), a filter on the true likelihood, then the K1 calm label of every pathway
(reaction flux -> measured species) at the nominal point and at every accepted sample.

    python experiments/e85_pe_petab.py --check                 # PE-t(a): the simulator against simulations.tsv
    python experiments/e85_pe_petab.py --run [--models A,B] [--workers 3]
    python experiments/e85_pe_petab.py --analyze               # the verdicts of PE-1, PE-2, PE-3
"""
import argparse, json, math, os, pathlib, sys, time, traceback
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from e85_pe_sim import PetabSim, reference_check, SS_TOL           # noqa: E402

COMMIT = "49900951a5594a757ad5e651684c7f0a59272881"
ZIP_SHA256 = "ed41c4d001e3dad3e97cb6e59c4d2dd8751a7d53116865eade4131f50612ddff"
BASE = ROOT / "data_open" / "petab" / "extract" / f"petab-benchmark-problems-{COMMIT}" / "problems"
OUT = ROOT / "cluster_out_pe"
RES = ROOT / "results"

# the 35 problems minus Froehlich (4375 parameters, 9570 conditions) and the 9 models of epidemics and cell
# populations (the list is fixed in docs/PE.md before the run)
EXCLUDED = ["Froehlich_CellSystems2018", "Bertozzi_PNAS2020", "Crauste_CellSystems2017", "Giordano_Nature2020",
            "Liu_IFACPapersOnLine2025", "Okuonghae_ChaosSolitonsFractals2020", "Oliveira_NatCommun2021",
            "Perelson_Science1996", "Rahman_MBS2016", "Zhao_QuantBiol2020"]
MODELS = ["Alkan_SciSignal2018", "Armistead_CellDeathDis2024", "Bachmann_MSB2011", "Beer_MolBioSystems2014",
          "Blasi_CellSystems2016", "Boehm_JProteomeRes2014", "Borghans_BiophysChem1997", "Brannmark_JBC2010",
          "Bruno_JExpBot2016", "Chen_MSB2009", "Elowitz_Nature2000", "Fiedler_BMCSystBiol2016",
          "Fujita_SciSignal2010", "Isensee_JCB2018", "Lang_PLOSComputBiol2024", "Laske_PLOSComputBiol2019",
          "Lucarelli_CellSystems2018", "Raia_CancerResearch2011", "Raimundez_PCB2020", "SalazarCavazos_MBoC2020",
          "Schwen_PONE2014", "Smith_BMCSystBiol2013", "Sneyd_PNAS2002", "Weber_BMC2015", "Zheng_PNAS2012"]

REF_TOL, REF_FRAC = 1e-2, 0.5              # PE-t(a)
FD_STEP = 1e-3                             # central differences in the scaled parameters (relative for lin scale)
PRIOR_DIV = 4.0                            # prior sd = (upper - lower) / 4 in the scaled parameters
CHI2_Q = 0.95
N_ACC, N_SIM_MAX, N_DRAW_MAX = 200, 1000, 20000
SAMPLE_SEC = 7200                          # at most 2 h of sampling for one model
N_MIN = 50                                 # fewest valid samples for a verdict
ROBUST_HI, ROBUST_LO = 0.95, 0.05
CLEAR_Q = 1e-3                             # PE-1: the smaller sign part of K at least 1e-3 of max |K|
# the K1 settings (experiments/e42_k1_biomodels.py)
REAL_X = np.linspace(-4, 4, 2001)
COUPLE_TOL, SIGN_TOL, STAB_TOL, NEG_TOL = 1e-9, 1e-8, 1e-9, 1e-9
JAC_STEP, RANK_TOL = 1e-6, 1e-10


def problem_yaml(name):
    return BASE / name / "v1" / "problem.yaml"


# ---------------------------------------------------------------- the linear system at the reference condition
def reference_group(S):
    """The pre-equilibration condition used most often, else the simulation condition with most measurement rows."""
    pre = [g for g in S.groups if g["pre"]]
    if pre:
        cnt = {}
        for g in pre:
            cnt[g["pre"]] = cnt.get(g["pre"], 0) + len(g["rows"])
        cid = sorted(cnt, key=lambda c: (-cnt[c], c))[0]
        g = [g for g in pre if g["pre"] == cid][0]
        return dict(cond=cid, map=g["map"][0], kind="preequilibration")
    g = sorted(S.groups, key=lambda g: (-len(g["rows"]), g["sim"]))[0]
    return dict(cond=g["sim"], map=g["map"][1], kind="simulation")


def linear_system(S, th, ref, meas):
    """The steady state at the reference condition (long simulation, then the solver), the reduced Jacobian, and the
    pathways of family II (reaction flux -> measured species). Returns a dict or a status string."""
    rr = S.rr
    S._reset()
    S._apply(ref["map"], None, th, False)
    S.reinit()
    S._apply(ref["map"], None, th, False)
    S._apply_species_only(ref["cond"], th)
    res = S.steady()
    if not np.isfinite(res) or res > SS_TOL:
        return "no_steady_state"
    m = rr.model
    all_ids = list(m.getFloatingSpeciesIds())
    ruled = set(rr.getAssignmentRuleIds()) | set(rr.getRateRuleIds())
    sidx = np.array([i for i, s in enumerate(all_ids) if s not in ruled], dtype=int)
    ids = [all_ids[i] for i in sidx]
    if len(ids) < 2:
        return "size"
    x = np.array(m.getFloatingSpeciesConcentrations())[sidx]
    if np.min(x) < -NEG_TOL * max(1.0, float(np.max(np.abs(x)))):
        return "negative"
    setx = lambda xx: m.setFloatingSpeciesConcentrations(sidx, np.asarray(xx, float))
    f = lambda xx: (setx(xx), np.array(m.getFloatingSpeciesConcentrationRates())[sidx])[1]
    n = len(ids)
    J = np.zeros((n, n))
    for j in range(n):
        h = JAC_STEP * max(abs(x[j]), 1e-9)
        xp, xm = x.copy(), x.copy(); xp[j] += h; xm[j] -= h
        J[:, j] = (f(xp) - f(xm)) / (2 * h)
    setx(x)
    N = rr.getFullStoichiometryMatrix()
    rows = [list(N.rownames).index(i) for i in ids]
    vol = np.array(m.getCompartmentVolumes())
    vi = np.array([vol[m.getCompartmentIndexForFloatingSpecies(int(i))] for i in sidx])
    Nc = np.array(N)[rows] / vi[:, None]
    U, sv, _ = np.linalg.svd(Nc, full_matrices=False)
    rank = int(np.sum(sv > RANK_TOL * (sv[0] if len(sv) else 0)))
    if rank == 0:
        return "no_dynamics"
    Q = U[:, :rank]
    A = Q.T @ J @ Q
    ev = np.linalg.eigvals(A)
    r = float(np.exp(np.mean(np.log(np.abs(ev)))))
    if not np.max(ev.real) < -STAB_TOL * r:
        return "unstable"
    mrow = [ids.index(s) for s in meas if s in ids]
    if not mrow:
        return "no_measured_state"
    C = Q[mrow]
    B = Q.T @ Nc
    return dict(A=A, B=B, C=C, r=r, rank=rank, out=[ids[i] for i in mrow], inp=list(N.colnames), ss_res=res)


def labels(L):
    """The K1 calm label (Corollary 4.1d) on the real grid, the coupled test, and the size of the smaller sign part."""
    A, B, C, r = L["A"], L["B"], L["C"], L["r"]
    k = A.shape[0]
    lam = r * 10.0 ** REAL_X
    K = np.empty((len(lam), C.shape[0], B.shape[1]))
    I = np.eye(k)
    for i, s in enumerate(lam):
        Y = np.linalg.solve((s * I - A).T, C.T)          # (k, m)
        K[i] = Y.T @ B
    mx = np.max(np.abs(K), axis=0)
    coupled = mx > COUPLE_TOL * np.linalg.norm(C, axis=1)[:, None] * np.linalg.norm(B, axis=0)[None, :] / r
    big = np.abs(K) > SIGN_TOL * mx
    sg = np.where(big, np.sign(K), 0.0)
    calmB = (np.max(sg, axis=0) > 0) & (np.min(sg, axis=0) < 0)
    pos, neg = np.max(np.clip(K, 0, None), axis=0), np.max(np.clip(-K, 0, None), axis=0)
    q = np.minimum(pos, neg) / np.maximum(mx, 1e-300)
    return coupled, calmB, q


# ---------------------------------------------------------------- one model
def sampled_parameters(S):
    """The estimated parameters that act on the model or on the observables. Parameters that appear only in the noise
    stay at their nominal values."""
    import re
    noise_only = set()
    used_obs = set()
    for o in S.obs.values():
        used_obs |= {str(s) for s in o["fo"].free_symbols}
    noise_syms = set()
    for o in S.obs.values():
        noise_syms |= {str(s) for s in o["fn"].free_symbols}
    for v in S.mdf.observableParameters.dropna():
        used_obs |= {str(x) for x in str(v).split(";")}
    model_vals = set()
    for mp in S.maps:
        for d in (mp[0], mp[1]):
            for k, v in d.items():
                if isinstance(v, str) and not (k.startswith("noiseParameter") or k.startswith("observableParameter")):
                    model_vals.add(v)
    for d in S.cond_species.values():
        model_vals |= {v for v in d.values() if isinstance(v, str)}
    nz = set()
    for v in S.mdf.noiseParameters.dropna():
        nz |= {str(x).strip() for x in str(v).split(";")}
    for i in S.est:
        if (i in noise_syms or i in nz) and i not in used_obs and i not in model_vals:
            noise_only.add(i)
    return [i for i in S.est if i not in noise_only], sorted(noise_only)


def run_model(name, seed):
    t0 = time.time()
    out = dict(model=name, seed=seed)
    S = PetabSim(problem_yaml(name))
    out["n_events"] = S.n_events
    x0 = S.scaled_nominal()
    th0 = S.theta_from_scaled(x0)
    h0, s0, ok0 = S.simulate(th0)
    out["sim_ok"] = bool(ok0 and np.all(np.isfinite(h0)))
    err, nm, nr = reference_check(S, h0)
    out["ref_err"], out["ref_rows"], out["rows"] = err, nm, nr
    if err is None or nm < REF_FRAC * nr:
        out["ref_status"] = "not_checked"
    else:
        out["ref_status"] = "pass" if err <= REF_TOL else "fail"
    f0 = S.nllh(h0, s0)
    out["nllh0"] = f0
    meas = S.measured_species()
    out["measured_species"] = meas
    ref = reference_group(S)
    out["reference"] = dict(cond=ref["cond"], kind=ref["kind"])
    L0 = linear_system(S, th0, ref, meas)
    if isinstance(L0, str):
        out["status"] = L0
        out["sec"] = time.time() - t0
        _save(name, out, {})
        return out
    c0, b0, q0 = labels(L0)
    out.update(status="ok", rank=L0["rank"], r=L0["r"], outputs=L0["out"], inputs=L0["inp"])
    if not out["sim_ok"] or out["ref_status"] == "fail":
        out["status"] = "simulator"
        out["sec"] = time.time() - t0
        _save(name, out, dict(c0=c0, b0=b0, q0=q0))
        return out
    # Fisher information of the sampled parameters
    samp, noise_only = sampled_parameters(S)
    out["n_est"], out["n_sampled"], out["noise_only"] = len(S.est), len(samp), noise_only
    pos = [S.est.index(i) for i in samp]
    lb, ub = S.scaled_bounds()
    w = 1.0 / s0
    g0 = S.transformed(h0)
    fin = np.isfinite(g0) & np.isfinite(w)
    Jm = np.zeros((int(fin.sum()), len(pos)))
    for c, j in enumerate(pos):                      # forward differences (one simulation for each parameter)
        d = FD_STEP if S.scale[S.est[j]] in ("log10", "log") else FD_STEP * max(abs(x0[j]), 1.0)
        if x0[j] + d > ub[j]:
            d = -d
        xp = x0.copy(); xp[j] += d
        hp, _, _ = S.simulate(S.theta_from_scaled(xp))
        Jm[:, c] = (S.transformed(hp)[fin] - g0[fin]) / d * w[fin]
    Jm = np.where(np.isfinite(Jm), Jm, 0.0)
    F = Jm.T @ Jm
    sd = (ub[pos] - lb[pos]) / PRIOR_DIV
    P = np.diag(1.0 / sd ** 2)
    ev, V = np.linalg.eigh(F + P)
    cov_half = V / np.sqrt(ev)[None, :]
    out["fisher_eig"] = [float(v) for v in np.sort(np.linalg.eigvalsh(F))[::-1][:5]]
    from scipy.stats import chi2
    thr = 0.5 * chi2.ppf(CHI2_Q, len(pos))
    out["dnllh_threshold"] = thr
    rng = np.random.default_rng([8501, seed])
    acc_x, acc_d, n_sim, n_draw = [], [], 0, 0
    t_s = time.time()
    while (len(acc_x) < N_ACC and n_sim < N_SIM_MAX and n_draw < N_DRAW_MAX
           and time.time() - t_s < SAMPLE_SEC):
        n_draw += 1
        z = x0.copy()
        z[pos] = x0[pos] + cov_half @ rng.standard_normal(len(pos))
        if np.any(z[pos] < lb[pos]) or np.any(z[pos] > ub[pos]):
            continue
        n_sim += 1
        hz, sz, okz = S.simulate(S.theta_from_scaled(z))
        if not okz or not np.all(np.isfinite(hz[fin])):
            continue
        d = S.nllh(hz, sz) - f0
        if np.isfinite(d) and d <= thr:
            acc_x.append(z); acc_d.append(d)
    out.update(n_draw=n_draw, n_sim=n_sim, n_acc=len(acc_x), min_dnllh=(min(acc_d) if acc_d else None),
               sample_sec=time.time() - t_s)
    # labels at the samples
    m_, n_ = c0.shape
    Cs = np.zeros((len(acc_x), m_, n_), bool); Bs = np.zeros_like(Cs); Qs = np.zeros((len(acc_x), m_, n_), np.float32)
    st = []
    for k, z in enumerate(acc_x):
        L = linear_system(S, S.theta_from_scaled(z), ref, meas)
        if isinstance(L, str):
            st.append(L); continue
        if L["out"] != L0["out"] or L["inp"] != L0["inp"]:
            st.append("shape"); continue
        c, b, q = labels(L)
        Cs[k], Bs[k], Qs[k] = c, b, q
        st.append("ok")
    out["sample_status"] = {s: st.count(s) for s in sorted(set(st))}
    out["sec"] = time.time() - t0
    _save(name, out, dict(c0=c0, b0=b0, q0=q0, Cs=Cs, Bs=Bs, Qs=Qs, ok=np.array([s == "ok" for s in st], bool),
                          X=np.array(acc_x), D=np.array(acc_d), x0=x0))
    return out


def _save(name, out, arrays):
    OUT.mkdir(exist_ok=True)
    np.savez_compressed(OUT / f"{name}.npz", **arrays)
    (OUT / f"{name}.json").write_text(json.dumps(out, indent=1, default=float))


def _task(args):
    name, seed = args
    OUT.mkdir(exist_ok=True)
    try:
        o = run_model(name, seed)
    except Exception as e:
        o = dict(model=name, status="error", error=f"{type(e).__name__}: {e}", tb=traceback.format_exc()[-1500:])
        OUT.mkdir(exist_ok=True)
        (OUT / f"{name}.json").write_text(json.dumps(o, indent=1))
    with open(OUT / "progress.log", "a", encoding="utf-8") as fh:
        fh.write(f"{time.strftime('%H:%M:%S')} {name} {o.get('status')} acc={o.get('n_acc')} "
                 f"sec={o.get('sec', 0):.0f}\n")
    return o


# ---------------------------------------------------------------- the check PE-t(a) alone
def check():
    rows = []
    for name in MODELS:
        t0 = time.time()
        S = PetabSim(problem_yaml(name))
        th = S.theta_from_scaled(S.scaled_nominal())
        h, s, ok = S.simulate(th)
        err, nm, nr = reference_check(S, h)
        st = "not_checked" if (err is None or nm < REF_FRAC * nr) else ("pass" if err <= REF_TOL else "fail")
        rows.append(dict(model=name, sim_ok=bool(ok), ref_err=err, ref_rows=nm, rows=nr, status=st,
                         sec=time.time() - t0))
        print(f"{name:30s} {st:12s} err={err} rows={nm}/{nr} {time.time() - t0:.1f}s", flush=True)
    RES.mkdir(exist_ok=True)
    (RES / "e85_pe_check.json").write_text(json.dumps(rows, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--models", default="")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--analyze", action="store_true")
    a = ap.parse_args()
    if a.check:
        check()
    if a.run:
        names = [m for m in a.models.split(",") if m] or MODELS
        jobs = [(n, MODELS.index(n)) for n in names]
        if a.workers <= 1:
            for j in jobs:
                _task(j)
        else:
            from multiprocessing import Pool
            with Pool(a.workers, maxtasksperchild=1) as pool:
                for _ in pool.imap_unordered(_task, jobs):
                    pass
    if a.analyze:
        from e85_pe_analyze import analyze
        analyze()


if __name__ == "__main__":
    if os.name == "nt":
        import multiprocessing
        multiprocessing.freeze_support()
    main()
