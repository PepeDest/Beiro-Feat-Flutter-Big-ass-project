"""Step PEz (docs/PEz.md): the 9 PEtab models that PE removed with the stability rule of K1, with a rule that first
removes the directions with eigenvalue 0 (the "centre" of A).

The code of PE (experiments/e85_pe_petab.py) does all the work: the simulator, the nominal point, the reference
condition, the steady state, the Fisher information, the samples, the filter. This file changes only two functions of
PE, the linear system and the labels:

- the eigenvalues of A with |ev| <= ZERO_TOL * max|ev| form the centre. An ordered real Schur form and a Sylvester
  equation split A into a stable block A_s and a centre block A_0, with B and C split in the same way;
- a pathway is an "integrator" if the centre adds to its transfer function:
  max_k |C_0 (A_0 / r_s)^k B_0| > CENTER_TOL * |C_i| |B_j| for k = 0 .. n_0 - 1. An integrator pathway does not count
  (it is not "coupled");
- the stability rule of K1 applies to A_s (real parts below -STAB_TOL * r_s, r_s = geometric mean of |eig(A_s)|);
- the label of K1 comes from the full system C (lam I - A)^-1 B on the grid lam = r_s 10^x. For a pathway that is not an
  integrator this is the same as C_s (lam I - A_s)^-1 B_s.

    python experiments/e86_pez.py --test                  # PEz-t
    python experiments/e86_pez.py --run [--workers 3]     # the 9 models
    python experiments/e86_pez.py --analyze               # PEz-1, PEz-2, PEz-3, PEz-s
"""
import argparse, json, sys, time, traceback
import numpy as np
import scipy.linalg as sl

import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import e85_pe_petab as P                      # noqa: E402

OUT = P.ROOT / "cluster_out_pez"
RES = P.RES
MODELS = ["Alkan_SciSignal2018", "Beer_MolBioSystems2014", "Bruno_JExpBot2016", "Isensee_JCB2018",
          "Lucarelli_CellSystems2018", "Raia_CancerResearch2011", "Raimundez_PCB2020", "Schwen_PONE2014",
          "Smith_BMCSystBiol2013"]
PE_OK = ["Armistead_CellDeathDis2024", "Bachmann_MSB2011", "Blasi_CellSystems2016", "Boehm_JProteomeRes2014",
         "Brannmark_JBC2010", "SalazarCavazos_MBoC2020"]
ZERO_TOL = 1e-8
CENTER_TOL = 1e-8
SENS = [(1e-6, 1e-8), (1e-10, 1e-8), (1e-8, 1e-6), (1e-8, 1e-10)]      # PEz-s: (ZERO_TOL, CENTER_TOL)

TOLS = dict(zero=ZERO_TOL, center=CENTER_TOL)
NOMINAL = {}                                         # the first linear system of a process (the nominal point)


def split_centre(A, B, C, zero_tol, center_tol):
    """Split (A, B, C) into a stable part and a centre part. Returns a dict or a status string."""
    ev = np.linalg.eigvals(A)
    emax = float(np.max(np.abs(ev)))
    thr = zero_tol * emax
    n0 = int(np.sum(np.abs(ev) <= thr))
    ns = A.shape[0] - n0
    if ns == 0:
        return "all_centre"
    T, U, sdim = sl.schur(A, output="real", sort=lambda x, y: abs(complex(x, y)) > thr)
    if sdim != ns:
        return "schur"
    T11, T12, T22 = T[:ns, :ns], T[:ns, ns:], T[ns:, ns:]
    evs = np.linalg.eigvals(T11)
    rs = float(np.exp(np.mean(np.log(np.abs(evs)))))
    if not np.max(evs.real) < -P.STAB_TOL * rs:
        return "unstable"
    UB, CU = U.T @ B, C @ U
    if n0 == 0:
        Bs, Cs = UB, CU
        integ = np.zeros((C.shape[0], B.shape[1]), bool)
    else:
        X = sl.solve_sylvester(T11, -T22, -T12)      # T11 X - X T22 = -T12
        Bs = UB[:ns] - X @ UB[ns:]
        B0 = UB[ns:]
        Cs = CU[:, :ns]
        C0 = CU[:, :ns] @ X + CU[:, ns:]
        scale = np.linalg.norm(C, axis=1)[:, None] * np.linalg.norm(B, axis=0)[None, :]
        M = np.zeros_like(scale)
        Ak = np.eye(n0)
        for _ in range(n0):
            M = np.maximum(M, np.abs(C0 @ Ak @ B0))
            Ak = Ak @ (T22 / rs)
        integ = M > center_tol * scale
    return dict(A=T11, B=Bs, C=Cs, r=rs, n0=n0, integ=integ)


def _linear_system_nostab(S, th, ref, meas):
    """The steady state at the reference condition (long simulation, then the solver), the reduced Jacobian, and the
    pathways of family II (reaction flux -> measured species). Returns a dict or a status string."""
    rr = S.rr
    S._reset()
    S._apply(ref["map"], None, th, False)
    S.reinit()
    S._apply(ref["map"], None, th, False)
    S._apply_species_only(ref["cond"], th)
    res = S.steady()
    if not np.isfinite(res) or res > P.SS_TOL:
        return "no_steady_state"
    m = rr.model
    all_ids = list(m.getFloatingSpeciesIds())
    ruled = set(rr.getAssignmentRuleIds()) | set(rr.getRateRuleIds())
    sidx = np.array([i for i, s in enumerate(all_ids) if s not in ruled], dtype=int)
    ids = [all_ids[i] for i in sidx]
    if len(ids) < 2:
        return "size"
    x = np.array(m.getFloatingSpeciesConcentrations())[sidx]
    if np.min(x) < -P.NEG_TOL * max(1.0, float(np.max(np.abs(x)))):
        return "negative"
    setx = lambda xx: m.setFloatingSpeciesConcentrations(sidx, np.asarray(xx, float))
    f = lambda xx: (setx(xx), np.array(m.getFloatingSpeciesConcentrationRates())[sidx])[1]
    n = len(ids)
    J = np.zeros((n, n))
    for j in range(n):
        h = P.JAC_STEP * max(abs(x[j]), 1e-9)
        xp, xm = x.copy(), x.copy(); xp[j] += h; xm[j] -= h
        J[:, j] = (f(xp) - f(xm)) / (2 * h)
    setx(x)
    N = rr.getFullStoichiometryMatrix()
    rows = [list(N.rownames).index(i) for i in ids]
    vol = np.array(m.getCompartmentVolumes())
    vi = np.array([vol[m.getCompartmentIndexForFloatingSpecies(int(i))] for i in sidx])
    Nc = np.array(N)[rows] / vi[:, None]
    U, sv, _ = np.linalg.svd(Nc, full_matrices=False)
    rank = int(np.sum(sv > P.RANK_TOL * (sv[0] if len(sv) else 0)))
    if rank == 0:
        return "no_dynamics"
    Q = U[:, :rank]
    A = Q.T @ J @ Q
    r = None                                         # PEz: no stability test here (split_centre does it)
    mrow = [ids.index(s) for s in meas if s in ids]
    if not mrow:
        return "no_measured_state"
    C = Q[mrow]
    B = Q.T @ Nc
    return dict(A=A, B=B, C=C, r=r, rank=rank, out=[ids[i] for i in mrow], inp=list(N.colnames), ss_res=res)


def linear_system_z(S, th, ref, meas):
    """The linear system of PE (a copy of its code without the stability test), then the split of the centre."""
    L = _linear_system_nostab(S, th, ref, meas)
    if isinstance(L, str):
        return L
    s = split_centre(L["A"], L["B"], L["C"], TOLS["zero"], TOLS["center"])
    if isinstance(s, str):
        return s
    # the label uses the full system: for a pathway that is not an integrator, the centre adds nothing to K, and the
    # full system avoids the round-off of the Schur form in badly conditioned A (found in the code check, Bachmann)
    L2 = dict(L, r=s["r"], n0=s["n0"], integ=s["integ"], full=(L["A"], L["B"], L["C"]))
    if not NOMINAL:
        NOMINAL.update(L2)
    return L2


_orig_labels = P.labels


def _labels_patched(L):
    if "integ" in L:
        c, b, q = _orig_labels(L)
        return c & ~L["integ"], b, q
    return _orig_labels(L)


def install():
    P.OUT = OUT
    P.linear_system = linear_system_z
    P.labels = _labels_patched


def _task(args):
    name, seed = args
    install()
    OUT.mkdir(exist_ok=True)
    try:
        o = P.run_model(name, seed)
        if NOMINAL:
            c, b, q = _orig_labels(NOMINAL)
            o.update(n0=int(NOMINAL["n0"]), n_integrator0=int(NOMINAL["integ"].sum()), n_integrator_coupled0=int((c & NOMINAL["integ"]).sum()),
                     n_coupled_full0=int(c.sum()))
            (OUT / f"{name}.json").write_text(json.dumps(o, indent=1, default=float))
            np.savez_compressed(OUT / f"{name}_nominal.npz", A=NOMINAL["full"][0], B=NOMINAL["full"][1],
                                C=NOMINAL["full"][2])
    except Exception as e:
        o = dict(model=name, status="error", error=f"{type(e).__name__}: {e}", tb=traceback.format_exc()[-1500:])
        (OUT / f"{name}.json").write_text(json.dumps(o, indent=1))
    with open(OUT / "progress.log", "a", encoding="utf-8") as fh:
        fh.write(f"{time.strftime('%H:%M:%S')} {name} {o.get('status')} n0={o.get('n0')} acc={o.get('n_acc')} "
                 f"sec={o.get('sec', 0):.0f}\n")
    return o


# ---------------------------------------------------------------- PEz-t
def test():
    out = {}
    # (a) a synthetic system: K of the full system = K_s + centre part, and the integrator test
    rng = np.random.default_rng(8601)
    ks, k0 = 6, 3
    As = -np.diag(rng.uniform(0.5, 5, ks)) + 0.3 * rng.standard_normal((ks, ks))
    A = np.zeros((ks + k0, ks + k0)); A[:ks, :ks] = As; A[:ks, ks:] = rng.standard_normal((ks, k0))
    R = np.linalg.qr(rng.standard_normal((ks + k0, ks + k0)))[0]
    B = rng.standard_normal((ks + k0, 4)); B[ks:, 0] = 0          # input 0 does not drive the centre
    C = rng.standard_normal((3, ks + k0))
    Ar, Br, Cr = R @ A @ R.T, R @ B, C @ R.T
    s = split_centre(Ar, Br, Cr, ZERO_TOL, CENTER_TOL)
    lam = s["r"] * 10.0 ** np.linspace(-2, 2, 41)
    err = 0.0
    for x in lam:
        Kf = Cr @ np.linalg.solve(x * np.eye(ks + k0) - Ar, Br)
        Ks = s["C"] @ np.linalg.solve(x * np.eye(ks) - s["A"], s["B"])
        err = max(err, float(np.max(np.abs(Kf[:, 0] - Ks[:, 0])) / np.max(np.abs(Kf[:, 0]))))
    out["a_err_input0"] = err
    out["a_integ"] = s["integ"].tolist()
    out["a_n0"] = s["n0"]
    out["a_pass"] = bool(err < 1e-8 and s["n0"] == k0 and not s["integ"][:, 0].any() and s["integ"][:, 1:].all())
    # (b) the 6 models that PE kept: no centre, and the same labels at the nominal point as PE
    rows = []
    for name in PE_OK:
        S = P.PetabSim(P.problem_yaml(name))
        th = S.theta_from_scaled(S.scaled_nominal())
        ref = P.reference_group(S)
        meas = S.measured_species()
        NOMINAL.clear()
        L = linear_system_z(S, th, ref, meas)
        z = np.load(P.ROOT / "cluster_out_pe" / f"{name}.npz")
        if isinstance(L, str):
            rows.append(dict(model=name, status=L, same=False)); continue
        c, b, q = _labels_patched(L)
        same = bool(np.array_equal(c, z["c0"]) and np.array_equal(b & c, z["b0"] & z["c0"]))
        rows.append(dict(model=name, n0=int(L["n0"]), same=same, n_diff_coupled=int((c != z["c0"]).sum()),
                         n_diff_B=int(((b & c) != (z["b0"] & z["c0"])).sum()),
                         max_dq=float(np.max(np.abs(q - z["q0"])[c])) if c.any() else 0.0))
        print(rows[-1], flush=True)
    out["b"] = rows
    out["b_pass"] = all(r.get("same") for r in rows)
    RES.mkdir(exist_ok=True)
    (RES / "e86_pez_test.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "b"}, indent=1))


# ---------------------------------------------------------------- PEz-1, -2, -3, -s
def analyze():
    import e85_pe_analyze as A
    A.OUT, A.MODELS = OUT, MODELS
    rows = [A.model_table(m) for m in MODELS]
    for r in rows:
        jf = OUT / f"{r['model']}.json"
        if jf.exists():
            o = json.loads(jf.read_text())
            r.update(n0=o.get("n0"), n_integrator0=o.get("n_integrator0"), n_coupled_full0=o.get("n_coupled_full0"))
    tot = {}
    for grp, accept in (("checked", ("pass",)), ("not_checked", ("not_checked",))):
        t = dict(models=0, paths=0, B0=0, classes={"B0": {}, "A0": {}}, robust_clear_B=0, models_with_rcB=0)
        for r in rows:
            if r.get("status") != "ok" or r.get("ref_status") not in accept or r.get("n_valid", 0) < P.N_MIN:
                continue
            t["models"] += 1
            t["paths"] += r["n_path"]
            t["B0"] += r["n_B0"]
            for k0 in ("B0", "A0"):
                for k, v in r["classes"][k0].items():
                    t["classes"][k0][k] = t["classes"][k0].get(k, 0) + v
            t["robust_clear_B"] += r["n_robust_clear_B"]
            t["models_with_rcB"] += int(r["n_robust_clear_B"] > 0)
        tot[grp] = t
    v1 = "yes" if tot["checked"]["robust_clear_B"] >= 1 else "no"
    # PEz-s: the nominal labels with other tolerances
    sens = []
    for r in rows:
        nf = OUT / f"{r['model']}_nominal.npz"
        if r.get("status") != "ok" or not nf.exists():
            continue
        z = np.load(nf)
        base = split_centre(z["A"], z["B"], z["C"], ZERO_TOL, CENTER_TOL)
        cb, bb, _ = _labels_patched(dict(A=z["A"], B=z["B"], C=z["C"], r=base["r"], integ=base["integ"]))
        for zt, ct in SENS:
            s = split_centre(z["A"], z["B"], z["C"], zt, ct)
            if isinstance(s, str):
                sens.append(dict(model=r["model"], zero_tol=zt, center_tol=ct, status=s)); continue
            c, b, _ = _labels_patched(dict(A=z["A"], B=z["B"], C=z["C"], r=s["r"], integ=s["integ"]))
            sens.append(dict(model=r["model"], zero_tol=zt, center_tol=ct, n0=int(s["n0"]), paths=int(c.sum()),
                             B=int((c & b).sum()), paths_base=int(cb.sum()), B_base=int((cb & bb).sum()),
                             changed=int(((c & b) != (cb & bb)).sum() + (c != cb).sum())))
    res = dict(models=rows, totals=tot, verdict_PEz1=v1, sensitivity=sens)
    (RES / "e86_pez_results.json").write_text(json.dumps(res, indent=1, default=float))
    lines = [f"{r['model']:28s} {str(r.get('status')):16s} ref={str(r.get('ref_status')):11s} n0={r.get('n0')} "
             f"integ0={r.get('n_integrator0')} acc={r.get('n_acc')} valid={r.get('n_valid')} paths={r.get('n_path')} "
             f"B0={r.get('n_B0')} classes={r.get('classes')} rcB={r.get('n_robust_clear_B')}" for r in rows]
    lines.append(json.dumps(tot, indent=1))
    lines += [json.dumps(s) for s in sens]
    lines.append(f"PEz-1 verdict: {v1}")
    txt = "\n".join(lines)
    (RES / "e86_pez_results.log").write_text(txt, encoding="utf-8")
    print(txt)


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
