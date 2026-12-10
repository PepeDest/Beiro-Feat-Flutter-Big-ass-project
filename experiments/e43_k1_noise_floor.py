"""Niche K, step K1n (docs/K.md): the calm test and the oscillating test of K1 with a noise floor.

The K1 run of 2026-12-10 found that in many large models K is at the precision limit of double arithmetic (post-hoc
checks of K1c). A sign change of K on the real grid can then be noise. This step computes K three times on the same
grid points and takes the spread as a noise floor:

  K_a   LU solve with A from central differences, step 1e-6 (as in the run of e42)
  K_b   triangular solve in the complex Schur form of the same A (a second arithmetic path)
  K_c   LU solve with A from central differences, step 1e-5 (a second Jacobian: the steady state is the same)

  delta = F * max(|K_a - K_b|, |K_a - K_c|) at each grid point, F = 10 (also F = 1 and F = 100, descriptive)

A grid point is resolved if |K_a| > delta and |K_a| > SIGN_TOL * max |K_a| (the old rule). "calm B" (robust) if the
resolved points of a pathway do not all have the same sign. A pathway with no resolved point is "noise". The
oscillating label at z is resolved if |Re K_a(z)| > delta(z), and M(1) (robust) is the smallest Omega/lambda with a
resolved label B at kappa = 1.

    python experiments/e43_k1_noise_floor.py --smoke          # the synthetic kernels and 3 models, for the code only
    python cluster/run_cluster.py --jobs k1n                  # all models (one task for each model)
    python experiments/e43_k1_noise_floor.py --analyze OUT    # the numbers of docs/K.md, K1n
"""
import argparse, json, pathlib, sys, time
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e42_k1_biomodels as e42

FACTORS = (1.0, 10.0, 100.0)
F_MAIN = 10.0
STEP_B = 1e-5
BLOCK = 32                                                     # inputs in one block (memory)
K1_OUT = ROOT / "cluster_out_k" / "k1"                         # the run of e42: the cost of each task for the order


# ---------------------------------------------------------------- K on a set of points, three ways
def k_three(A1, A2, Q, B1, B2, svals):
    """K_a, K_b, K_c with shape (len(svals), out, in) for one block of inputs."""
    from scipy.linalg import schur, solve_triangular
    n = A1.shape[0]
    I = np.eye(n)
    T, Z = schur(A1.astype(complex), output="complex")
    QZ, ZB = Q @ Z, Z.conj().T @ B1
    Ka = np.empty((len(svals), Q.shape[0], B1.shape[1]), complex)
    Kb, Kc = np.empty_like(Ka), np.empty_like(Ka)
    for i, s in enumerate(svals):
        Ka[i] = Q @ np.linalg.solve(s * I - A1, B1)
        Kb[i] = QZ @ solve_triangular(s * I - T, ZB, check_finite=False)   # NaN inputs stay NaN (not coupled, as in e42)
        Kc[i] = Q @ np.linalg.solve(s * I - A2, B2)
    return Ka, Kb, Kc


def labels_block(A1, A2, Q, B1, B2, r):
    lam = r * 10.0 ** e42.REAL_X
    Ka, Kb, Kc = k_three(A1, A2, Q, B1, B2, lam)
    Kr = np.real(Ka)
    spread = np.maximum(np.abs(Kr - np.real(Kb)), np.abs(Kr - np.real(Kc)))
    norm_c = np.linalg.norm(Q, axis=1)[:, None]
    norm_b = np.linalg.norm(B1, axis=0)[None, :]
    kmax = np.max(np.abs(Kr), axis=0)
    coupled = kmax > e42.COUPLE_TOL * norm_c * norm_b / r
    calm_old = e42.calm_label(Kr)
    big = np.abs(Kr) > e42.SIGN_TOL * kmax
    out = dict(coupled=coupled, calm_old=calm_old)
    for F in FACTORS:
        res = big & (np.abs(Kr) > F * spread)
        sg = np.where(res, np.sign(Kr), 0.0)
        out[f"calm_{F:g}"] = (np.max(sg, axis=0) > 0) & (np.min(sg, axis=0) < 0)
        out[f"noise_{F:g}"] = ~np.any(res, axis=0)
    # the oscillating labels at kappa = 1 (M(1) of D3)
    zs = np.array([r * (1 + 1j * q) for q in e42.RATIO])
    Za, Zb, Zc = k_three(A1, A2, Q, B1, B2, zs)
    sz = np.maximum(np.abs(np.real(Za) - np.real(Zb)), np.abs(np.real(Za) - np.real(Zc)))
    lab = e42.osc_label(Za, zs[:, None, None])                 # (42, out, in): 0 A, 1 B, 2 boundary
    isB = lab == 1
    first = np.where(isB.any(axis=0), np.argmax(isB, axis=0), -1)
    out["m1_old"] = np.where(first >= 0, e42.RATIO[np.clip(first, 0, None)], np.inf)
    resB = isB & (np.abs(np.real(Za)) > F_MAIN * sz)
    first = np.where(resB.any(axis=0), np.argmax(resB, axis=0), -1)
    out["m1_robust"] = np.where(first >= 0, e42.RATIO[np.clip(first, 0, None)], np.inf)
    out["m1_unresolved"] = np.sum(np.abs(np.real(Za)) <= F_MAIN * sz, axis=0)
    return out


def labels(A1, A2, Q, B1, B2, r):
    parts = [labels_block(A1, A2, Q, B1[:, a:a + BLOCK], B2[:, a:a + BLOCK], r) for a in range(0, B1.shape[1], BLOCK)]
    return {k: np.concatenate([p[k] for p in parts], axis=1) for k in parts[0]}


# ---------------------------------------------------------------- one model
def run_model(path):
    t0 = time.time()
    try:
        e42.FD_STEP = 1e-6
        r1, st1 = e42.load_model(path)
        if st1 != "ok":
            return dict(id=path.stem, status=st1 if isinstance(st1, str) else "not_ok")
        e42.FD_STEP = STEP_B
        r2, st2 = e42.load_model(path)
    except Exception as e:
        return dict(id=path.stem, status="rule1_load", error=str(e)[:200])
    finally:
        e42.FD_STEP = 1e-6
    out = dict(id=path.stem, status="ok", second_ok=st2 == "ok")
    if st2 != "ok":
        out["status"] = "second_load_" + str(st2)
        return out
    for fam, (B1, names) in r1["fam"].items():
        if B1.shape[1] == 0 or fam not in r2["fam"]:
            continue
        B2 = r2["fam"][fam][0]
        if B2.shape != B1.shape:
            out[f"fam{fam}_error"] = "shape"
            continue
        L = labels(r1["A"], r2["A"], r1["Q"], B1, B2, r1["r"])
        o, i = np.nonzero(L["coupled"])
        d = dict(out=o.tolist(), inp=i.tolist(), calm_old=L["calm_old"][o, i].astype(int).tolist())
        for F in FACTORS:
            d[f"calm_{F:g}"] = L[f"calm_{F:g}"][o, i].astype(int).tolist()
            d[f"noise_{F:g}"] = L[f"noise_{F:g}"][o, i].astype(int).tolist()
        fin = lambda v: [None if not np.isfinite(x) else float(x) for x in v]
        d["m1_old"] = fin(L["m1_old"][o, i])
        d["m1_robust"] = fin(L["m1_robust"][o, i])
        d["m1_unresolved"] = L["m1_unresolved"][o, i].astype(int).tolist()
        out[f"fam{fam}"] = d
    out["sec"] = time.time() - t0
    return out


def synthetic():
    """The three kernels of K1a: the noise floor must not change the labels."""
    a, b, g = 1 / 10.0, 1 / 0.05 + 1 / 10.0, 1.0
    cases = {"ecoli": (np.array([[-a, 0], [g, -b]]), np.array([[1.0], [0.0]]), np.array([[0.0, 1.0]])),
             "nmp": (np.diag([-1.0, -3.0]), np.array([[1.0], [1.0]]), np.array([[1.0, -2.0]])),
             "osc": (np.array([[0.0, 1.0], [-1.0, -0.2]]), np.array([[0.0], [1.0]]), np.array([[1.0, 0.0]]))}
    out, ok = {}, True
    for name, (A, Bz, Cz) in cases.items():
        r = float(np.exp(np.mean(np.log(np.abs(np.linalg.eigvals(A))))))
        L = labels(A, A, Cz, Bz, Bz, r)
        same = bool(L["calm_old"][0, 0] == L["calm_10"][0, 0] and not L["noise_10"][0, 0]
                    and (L["m1_old"][0, 0] == L["m1_robust"][0, 0]))
        out[name] = dict(calm_old=bool(L["calm_old"][0, 0]), calm_10=bool(L["calm_10"][0, 0]), same=same)
        ok = ok and same
    out["verdict"] = "pass" if ok else "fail"
    return out


# ---------------------------------------------------------------- the runner interface
def tasks(smoke=False):
    files = sorted(e42.DATA.glob("BIOMD*.xml"))
    if not files:
        raise SystemExit(f"no models in {e42.DATA}: run python cluster/fetch_biomodels.py first")
    if smoke:
        files = [f for f in files if f.stem in ("BIOMD0000000009", "BIOMD0000000103", "BIOMD0000000581")]
    out = [dict(job="k1n", name="k1n_synthetic", kind="synthetic", cost=1)]
    for f in files:
        cost = 60.0
        old = K1_OUT / f"k1_{f.stem}.json"
        if old.exists():
            cost = float(json.loads(old.read_text())["seconds"])
        out.append(dict(job="k1n", name=f"k1n_{f.stem}", kind="model", file=f.name, cost=cost))
    return out


def run_task(t):
    if t["kind"] == "synthetic":
        return synthetic()
    return run_model(e42.DATA / t["file"])


# ---------------------------------------------------------------- the numbers
def analyze(out_dir):
    out_dir = pathlib.Path(out_dir)
    recs = {f.stem: json.loads(f.read_text())["result"] for f in (out_dir / "k1n").glob("*.json")}
    res = dict(K1n_synthetic=recs.get("k1n_synthetic", {}).get("verdict"))
    models = [v for k, v in recs.items() if k != "k1n_synthetic"]
    ok = [m for m in models if m["status"] == "ok"]
    st = {}
    for m in models:
        st[m["status"]] = st.get(m["status"], 0) + 1
    res["models"] = dict(n=len(models), status=st)
    # K1n-b: the same coupled pathways and the same old calm labels as the run of K1
    same, diff = 0, []
    for m in ok:
        f = out_dir / "k1" / f"k1_{m['id']}.json"
        if not f.exists():
            diff.append(m["id"]); continue
        o = json.loads(f.read_text())["result"]
        good = all((fam in m) == (fam in o and len(o[fam]["out"]) > 0 or fam in m and len(m[fam]["out"]) == 0)
                   for fam in ("famI", "famII"))
        for fam in ("famI", "famII"):
            if fam in m and fam in o:
                good = good and list(zip(m[fam]["out"], m[fam]["inp"])) == list(zip(o[fam]["out"], o[fam]["inp"])) \
                       and m[fam]["calm_old"] == o[fam]["calm_B"]
        if good:
            same += 1
        else:
            diff.append(m["id"])
    res["K1n_b"] = dict(models=len(ok), same=same, differ=diff[:20], verdict="pass" if ok and not diff else "fail")
    for fam in ("famI", "famII"):
        P = [(m, k) for m in ok if fam in m for k in range(len(m[fam]["out"]))]
        if not P:
            continue
        g = lambda key: np.array([m[fam][key][k] for m, k in P])
        r = dict(models=len({m["id"] for m, _ in P}), pathways=len(P), frac_calm_old=float(g("calm_old").mean()))
        for F in FACTORS:
            noise = g(f"noise_{F:g}").astype(bool)
            calm = g(f"calm_{F:g}").astype(bool)
            r[f"F{F:g}"] = dict(noise=int(noise.sum()), resolved=int((~noise).sum()),
                                frac_calm_B=float(calm[~noise].mean()) if (~noise).any() else None,
                                models_with_calm_B=len({m["id"] for (m, k), c, z in zip(P, calm, noise) if c and not z}),
                                agree_with_old=float(np.mean(calm[~noise] == g("calm_old").astype(bool)[~noise]))
                                if (~noise).any() else None)
        m_old = np.array([np.inf if v is None else v for v in g("m1_old")])
        m_rob = np.array([np.inf if v is None else v for v in g("m1_robust")])
        keep = ~g(f"noise_{F_MAIN:g}").astype(bool)
        r["D3"] = dict(frac_m1_below_1_old=float(np.mean(m_old < 1)),
                       frac_m1_below_1_robust=float(np.mean(m_rob[keep] < 1)) if keep.any() else None,
                       m1_robust_quartiles=[float(x) for x in np.quantile(m_rob[keep], [0.25, 0.5, 0.75], method="nearest")]
                       if keep.any() else None)
        res[fam] = r
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "e43_k1_noise_floor.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--analyze")
    a = ap.parse_args()
    if a.analyze:
        return analyze(a.analyze)
    if a.smoke:
        for t in tasks(smoke=True):
            t0 = time.time()
            r = run_task(t)
            short = {k: (v if not isinstance(v, dict) else {q: (w if not isinstance(w, list) else f"list[{len(w)}]")
                                                           for q, w in v.items()}) for k, v in r.items()}
            print(t["name"], f"{time.time() - t0:.1f} s", json.dumps(short)[:600], flush=True)


if __name__ == "__main__":
    main()
