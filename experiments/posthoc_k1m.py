"""Post-hoc checks of K1-m (docs/K1m.md), written after the run. NOT pre-registered rules.

1. The coherent "calm B" pathway of BIOMD0000000177 (GLCo -> GLCi): the run skipped the off-path test, because the
   test ran only when stage 1 of the path search was complete. Here: the same test on it.
2. K1m-a, the 63 pathways where the full-J label and the reduced label differ: where is the sign change on the grid,
   and how far are the "zero" eigenvalues of the full J from the grid?
3. K1m-4: the agreement for larger values of (grid end) / (spectral radius).

    python experiments/posthoc_k1m.py cluster_out_k/k1m
"""
import json, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e51_k1m as m  # noqa: E402
k1 = m.k1


def main(out_dir):
    out_dir = pathlib.Path(out_dir)
    recs = {r["id"]: r for r in (json.loads(p.read_text()) for p in sorted(out_dir.glob("BIOMD*.json")))}
    res = {}
    # 1
    rec = recs["BIOMD0000000177"]
    res1 = []
    for p in rec["pathways"]:
        if p["calm_B"] and p["calm_B_full"] and p["mask"] in (1, 2):
            mod, _ = k1.load_model(k1.DATA / "BIOMD0000000177.xml")
            J, BI, r = mod["J"], mod["BI"], mod["r"]
            n = J.shape[0]
            lam = r * 10.0 ** k1.REAL_X
            adj = m.graph(J)
            ent = m.entries(BI[:, p["inp"]])
            paths, pc = m.paths_to(adj, ent, p["out"], n, R=m.reach(adj, n))
            hits = [(len(P), *m.offpath_negative(J, np.array(P), lam)) for P in paths]
            neg = [h for h in hits if h[1]]
            res1.append(dict(input=rec["inputs"][p["inp"]], output=rec["outputs"][p["out"]], n_paths=len(paths),
                             paths_complete=pc, n_paths_offpath_negative=len(neg),
                             offpath_mu_max=max((h[2] for h in neg), default=None)))
    res["coherent_177"] = res1
    # 2
    dis = {}
    for mid, rec in recs.items():
        for p in rec["pathways"]:
            if p["calm_B"] != p["calm_B_full"]:
                dis.setdefault(mid, []).append(p)
    res2 = []
    for mid, ps in dis.items():
        mod, _ = k1.load_model(k1.DATA / f"{mid}.xml")
        A, Q, J, BI, r = mod["A"], mod["Q"], mod["J"], mod["BI"], mod["r"]
        lam = r * 10.0 ** k1.REAL_X
        evJ = np.linalg.eigvals(J)
        # the m eigenvalues of J closest to 0 are the conservation directions
        mcons = J.shape[0] - A.shape[0]
        near0 = np.sort(np.abs(evJ))[:mcons] if mcons else np.array([])
        reJ = float(np.max(evJ.real))
        a = k1.analyze_linear(A, Q.T @ BI, Q, r)
        xs = []
        for p in ps:
            K = a["Kr"][:, p["out"], p["inp"]]
            big = np.abs(K) > k1.SIGN_TOL * np.max(np.abs(K))
            sg = np.where(big, np.sign(K), 0)
            ch = np.flatnonzero(sg[1:] * sg[:-1] < 0)
            xs.append(float(k1.REAL_X[ch[0]]) if len(ch) else None)
        res2.append(dict(model=mid, n=len(ps), reduced_B=sum(p["calm_B"] for p in ps), n_conservation=mcons,
                         max_abs_near_zero_eig_over_lam0=(float(np.max(near0)) / lam[0] if len(near0) else None),
                         max_re_eig_J_over_lam0=reJ / lam[0],
                         first_change_x=xs[:10],
                         frac_change_below_x_minus2=float(np.mean([x is not None and x < -2 for x in xs]))))
    res["k1m_a_disagree"] = res2
    # 3
    rows = []
    for rec in recs.values():
        for p in rec["pathways"]:
            if p["short_mask"] in (1, 2):
                rows.append((rec["lam_max_over_rho"], (p["s_hi"] > 0) == (p["short_mask"] == 1), rec["id"]))
    res["k1m_4_by_ratio"] = {str(t): dict(n=sum(1 for q, _, _ in rows if q >= t),
                                          agree=sum(1 for q, g, _ in rows if q >= t and g))
                             for t in (10, 30, 100, 300, 1000)}
    out = HERE.parent / "results" / "e51_k1m_posthoc.json"
    out.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
