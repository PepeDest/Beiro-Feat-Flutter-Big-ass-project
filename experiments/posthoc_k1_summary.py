"""Summary of the post-hoc checks of K1 (experiments/posthoc_k1_checks.py). NOT pre-registered rules.

    python experiments/posthoc_k1_summary.py --out cluster_out_k
"""
import argparse, json, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import posthoc_k1_checks as P


def q(v, ps=(0, 0.25, 0.5, 0.75, 1)):
    v = np.asarray([x for x in v if x is not None and np.isfinite(x)], float)
    return [float(x) for x in np.quantile(v, ps)] if len(v) else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="cluster_out_k")
    a = ap.parse_args()
    out = pathlib.Path(a.out)
    pdir = out / "posthoc_k1"
    recs = [json.loads(f.read_text())["result"] for f in sorted((out / "k1").glob("k1_BIOMD*.json"))]
    ok = [m for m in recs if m["status"] == "ok"]
    res = {}
    # ---- K1b
    B = [json.loads(f.read_text()) for f in sorted(pdir.glob("b_*.json"))]
    B = [b for b in B if b.get("status") == "ok"]
    # the largest change of J over all four other steps (1e-4, 1e-5, 1e-7, 1e-8) against the step of the run (1e-6)
    fd = [max([v for k, v in b["fd_dev"].items() if k != "1e-06"], default=np.inf) for b in B]
    rr_best = [min([v for v in b["rr_dev"].values() if v is not None], default=None) for b in B]
    rr_err = [b["id"] for b in B if b.get("k1b_error")]
    rr_kinds = {}
    for b in B:
        if b.get("k1b_error"):
            k = b["k1b_error"].split(":")[0] if b["k1b_error"].startswith("reorderRows") else " ".join(b["k1b_error"].split()[:4])
            rr_kinds[k] = rr_kinds.get(k, 0) + 1
    res["K1b"] = dict(
        models=len(B),
        fd_stable_1e6=sum(x <= 1e-6 for x in fd), fd_stable_1e4=sum(x <= 1e-4 for x in fd), fd_dev_quartiles=q(fd),
        rr_error_models=len(rr_err), rr_error_kinds=rr_kinds,
        rr_best_within_1e4=sum(x is not None and x <= 1e-4 for x in rr_best),
        rr_best_none=sum(x is None for x in rr_best),
        rr_by_setting={k: sum(1 for b in B if b["rr_dev"].get(k) is not None and b["rr_dev"][k] <= 1e-4)
                       for k in B[0]["rr_dev"]} if B else None,
        fd_unstable=[(b["id"], f) for b, f in zip(B, fd) if not f <= 1e-4])
    # ---- K1c and K1d
    C = [json.loads(f.read_text()) for f in sorted(pdir.glob("cd_*.json"))]
    res["cd_models"] = dict(done=len(C), ok=sum(c.get("status") == "ok" for c in C),
                            not_ok=[(c["id"], c.get("status"), c.get("error")) for c in C if c.get("status") != "ok"])
    pts = [(c["id"], f, p) for c in C if c.get("status") == "ok" for f in ("famI", "famII") for p in c.get(f, [])]
    bad = [(i, f, p) for i, f, p in pts if not p["k1c_err"] <= 1e-6]
    good_now = [x for x in bad if x[2]["k1c_err_log"] <= 1e-6]
    still = [x for x in bad if not x[2]["k1c_err_log"] <= 1e-6]
    noisy = lambda p: p["noise_ratio"] * 1e-10 > 1e-6            # A from central differences: about 1e-10 relative
    res["K1c"] = dict(
        points_replayed=len(pts), bad_in_run=len(bad),
        bad_ok_with_log_scale=len(good_now), bad_still=len(still),
        still_noise_ratio_above_1e4=sum(noisy(p) for _, _, p in still),
        still_cancel_quartiles=q([p["cancel"] for _, _, p in still]),
        still_noise_quartiles=q([p["noise_ratio"] for _, _, p in still]),
        still_spread_above_1e6=sum(p["spread"] > 1e-6 for _, _, p in still),
        good_points_noise_quartiles=q([p["noise_ratio"] for _, _, p in pts if p["k1c_err"] <= 1e-6]),
        still_not_noisy=[(i, f, p["k1c_err_log"], p["noise_ratio"], p["cancel"]) for i, f, p in still if not noisy(p)])
    # is the point on a coupled pathway (one that enters D)? The run drew the points from all pathways.
    cpl = {m["id"]: {f: set(zip(m[f]["out"], m[f]["inp"])) for f in ("famI", "famII") if f in m} for m in ok}
    on = lambda i, f, p: tuple(p["point"][:2]) in cpl[i].get(f, set())
    res["K1c"].update(bad_on_coupled=sum(on(*x) for x in bad), still_on_coupled=sum(on(*x) for x in still))
    # the points without a simple reason: the error against the spread of K between LU and complex Schur
    up = pdir / "k1c_unexplained.json"
    if up.exists():
        U = json.loads(up.read_text())
        res["K1c"]["unexplained"] = dict(
            n=len(U), on_coupled=sum(tuple(pts_by[(u["id"], u["fam"])][u["i"]]["point"][:2]) in cpl[u["id"]][u["fam"]]
                                     for u in U for pts_by in [{(c["id"], f): c[f] for c in C if c.get("status") == "ok"
                                                                for f in ("famI", "famII") if f in c}]),
            err_within_3x_spread=sum(u["err_log"] <= 3 * max(u["spread_axis"], u["spread_z"]) for u in U),
            max_abs_K_quartiles=q([u["absK_max"] for u in U]))
    dfail = [(i, f, p) for i, f, p in pts if "k1d_ok" in p and not p["k1d_ok"]]
    res["K1d"] = dict(
        failed_in_run=len(dfail),
        ok_with_fine_grid=sum(bool(p.get("fine_ok")) for _, _, p in dfail),
        rows=[dict(id=i, fam=f, cone_margin=p["cone_margin"], fine_gain=p.get("fine_gain"), fine_ok=p.get("fine_ok"),
                   noise_ratio=p["noise_ratio"]) for i, f, p in dfail],
        all_B_points_fine_ok=sum(bool(p.get("fine_ok")) for _, _, p in pts if p["label"] == 1),
        all_B_points=sum(p["label"] == 1 for _, _, p in pts))
    # ---- D without the flagged models
    fb = {m["id"] for m in ok if m["k1b_dev"] is None or m["k1b_dev"] > 1e-4}
    fb_real = {b["id"] for b, f in zip(B, fd) if not f <= 1e-4}
    fc = {m["id"] for m in ok for fam in ("famI", "famII") for p in m.get(fam, {}).get("checks_v", []) if not p["k1c_err"] <= 1e-6}
    fd_ = {m["id"] for m in ok for fam in ("famI", "famII") for p in m.get(fam, {}).get("checks_v", [])
           if "k1d_ok" in p and not p["k1d_ok"]}
    res["D"] = dict(all=P.d_without(ok, set()), without_K1b_flag=P.d_without(ok, fb),
                    without_unstable_J=P.d_without(ok, fb_real), without_K1c_flag=P.d_without(ok, fc),
                    without_all_flags=P.d_without(ok, fb | fc | fd_))
    path = HERE.parent / "results" / "e42_k1_posthoc.json"
    path.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
