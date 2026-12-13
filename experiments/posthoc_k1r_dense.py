"""Post-hoc check of K1-r (docs/K1r.md), written after the run. NOT a pre-registered rule.

The 16 "bad" points of K1r-c again, with the same random draws (the same seed and order) and a denser log-scale
integral: 20 sub-intervals for each decade instead of 1, and break points kept down to 0.002 decades apart.

    python experiments/posthoc_k1r_dense.py cluster_out_k/k1r
"""
import json, pathlib, sys, warnings
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
warnings.filterwarnings("ignore")
import e53_k1r as r1  # noqa: E402
k1 = r1.k1


def seg_dense(g, bps, rel=1e-12):
    from scipy.integrate import quad
    bps = np.sort(np.asarray([b for b in bps if np.isfinite(b) and b > 0], float))
    keep = [bps[0]]
    for b in bps[1:]:
        if np.log10(b / keep[-1]) > 0.002:
            keep.append(b)
    bps = np.array(keep)
    lo, hi = bps[0] * 1e-6, bps[-1] * 1e6
    us = np.log(np.concatenate([[lo], bps, [hi]]))
    grid = [us[0]]
    for a, b in zip(us[:-1], us[1:]):
        k = max(2, int(np.ceil(20 * (b - a) / np.log(10.0))))
        grid.extend(np.linspace(a, b, k + 1)[1:])
    tot = quad(g, 0, lo, limit=500, epsabs=0, epsrel=rel)[0]
    for a, b in zip(grid[:-1], grid[1:]):
        tot += quad(lambda u: g(np.exp(u)) * np.exp(u), a, b, limit=500, epsabs=0, epsrel=rel)[0]
    tot += quad(g, hi, np.inf, limit=500, epsabs=0, epsrel=rel)[0]
    return tot


def main(out_dir):
    out_dir = pathlib.Path(out_dir)
    post = json.loads((HERE.parent / "results" / "e53_k1r_posthoc.json").read_text())
    bad = post["k1r_c_bad"]
    models = sorted({b["model"] for b in bad})
    r1.seg_integral = seg_dense                         # the only change
    seeds = {m["id"]: m["seed"] for m in r1.model_list()}
    out = []
    for mid in models:
        old = json.loads((out_dir / f"{mid}.json").read_text())["points"]
        res, _ = k1.load_model(k1.DATA / f"{mid}.xml")
        rng = np.random.default_rng([4202, seeds[mid]])
        for fam, (Bz, _n) in res["fam"].items():
            if Bz.shape[1] == 0:
                continue
            new = r1.check_points(res["A"], res["Q"], Bz, res["r"], rng)
            for p_old, p_new in zip(old[fam], new):
                assert p_old["point"] == p_new["point"]
                lim = p_old["noise_ratio"] > r1.NOISE_LIM or p_old["cancel"] > r1.CANCEL_LIM
                if not lim and p_old["err"] > max(1e-6, 10 * p_old["spread"]):
                    out.append(dict(model=mid, fam=fam, err_run=p_old["err"], err_dense=p_new["err"],
                                    pass_dense=bool(p_new["err"] <= max(1e-6, 10 * p_new["spread"]))))
                    print(out[-1], flush=True)
    post["k1r_c_dense"] = out
    (HERE.parent / "results" / "e53_k1r_posthoc.json").write_text(json.dumps(post, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
