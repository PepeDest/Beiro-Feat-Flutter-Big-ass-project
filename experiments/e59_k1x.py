"""K1-x (docs/K1x.md): the code of K1n on the non-curated models of BioModels.

    python cluster/fetch_biomodels.py --set noncurated --max-size 2000000
    python experiments/e59_k1x.py            # 3 workers, writes cluster_out_k/k1x/, then the verdicts
    python experiments/e59_k1x.py --analyze  # the verdicts only
    python experiments/e59_k1x.py --rerun MODEL1807190001 MODEL1910020002 --limit 3600
                                             # post hoc: the models that did not stop, again, with a time limit
"""
import argparse
import json
import pathlib
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e43_k1_noise_floor as e43  # noqa: E402

DATA = ROOT / "cluster" / "data" / "biomodels_noncurated"
OUT = ROOT / "cluster_out_k" / "k1x"
K1N = ROOT / "cluster_out_k" / "k1n"
SEED, N_BOOT = 20261214, 2000


def _work(path):
    t0 = time.time()
    try:
        r = e43.run_model(pathlib.Path(path))
    except Exception as e:
        r = dict(id=pathlib.Path(path).stem, status="error", error=f"{type(e).__name__}: {str(e)[:200]}")
    return dict(result=r, seconds=time.time() - t0)


def _child(path, q):
    q.put(_work(path)["result"])


def per_model(folder, prefix):
    """For each model with family I: (resolved, calm B) counts at F = 10, and the status counts."""
    st, fam = {}, {}
    for p in sorted(folder.glob(f"{prefix}*.json")):
        r = json.loads(p.read_text())["result"]
        if r.get("id") == "k1n_synthetic" or "verdict" in r:
            continue
        st[r.get("status")] = st.get(r.get("status"), 0) + 1
        fi = r.get("famI") if r.get("status") == "ok" else None
        if fi:
            noise = np.array(fi["noise_10"], bool)
            calm = np.array(fi["calm_10"], bool)
            fam[r["id"]] = (int((~noise).sum()), int((calm & ~noise).sum()), len(noise))
    return st, fam


def famII_counts(folder, prefix):
    n = nz = b = 0
    for p in sorted(folder.glob(f"{prefix}*.json")):
        r = json.loads(p.read_text())["result"]
        f2 = r.get("famII") if r.get("status") == "ok" else None
        if f2:
            noise = np.array(f2["noise_10"], bool)
            n += len(noise); nz += int(noise.sum()); b += int((np.array(f2["calm_10"], bool) & ~noise).sum())
    return dict(pathways=n, noise=nz, frac_calm_B=b / max(n - nz, 1))


def pooled(fam, ids):
    res = sum(fam[i][0] for i in ids)
    return sum(fam[i][1] for i in ids) / res if res else np.nan


def analyze():
    syn = json.loads((OUT / "k1x_synthetic.json").read_text())["result"]
    st_x, fx = per_model(OUT, "k1x_MODEL")
    st_x2, fx2 = per_model(OUT, "k1x_BIOMD")         # in case a non-curated id has the BIOMD prefix
    st_x.update({k: st_x.get(k, 0) + v for k, v in st_x2.items()}); fx.update(fx2)
    _, fn = per_model(K1N, "k1n_BIOMD")
    fx = {k: v for k, v in fx.items() if v[0] > 0}
    fn = {k: v for k, v in fn.items() if v[0] > 0}
    res = dict(K1x_s=syn.get("verdict"))
    res["K1x_1"] = dict(status=st_x, famI_models=len(fx), famI_pathways=sum(v[2] for v in fx.values()),
                        famI_resolved=sum(v[0] for v in fx.values()),
                        famI_noise=sum(v[2] - v[0] for v in fx.values()), famII=famII_counts(OUT, "k1x_"))
    px, pn = pooled(fx, list(fx)), pooled(fn, list(fn))
    rng = np.random.default_rng(SEED)
    kx, kn = np.array(list(fx)), np.array(list(fn))
    d = []
    for _ in range(N_BOOT):
        d.append(pooled(fx, rng.choice(kx, len(kx))) - pooled(fn, rng.choice(kn, len(kn))))
    lo, hi = np.quantile(d, [0.025, 0.975])
    verdict = "higher" if lo > 0 else ("lower" if hi < 0 else "no difference")
    res["K1x_2"] = dict(frac_K1x=px, frac_K1n=pn, d=px - pn, ci=[float(lo), float(hi)],
                        models_K1x=len(fx), models_K1n=len(fn), verdict=verdict)
    allf = dict(fn, **{"x_" + k: v for k, v in fx.items()})
    res["K1x_3"] = dict(frac_pooled=pooled(allf, list(allf)), models=len(allf),
                        models_with_calm_B=sum(v[1] > 0 for v in allf.values()),
                        resolved=sum(v[0] for v in allf.values()))
    if res["K1x_s"] != "pass":
        res["note"] = "K1x-s failed: K1x-1 to K1x-3 are invalid"
    (ROOT / "results" / "e59_k1x.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analyze", action="store_true")
    ap.add_argument("--rerun", nargs="*")
    ap.add_argument("--limit", type=float, default=3600.0)
    a = ap.parse_args()
    if a.analyze:
        return analyze()
    if a.rerun:
        import e60_k1e
        e60_k1e.run_all([DATA / f"{i}.xml" for i in a.rerun], OUT.parent / "k1x_rerun", "k1x_", workers=len(a.rerun),
                        limit=a.limit, target=_child)
        return
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "k1x_synthetic.json").write_text(json.dumps(dict(result=e43.synthetic())))
    files = sorted(DATA.glob("*.xml"))
    todo = [str(f) for f in files if not (OUT / f"k1x_{f.stem}.json").exists()]
    print("models", len(files), "to do", len(todo), flush=True)
    with Pool(3) as pool:
        for d in pool.imap_unordered(_work, todo):
            mid = d["result"].get("id")
            (OUT / f"k1x_{mid}.json").write_text(json.dumps(d))
            print(mid, d["result"].get("status"), f"{d['seconds']:.0f}s", flush=True)
    analyze()


if __name__ == "__main__":
    main()
