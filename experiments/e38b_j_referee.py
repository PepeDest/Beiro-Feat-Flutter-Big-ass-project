"""POST-HOC checks for paper J, asked by a referee report on 2026-12-09. None of these is pre-registered.
1. CRN benchmark (J3): ablations of the viability gate.
2. The identity l(1) = B_hh (exp(2 I(X;h)) - 1) for a scalar OU environment.
3. Censoring in J3: U_C of the networks that were too stiff to simulate.
4. Evolution (J4, J4c): the partial correlation with the heat price lambda as a second control."""
import glob, json, pathlib, sys
import numpy as np
from scipy.stats import spearmanr, rankdata

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "cluster_out_j"
RES = ROOT / "results"


def rho(a, b):
    return float(spearmanr(a, b).correlation)


def boot(fn, n, n_boot=200, seed=0):
    rng = np.random.default_rng(seed)
    bs = [fn(rng.integers(0, n, n)) for _ in range(n_boot)]
    return [float(fn(np.arange(n)))] + np.percentile(bs, [2.5, 97.5]).tolist()


def partial(a, y, cs):
    """Spearman correlation of a and y after the removal of the ranks of each control in cs (linear, on ranks)."""
    X = np.c_[np.ones(len(a)), *[rankdata(c) for c in cs]]
    res = lambda v: rankdata(v) - X @ np.linalg.lstsq(X, rankdata(v), rcond=None)[0]
    return float(np.corrcoef(res(a), res(y))[0, 1])


def crn():
    net = {}
    for f in glob.glob(str(OUT / "j3n" / "*.json")):
        for r in json.load(open(f))["result"]:
            net[r["k"]] = r
    sim, tried = {}, set()
    for f in glob.glob(str(OUT / "j3s" / "*.json")):
        for r in json.load(open(f))["result"]:
            tried.add(r["k"])
            if r.get("ok"):
                sim[r["k"]] = r
    out = {}
    # 2. identity, on all networks with a path and a valid result
    good = [r for r in net.values() if r.get("ok") and r.get("path") and np.isfinite(r["I_Xh"])]
    pred = np.array([(np.exp(2 * r["I_Xh"]) - 1) / r["tau_E"] for r in good])
    l1 = np.array([r["l1"] for r in good])
    dev = np.abs(pred - l1) / np.maximum(np.abs(l1), 1e-300)
    out["identity"] = dict(n=len(good), median_rel_dev=float(np.median(dev)), q99_rel_dev=float(np.quantile(dev, 0.99)),
                           frac_below_1e6=float(np.mean(dev < 1e-6)))
    # 1. ablations
    keys = [k for k in sim if k in net and net[k].get("ok") and net[k].get("path")]
    U = np.array([net[k]["U"] for k in keys])
    dl = np.array([net[k]["l1"] - net[k]["l0"] for k in keys])
    I = np.array([net[k]["I_Xh"] for k in keys])
    hp = np.array([bool(net[k]["helpful"]) for k in keys])
    p = np.array([net[k]["p"] for k in keys])
    th = np.array([net[k]["theta"] for k in keys])
    voi = np.array([sim[k]["voi_sim"] for k in keys])
    n = len(keys)
    a = dict(n=n, helpful=int(hp.sum()))
    a["rho_U"] = boot(lambda i: rho(U[i], voi[i]), n)
    a["rho_gate"] = boot(lambda i: rho(hp[i].astype(float), voi[i]), n)
    a["rho_gate_dl"] = boot(lambda i: rho(hp[i] * dl[i], voi[i]), n)
    a["rho_gate_minus_U"] = boot(lambda i: rho(hp[i].astype(float), voi[i]) - rho(U[i], voi[i]), n)
    h = np.where(hp)[0]
    a["helpful_rho_U"] = boot(lambda i: rho(U[h][i], voi[h][i]), len(h))
    a["helpful_rho_dl"] = boot(lambda i: rho(dl[h][i], voi[h][i]), len(h))
    a["helpful_rho_I"] = boot(lambda i: rho(I[h][i], voi[h][i]), len(h))
    a["helpful_U_minus_dl"] = boot(lambda i: rho(U[h][i], voi[h][i]) - rho(dl[h][i], voi[h][i]), len(h))
    pos = U > 1e-9
    a["n_U_pos"] = int(pos.sum())
    a["frac_Hstar_is_1"] = float(np.mean(np.isclose(p[pos], 1.0) & (th[pos] < 1e-6)))
    out["ablation"] = a
    # 3. censoring
    skipped = [k for k in tried if k not in sim and k in net and net[k].get("ok") and net[k].get("path")]
    Us = np.array([net[k]["U"] for k in skipped])
    out["censoring"] = dict(n_tried=len(tried), n_skipped_with_path=len(skipped), n_simulated=n,
                            frac_U_pos_skipped=float(np.mean(Us > 1e-9)), frac_U_pos_simulated=float(np.mean(pos)),
                            median_U_pos_skipped=float(np.median(Us[Us > 1e-9])),
                            median_U_pos_simulated=float(np.median(U[pos])),
                            frac_helpful_skipped=float(np.mean([net[k]["helpful"] for k in skipped])),
                            frac_helpful_simulated=float(hp.mean()))
    return out


def evo(sub):
    L = [r for f in sorted((OUT / sub).glob("*.json")) for r in json.loads(f.read_text())["result"]]
    ok = [l for l in L if all(np.isfinite(e["F_final"]) and np.isfinite(e["F_start"]) for e in l["new_envs"])]
    y = np.array([np.mean([e["F_final"] - e["F_start"] for e in l["new_envs"]]) for l in ok])
    c = np.array([l["records"][-1]["F"] - l["records"][0]["F"] for l in ok])
    lam = np.array([l["par"]["lam"] for l in ok])
    U = np.array([l["records"][-1]["U"] for l in ok])
    n = len(ok)
    return dict(n=n, partial_U_train=boot(lambda i: partial(U[i], y[i], [c[i]]), n),
                partial_U_train_lam=boot(lambda i: partial(U[i], y[i], [c[i], lam[i]]), n))


def main():
    out = dict(note="POST-HOC, not pre-registered. Asked by a referee report on 2026-12-09.")
    out.update(crn())
    for sub in ("j4", "j4c"):
        try:
            out[sub] = evo(sub)
        except (KeyError, FileNotFoundError) as e:
            out[sub] = dict(error=repr(e))
    (RES / "e38b_j_referee.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
