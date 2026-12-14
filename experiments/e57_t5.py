"""T5: a counterexample to U_C <= sigma_chem (docs/T5.md).

The networks of J3 with the backward constants set for detailed balance at E = 1. Then sigma_chem = 0, but the
fluctuations of h still drive the network, so U_C can be above 0.
Run from the repository root: .venv/Scripts/python.exe experiments/e57_t5.py
"""
import json
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e35_j3_crn as e35  # noqa: E402
from e56_t4 import msd  # noqa: E402

N_NET = 2000
TINY = 1e-9


def db_net(k):
    """Network k of J3, with every non-bath reaction in detailed balance at x_eq = c and E = 1."""
    net = e35.draw(k)
    n = net["n"]
    xeq = np.array([net["kf"][i] / net["kb"][i] for i in range(n)])     # the bath reactions come first
    kb = net["kb"].copy()
    for r in range(n, len(kb)):
        num = np.prod(xeq ** net["R"][r])
        den = np.prod(xeq ** net["P"][r])
        kb[r] = net["kf"][r] * num / den                                 # E = 1 and W = 1
    net["kb"] = kb
    return net, xeq


def run(k):
    net, xeq = db_net(k)
    row = dict(k=k, n=net["n"], m=net["m"], push=net["push"], Omega=net["Omega"], path=bool(e35.path_exists(net)))
    x = e35.steady(net)
    if x is None:
        row["ok"] = False
        return row
    s, ap, am = e35.lna(net, x)
    if np.min(np.linalg.eigvalsh(s.S)) <= 0:
        row["ok"] = False
        return row
    r = e35.used_flow(s, details=True)
    lM, q, sig = e35.block_thermo(s)
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where((ap > 0) & (am > 0), (ap - am) * np.log(ap / am), 0.0)
    m = msd(s.B, s.D, s.S, s.agent)
    row.update(ok=True, x_dev=float(np.max(np.abs(x - xeq) / xeq)), sigma_chem=float(net["Omega"] * terms.sum()),
               flux_scale=float(net["Omega"] * (ap + am).sum()), U=r["U"], l0=r["l0"], l1=r["l1"], l_M=lM, q_X=q,
               sigma_X=sig, K=m["K"], l_msd=m["l_msd"])
    return row


def q(a):
    a = np.asarray(a, float)
    return None if a.size == 0 else [float(np.median(a)), float(np.quantile(a, 0.1)), float(np.quantile(a, 0.9))]


def main():
    t0 = time.time()
    with ProcessPoolExecutor(3) as ex:
        rows = list(ex.map(run, range(N_NET), chunksize=10))
    ok = [r for r in rows if r["ok"]]
    s_fail = [r["k"] for r in ok if r["x_dev"] > 1e-8 or abs(r["sigma_chem"]) > TINY * r["flux_scale"]]
    s2_fail = [r["k"] for r in ok if abs(r["l1"] - r["l_M"]) > 1e-6 * abs(r["l_M"]) + 1e-12
               or r["U"] > r["q_X"] - r["l0"] + TINY]
    pos = [r for r in ok if r["U"] > TINY]
    res = dict(n=N_NET, n_ok=len(ok), n_path=sum(r["path"] for r in ok), n_pos=len(pos),
               n_pos_by_push={p: sum(r["push"] == p for r in pos) for p in ("supply", "toxin")},
               T5_s="pass" if not s_fail else "fail", T5_s_fail=s_fail[:20],
               T5_s2="pass" if not s2_fail else "fail", T5_s2_fail=s2_fail[:20],
               max_abs_sigma_chem_rel=max(abs(r["sigma_chem"]) / r["flux_scale"] for r in ok),
               max_x_dev=max(r["x_dev"] for r in ok),
               U=q([r["U"] for r in pos]), l1=q([r["l1"] for r in pos]), l_msd=q([r["l_msd"] for r in pos]),
               max_U=max((r["U"] for r in pos), default=None),
               example=max(pos, key=lambda r: r["U"]) if pos else None)
    valid = res["T5_s"] == "pass" and res["T5_s2"] == "pass"
    res["T5_1"] = ("U_C <= sigma_chem is false in general" if pos else "no counterexample found") if valid else "invalid"
    res["seconds"] = time.time() - t0
    json.dump(dict(res, rows=rows), open(ROOT / "results" / "e57_t5.json", "w"), indent=1, default=float)
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
