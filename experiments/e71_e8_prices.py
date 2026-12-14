"""E8 (docs/E8.md, phase 6, step 3): bits with different prices. Theorem 3 of docs/E2.md with a price p(omega) per
bit: the cheapest causal garbling with V(H) >= (1 - delta) V(1) has the modulus u = min(1, sqrt(mu P / (2 w p))).

    python experiments/e71_e8_prices.py
"""
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from e30_e_coli import P0, Grid, spectra  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
DELTAS = [0.01, 0.05, 0.1, 0.2]
RATIOS = [2.0, 10.0, 100.0]
OMEGA_C = [0.1, 1.0, 10.0]
E2_TABLE = {0.01: 0.9789, 0.05: 0.8982, 0.1: 0.8035, 0.2: 0.6318}      # e_C exact, docs/E2.md


def price(w, kind, R, wc):
    x = w ** 2 / (w ** 2 + wc ** 2)
    if kind == "flat":
        return np.ones_like(w)
    if kind == "rising":                     # slow bits cost 1, fast bits cost R
        return 1 + (R - 1) * x
    return R - (R - 1) * x                   # falling: slow bits cost R, fast bits cost 1


def optimum(grid, p, pr, delta):
    S, K, N = spectra(grid.w, p)
    wt = S * np.abs(K) ** 2 / N
    P = p["lam"] / (np.pi * (p["lam"] ** 2 + grid.w ** 2))
    u_of = lambda mu: np.minimum(1.0, np.sqrt(mu * P / (2 * wt * pr)))
    g = lambda lmu: float((grid.q * P * np.log(u_of(np.exp(lmu)))).sum()) - np.log(1 - delta)
    lo, hi = -300.0, 300.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if g(mid) < 0 else (lo, mid)
    u = u_of(np.exp(hi))
    cost = float((grid.q * u ** 2 * wt * pr).sum() / (grid.q * wt * pr).sum())
    info = float((grid.q * u ** 2 * wt).sum() / (grid.q * wt).sum())
    vratio = float(np.exp((grid.q * P * np.log(u)).sum()))
    return cost, info, vratio


def main():
    p = {k: v for k, (v, s) in P0.items()}
    grid = Grid()
    out = {"E8_s": {}, "sets": {}}
    flat = {d: optimum(grid, p, price(grid.w, "flat", 1, 1), d) for d in DELTAS}
    dev = max(abs(flat[d][0] - E2_TABLE[d]) for d in DELTAS)
    out["E8_s"] = dict(flat=dict((str(d), flat[d][0]) for d in DELTAS), max_dev=dev,
                       verdict="pass" if dev <= 2e-4 else "fail")
    same = True
    for kind in ("rising", "falling"):
        for R in RATIOS:
            for wc in OMEGA_C:
                pr = price(grid.w, kind, R, wc)
                row = {}
                for d in DELTAS:
                    c, i, vr = optimum(grid, p, pr, d)
                    gain = (1 - d) ** 2
                    row[str(d)] = dict(cost_opt=c, gain=gain, ratio=c / gain, info_of_cost_opt=i,
                                       info_opt=flat[d][1], V_ratio=vr)
                    if d <= 0.2 and c < 0.975 * gain:
                        same = False
                out["sets"][f"{kind}_R{R:g}_wc{wc:g}"] = row
    out["E8_1"] = dict(verdict="every bit is worth about the same" if same else "prices matter",
                       worst=min((v["ratio"], k, d) for k, row in out["sets"].items() for d, v in row.items()))
    (ROOT / "results" / "e71_e8_prices.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(dict(E8_s=out["E8_s"], E8_1=out["E8_1"]), indent=1))
    for k, row in out["sets"].items():
        print(k, " ".join(f"d{d}: {v['ratio']:.3f}/{v['info_of_cost_opt']:.3f}" for d, v in row.items()))


if __name__ == "__main__":
    main()
