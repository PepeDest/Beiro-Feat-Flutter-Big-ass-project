"""Correction after the run of E7 (docs/E7.md, "Correction of the bound"). The pre-registered code used
rho_max^2 = 2R/lambda. The causal rate distortion of an Ornstein-Uhlenbeck process (the stationary Kalman-Bucy filter
with Duncan's theorem: R = lambda (sigma^2/D - 1) nats/s) gives rho_max^2 = R/(lambda + R), so R/lambda in the
shallow-gradient limit (R -> 0). The efficiencies of the run are then multiplied by sqrt(2). This script recomputes
them from the stored draws of the run, with the same code and seeds."""
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import e70_e7_stages as e  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]


def main():
    rng = np.random.default_rng(e.SEED)
    out = {}
    for nm in (1, 4):
        c = e.stages(e.CENTRAL, nm)
        mc = [e.stages(e.draw(rng), nm) for _ in range(e.N_MC)]
        for st in ("kinase", "CheY-P", "motor"):
            eff = np.array([m[st]["eff"] for m in mc]) * np.sqrt(2)
            out[f"motors_{nm}_{st}"] = [c[st]["eff"] * np.sqrt(2)] + np.percentile(eff, [2.5, 97.5]).tolist()
    # a numerical check of R(D) = lambda (sigma^2/D - 1): the Kalman-Bucy filter of an OU process
    lam, s2 = 0.862, 157.1
    checks = []
    for r in (10.0, 100.0, 1000.0):
        q = 2 * lam * s2
        P = r * (-lam + np.sqrt(lam ** 2 + q / r))            # stationary Riccati: q - 2 lam P - P^2 / r = 0
        R = P / (2 * r)                                       # Duncan: rate = mmse / (2 r)
        checks.append(dict(r=r, R=R, rho2=1 - P / s2, formula=R / (lam + R)))
    out["kalman_check"] = checks
    (ROOT / "results" / "e70b_e7_bound_fix.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
