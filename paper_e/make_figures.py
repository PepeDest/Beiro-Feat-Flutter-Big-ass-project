"""Figure of the letter on causal semantic information in E. coli chemotaxis (paper_e/).

    python paper_e/make_figures.py          (from the repository root)

Uses the solvers of experiments/e39_e_causal.py (classes A and Z) and experiments/e40_e_exact.py (the exact causal
optimum of Theorem 3), with the central values of Table S1 of Mattingly et al. (2021). Writes
paper_e/figures/fig_e.{pdf,png}. Colors: the validated categorical palette of the dataviz skill.
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
import e30_e_coli as e30                                  # noqa: E402
import e39_e_causal as e39                                # noqa: E402
import e40_e_exact as e40                                 # noqa: E402

OUT = ROOT / "paper_e" / "figures"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, GRID, MUTED = "#191919", "#d9d9d9", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT, "xtick.color": TEXT,
                     "ytick.color": TEXT, "axes.spines.top": False, "axes.spines.right": False})


def best(P, Hm, target):
    lo, hi = 0.0, 1.0
    while P.V(Hm(hi)) < target:
        hi *= 2
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if P.V(Hm(mid)) < target else (lo, mid)
    return np.abs(Hm(hi))


def main():
    p = e40.central()
    g = e30.Grid()
    P = e39.Problem(p, g)
    deltas = np.r_[0.0, np.geomspace(1e-3, 0.5, 30)]
    eA = [P.closed("A", (1 - d) * P.V1) for d in deltas]
    eZ = [P.closed("Z", (1 - d) * P.V1) for d in deltas]
    eC = [1.0] + [e40.e_exact(p, d, g)[0] for d in deltas[1:]]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.7))
    a.plot(deltas, eC, color=BLUE, lw=2, label="causal (exact)")
    a.plot(deltas, eZ, color=ORANGE, lw=2, label="real, no time shift (Z)")
    a.plot(deltas, eA, color=AQUA, lw=2, label="any filter (A)")
    a.plot(deltas, (1 - deltas) ** 2, color=MUTED, lw=1.2, ls=":", label=r"gain only, $(1-\delta)^2$")
    a.set_xlabel(r"allowed loss of drift $\delta$")
    a.set_ylabel("fraction of bits needed $e$")
    a.set_ylim(0, 1.03)
    a.set_xlim(0, 0.5)
    a.yaxis.grid(True, color=GRID, lw=0.5)
    a.legend(frameon=False, fontsize=7, loc="upper right")
    a.set_title("(a) bits needed against the loss", fontsize=9, loc="left")
    d0 = 0.1
    w = g.w
    k = (w > 1e-3) & (w < 1e2)
    uC = e40.modulus(w, p, d0, g.q)[0]
    K, N = P.K, P.N
    Hz = lambda mu: np.clip(mu * N * np.real(K) / np.abs(K) ** 2, 0.0, 1.0)
    Ha = lambda mu: np.minimum(1.0, mu * N / np.abs(K)) * np.exp(-1j * np.angle(K))
    hz, ha = best(P, Hz, (1 - d0) * P.V1), best(P, Ha, (1 - d0) * P.V1)
    b.semilogx(w[k], uC[k], color=BLUE, lw=2, label="causal")
    b.semilogx(w[k], hz[k], color=ORANGE, lw=2, label="Z")
    b.semilogx(w[k], ha[k], color=AQUA, lw=2, label="A")
    b.set_xlabel(r"frequency $\omega$ (rad/s)")
    b.set_ylabel(r"best garbling $|H(\omega)|$")
    b.set_ylim(-0.02, 1.05)
    b.yaxis.grid(True, color=GRID, lw=0.5)
    b.legend(frameon=False, fontsize=7, loc="lower left")
    b.set_title(rf"(b) the best garblings at $\delta={d0}$", fontsize=9, loc="left")
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig_e.{ext}", dpi=200)
    plt.close(fig)
    for d, c, z, x in zip(deltas, eC, eZ, eA):
        print(f"delta {d:.4f}  eC {c:.4f}  eZ {z:.4f}  eA {x:.4f}")


if __name__ == "__main__":
    main()
