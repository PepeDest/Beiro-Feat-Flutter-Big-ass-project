"""Figure of the letter "Semantic information of a measured signalling pathway: E. coli chemotaxis" (paper_e/).

    python paper_e/make_figures.py          (from the repository root)

Uses the solver of experiments/e30_e_coli.py with the central values of Table S1 of Mattingly et al. (2021).
Writes paper_e/figures/fig_e.{pdf,png}. Colors: the validated categorical palette of the dataviz skill.
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
import e30_e_coli as e                                   # noqa: E402

OUT = ROOT / "paper_e" / "figures"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, GRID, MUTED = "#191919", "#d9d9d9", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT, "xtick.color": TEXT,
                     "ytick.color": TEXT, "axes.spines.top": False, "axes.spines.right": False})


def main():
    p = {k: v for k, (v, s) in e.P0.items()}
    grid = e.Grid()
    S, K, N = e.spectra(grid.w, p)
    _, SZ, _, HZ, _ = e.solve(p, grid, "Z")
    _, SA, _, HA, _ = e.solve(p, grid, "A")
    I_full = e.solve(p, grid, "Z")[0]
    w = grid.w
    k = (w > 1e-3) & (w < 1e2)
    w0 = w[k][np.argmax(np.real(K[k]) < 0)]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.6))
    a.semilogx(w[k], np.real(K[k]) / np.abs(K[k]), color=BLUE, lw=2)
    a.axhline(0, color=MUTED, lw=0.8)
    a.axvline(w0, color=MUTED, lw=1.2, ls="--")
    a.text(w0 * 1.15, 0.6, rf"$\omega={w0:.2f}$ rad/s", color=TEXT, fontsize=8)
    a.set_xlabel(r"frequency $\omega$ (rad/s)")
    a.set_ylabel(r"$\mathrm{Re}\,K/|K|=\cos(\arg K)$")
    a.set_title("(a) the kinase response", fontsize=9, loc="left")
    a.yaxis.grid(True, color=GRID, lw=0.5)
    b.semilogx(w[k], HZ[k], color=BLUE, lw=2, label=f"class Z, $e_Z={SZ / I_full:.3f}$")
    b.semilogx(w[k], np.abs(HA[k]), color=ORANGE, lw=2, label=f"class A, $e_A={SA / I_full:.3f}$")
    b.axvline(w0, color=MUTED, lw=1.2, ls="--")
    b.set_xlabel(r"frequency $\omega$ (rad/s)")
    b.set_ylabel(r"best garbling $|H(\omega)|$")
    b.set_ylim(-0.02, 1.05)
    b.set_title("(b) the information that the drift needs", fontsize=9, loc="left")
    b.legend(frameon=False, fontsize=7, loc="lower left")
    b.yaxis.grid(True, color=GRID, lw=0.5)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig_e.{ext}", dpi=200)
    plt.close(fig)
    print(f"e_Z = {SZ / I_full:.4f}, e_A = {SA / I_full:.4f}, Re K < 0 above {w0:.3f} rad/s")


if __name__ == "__main__":
    main()
