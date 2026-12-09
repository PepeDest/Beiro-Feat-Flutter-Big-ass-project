"""Figures of the paper "Used information with a thermodynamic price" (paper_j/).

    python paper_j/make_figures.py          (from the repository root)

Reads results/e35_j3_crn.json, results/e36_j4_evolve.json and results/e37_j4c_chem.json. Writes
paper_j/figures/fig_j3.{pdf,png} and paper_j/figures/fig_j4.{pdf,png}.
Colors: the validated categorical palette of the dataviz skill (blue, orange, aqua). Every bar prints its value.
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "paper_j" / "figures"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, GRID = "#191919", "#d9d9d9"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#666666", "axes.labelcolor": TEXT, "xtick.color": TEXT,
                     "ytick.color": TEXT, "axes.spines.top": False, "axes.spines.right": False})


def load(name):
    return json.loads((ROOT / "results" / f"{name}.json").read_text())["results"]


def bars(ax, labels, vals, cis, colors):
    x = range(len(vals))
    ax.bar(x, vals, width=0.6, color=colors, edgecolor="white", linewidth=2)
    for i, (v, ci) in enumerate(zip(vals, cis)):
        if ci is not None:
            ax.plot([i, i], ci, color=TEXT, lw=1)
        end = v if ci is None else (max(v, ci[1]) if v >= 0 else min(v, ci[0]))
        ax.text(i, end + (0.02 if v >= 0 else -0.02), f"{v:+.2f}", ha="center", va="bottom" if v >= 0 else "top",
                color=TEXT, fontsize=8)
    ax.set_xticks(list(x))
    ax.set_xticklabels(labels)
    ax.axhline(0, color="#666666", lw=0.8)
    ax.yaxis.grid(True, color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def fig_j3():
    r = load("e35_j3_crn")
    by = r["J3f"]["by_m"]
    m = sorted(int(k) for k in by)
    use = [by[str(k)]["frac_use"] for k in m]
    helpful = [by[str(k)]["frac_helpful"] for k in m]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.8), gridspec_kw=dict(width_ratios=[1.4, 1]))
    a.plot(m, helpful, color=ORANGE, lw=2, marker="o", ms=4, label="the sensor helps")
    a.plot(m, use, color=BLUE, lw=2, marker="o", ms=4, label=r"$U_C>10^{-9}$")
    a.text(m[-1] + 0.3, helpful[-1], "sensor helps", color=TEXT, va="center", fontsize=8)
    a.text(m[-1] + 0.3, use[-1], r"$U_C>10^{-9}$", color=TEXT, va="center", fontsize=8)
    a.set_xlabel("number of internal reactions $m$")
    a.set_ylabel("fraction of networks")
    a.set_ylim(0, 0.6)
    a.set_xlim(-0.5, m[-1] + 4.5)
    a.yaxis.grid(True, color=GRID, lw=0.5)
    a.legend(frameon=False, loc="lower right", fontsize=8)
    a.set_title("(a) when chemistry uses information", fontsize=9, loc="left")
    h = r["J3h"]
    # post-hoc (experiments/e38b_j_referee.py): the yes/no gate "the sensor helps"
    g = json.loads((ROOT / "results" / "e38b_j_referee.json").read_text())["ablation"]
    MUTED = "#8a8a8a"
    bars(b, [r"$U_C$", r"$l(1)-l(0)$", r"$I(X;h)$", "helps?\n(post hoc)"],
         [h["U"]["rho"], h["vs_dl"]["rho_b"], h["vs_I"]["rho_b"], g["rho_gate"][0]],
         [h["U"]["ci"], None, None, g["rho_gate"][1:]], [BLUE, ORANGE, AQUA, MUTED])
    b.set_ylabel(r"Spearman $\rho$ with VoI$_{\rm sim}$")
    b.set_ylim(0, 0.95)
    b.set_title(f"(b) {h['n']:,} simulated networks".replace(",", " "), fontsize=9, loc="left")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig_j3.{ext}", dpi=200)
    plt.close(fig)


def fig_j4():
    r4, rc = load("e36_j4_evolve"), load("e37_j4c_chem")
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
    for ax, r, key, title in [(axes[0], r4, "J4c", "(a) linear agents (J4)"),
                              (axes[1], rc, "J4c-c", "(b) chemical networks (J4c)")]:
        d = r[key]
        vals = [d["partial_U"]["value"], d["partial_dl"]["value"], d["partial_I"]["value"]]
        cis = [d["partial_U"]["ci"], d["partial_dl"]["ci"], d["partial_I"]["ci"]]
        bars(ax, [r"$U_C$", r"$l(1)-l(0)$", r"$I(X;h)$"], vals, cis, [BLUE, ORANGE, AQUA])
        ax.set_title(f"{title}, n = {d['n']:,}".replace(",", " "), fontsize=9, loc="left")
        ax.set_ylim(-0.6, 0.15)
    axes[0].set_ylabel("partial $\\rho$ with the fitness\nin new environments")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig_j4.{ext}", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    fig_j3()
    fig_j4()
    print("wrote", sorted(p.name for p in OUT.iterdir()))
