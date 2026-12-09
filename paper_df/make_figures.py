"""Figures of the paper "Zero-information controls in two agent models, and the free choices of CLD" (paper_df/).

    python paper_df/make_figures.py          (from the repository root)

Reads results/e27_d_rochester.json and results/e28_f_cld_map.json. Writes paper_df/figures/fig_d.{pdf,png} and
paper_df/figures/fig_f.{pdf,png}. Colors: the validated categorical palette of the dataviz skill.
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "paper_df" / "figures"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, GRID, MUTED = "#191919", "#d9d9d9", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT, "xtick.color": TEXT,
                     "ytick.color": TEXT, "axes.spines.top": False, "axes.spines.right": False})


def grid(ax):
    ax.yaxis.grid(True, color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def fig_d():
    d = json.loads((ROOT / "results" / "e27_d_rochester.json").read_text())
    d1, d2 = d["d1"], d["d2"]
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(width_ratios=[1.25, 1, 0.9]))
    # (a) the main set: V(eta) near the threshold
    m = d1["0"]
    eta, V, se = map(np.array, (m["curve"]["eta"], m["curve"]["V"], m["curve"]["se"]))
    k = eta < 0.15
    a.plot(eta[k], V[k], color=BLUE, lw=2)
    a.fill_between(eta[k], V[k] - 2 * se[k], V[k] + 2 * se[k], color=BLUE, alpha=0.2, lw=0)
    a.axvline(m["eta_c_pred"], color=ORANGE, lw=1.5, ls="--")
    a.axvline(m["eta_c_hat"], color=TEXT, lw=1, ls=":")
    a.text(m["eta_c_pred"] + 0.003, V[k].max() * 0.97, "Eq. (4)", color=TEXT, fontsize=8, va="top")
    a.text(m["eta_c_hat"] - 0.003, V[k].min() * 1.02, "fit", color=TEXT, fontsize=8, ha="right")
    a.set_xlabel(r"noise of the heading $\eta$")
    a.set_ylabel("mean life $V$")
    a.set_title(r"(a) forager, $v=20$, $R=4$", fontsize=9, loc="left")
    grid(a)
    # (b) the blind forager: the fraction of the gain that needs no information, against the speed
    sets = sorted((d1[s] for s in d1 if d1[s]["R"] == 4.0), key=lambda r: r["v"])
    v = [r["v"] for r in sets]
    f = [r["F_free"][0] for r in sets]
    lo = [r["F_free"][0] - r["F_free"][1] for r in sets]
    hi = [r["F_free"][2] - r["F_free"][0] for r in sets]
    b.errorbar(v, f, yerr=[lo, hi], color=BLUE, lw=2, marker="o", ms=4, capsize=0)
    for x, y in zip(v, f):
        b.text(x, y + 0.02, f"{y:.2f}", ha="center", fontsize=7, color=TEXT)
    b.set_xlabel("speed $v$")
    b.set_ylabel(r"$F_{\rm free}$ (blind agent)")
    b.set_ylim(0, 0.4)
    b.set_title("(b) forager, no information", fontsize=9, loc="left")
    grid(b)
    # (c) the blind Kuramoto agent
    names = [("fc", "full"), ("poisson", "Poisson"), ("sf", "scale-\nfree")]
    vals = [d2[t]["F_free"]["uniform"] for t, _ in names]
    x = np.arange(3)
    c.bar(x, [w[0] for w in vals], width=0.6, color=[BLUE, ORANGE, AQUA], edgecolor="white", linewidth=2)
    for i, w in enumerate(vals):
        c.plot([i, i], [w[1], w[2]], color=TEXT, lw=1)
        c.text(i, w[2] + 0.01, f"{w[0]:.3f}", ha="center", fontsize=7, color=TEXT)
    c.set_xticks(x)
    c.set_xticklabels([n for _, n in names])
    c.set_ylim(0, 0.4)
    c.set_title("(c) Kuramoto, blind", fontsize=9, loc="left")
    grid(c)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig_d.{ext}", dpi=200)
    plt.close(fig)


def fig_f():
    f = json.loads((ROOT / "results" / "e28_f_cld_map.json").read_text())
    times = [("chi3_tau", r"$\chi_3$ on $[0,\tau^*]$"), ("chi1_tau", r"$\chi_1$ at $\tau^*$"),
             ("chi3_V", r"$\chi_3$ on $[0,V]$"), ("own_half", r"$\chi$ at $V/2$")]
    fig, ax = plt.subplots(figsize=(6.4, 2.8))
    rng = np.random.default_rng(0)
    pos = {}
    for i, (key, _) in enumerate(times):
        for bias, col, dx in (("sub", BLUE, -0.12), ("raw", ORANGE, 0.12)):
            names = [n for n in f["choices"] if n.split("|")[3] == key and n.endswith(bias)]
            xs = i + dx + rng.uniform(-0.07, 0.07, len(names))
            pos.update({n: x for n, x in zip(names, xs)})
            ax.scatter(xs, [f["choices"][n]["auc"] for n in names], s=10, color=col, alpha=0.8, lw=0,
                       label=("bias subtracted" if bias == "sub" else "no bias correction") if i == 0 else None)
    for name in f["passing"]:
        ax.scatter([pos[name]], [f["choices"][name]["auc"]], s=45, facecolor="none", edgecolor=TEXT, lw=1,
                   label="the 4 passes" if name == f["passing"][0] else None)
    ax.axhline(0.5, color=MUTED, lw=1, ls="--")
    ax.text(-0.45, 0.505, "AUC = 0.5", fontsize=7, color=TEXT, va="bottom", ha="left")
    ax.set_xticks(range(4))
    ax.set_xticklabels([t for _, t in times])
    ax.set_ylabel("stratified AUC\nP(rock > oscillator)")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    grid(ax)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig_f.{ext}", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    fig_d()
    fig_f()
    print("wrote", sorted(p.name for p in OUT.iterdir()))
