"""Figures of paper K. Run from the repository root:  python paper_k/make_figures.py

fig1_theory.pdf: (a) K-hat on the real axis for a kernel with no real zero and for a kernel
                 with a real zero at s = 1 (Corollary 4.1). (b) The region of Corollary 4.2.
fig2_k1.pdf:     the fraction of "calm B" pathways in each model of family I (K1n, F = 10).

Colours: the reference palette of the dataviz skill (slot 1 blue, slot 2 orange), checked
with its validator (light mode: all checks pass, orange below 3:1 contrast, so the marks
carry text labels).
"""
import glob, json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'paper_k', 'figures')
BLUE, ORANGE = '#257de0', '#f47230'
INK, INK2, GRID = '#191919', '#666666', '#e5e5e5'

plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False,
                     'lines.linewidth': 2, 'pdf.fonttype': 42})


def fig1():
    lam = np.logspace(-2, 2, 400)
    kA = 1 / ((lam + 1) * (lam + 3))
    kB = (1 - lam) / ((lam + 1) * (lam + 3))
    fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.6))
    a = ax[0]
    a.axhline(0, color=INK2, lw=0.8)
    a.plot(lam, kA / kA.max(), color=BLUE)
    a.plot(lam, kB / kB.max(), color=ORANGE)
    a.set_xscale('log')
    a.set_ylim(-0.35, 1.1)
    a.set_xlabel(r'real rate $\lambda$')
    a.set_ylabel(r'$\hat K(\lambda)$ / max')
    a.text(0.012, 0.62, r'$1/((s+1)(s+3))$' + '\ncalm A', color=INK, fontsize=8)
    a.text(0.012, -0.27, r'$(1-s)/((s+1)(s+3))$' + ', calm B', color=INK, fontsize=8)
    a.plot([1], [0], 'o', ms=6, color=ORANGE, mec='white', mew=1.5)
    a.annotate('real zero', (1, 0), (0.035, 0.12), fontsize=8, color=INK,
               arrowprops=dict(arrowstyle='-', color=INK2, lw=0.8))
    a.set_title('(a) calm signal: Corollary 4.1', fontsize=9, loc='left', color=INK)
    b = ax[1]
    th = np.linspace(0, 90, 200)
    b.fill_between(th, 0, 90 - th, color=BLUE, alpha=0.18, lw=0)
    b.fill_between(th, 90 - th, 90, color=ORANGE, alpha=0.18, lw=0)
    b.plot(th, 90 - th, color=INK2, lw=1)
    b.text(12, 25, 'every bit counts', color=INK, fontsize=8)
    b.text(48, 68, 'wasted bits', color=INK, fontsize=8)
    b.set_xlim(0, 90); b.set_ylim(0, 90)
    b.set_xlabel(r'angle of the signal $\theta=\arctan(\Omega/\lambda)$ (deg)')
    b.set_ylabel(r'phase of the pathway $|\varphi|$ (deg)')
    b.set_title('(b) one oscillating mode: Corollary 4.2', fontsize=9, loc='left', color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'fig1_theory.pdf'))
    plt.close(fig)


def fig2():
    fr, nres = [], []
    for f in sorted(glob.glob(os.path.join(ROOT, 'cluster_out_k', 'k1n', 'k1n_BIOMD*.json'))):
        m = json.load(open(f))['result']
        if m.get('status') != 'ok' or 'famI' not in m or not m['famI']['out']:
            continue
        noise = np.array(m['famI']['noise_10'], bool)
        calm = np.array(m['famI']['calm_10'], bool)
        if (~noise).sum() == 0:
            continue
        fr.append(calm[~noise].mean()); nres.append(int((~noise).sum()))
    fr = np.array(fr); nres = np.array(nres)
    o = np.argsort(-fr, kind='stable')
    fr, nres = fr[o], nres[o]
    n_models, n_b = len(fr), int((fr > 0).sum())
    fig, a = plt.subplots(figsize=(6.6, 2.4))
    x = np.arange(1, n_models + 1)
    a.bar(x[fr > 0], fr[fr > 0], width=0.8, color=ORANGE, lw=0)
    a.bar(x[fr == 0], np.full((fr == 0).sum(), 0.004), width=0.8, color=BLUE, lw=0)
    a.set_xlim(0, n_models + 1)
    a.set_ylim(0, 0.6)
    a.yaxis.grid(True, color=GRID, lw=0.6); a.set_axisbelow(True)
    a.set_xlabel('models of family I, sorted')
    a.set_ylabel('fraction "calm B"')
    a.text(n_b + 1, 0.35, f'{n_b} of {n_models} models have\nat least one "calm B" pathway', fontsize=8, color=INK)
    a.text(n_b + 2, 0.08, f'{n_models - n_b} models: all "calm A"', fontsize=8, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'fig2_k1.pdf'))
    plt.close(fig)
    return {'models': n_models, 'with_calm_B': n_b, 'resolved_pathways': int(nres.sum()),
            'pooled_frac': float((fr * nres).sum() / nres.sum())}


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    fig1()
    print(json.dumps(fig2()))
