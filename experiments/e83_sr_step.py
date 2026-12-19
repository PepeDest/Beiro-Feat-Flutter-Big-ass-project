"""SR: the step response decides. Rules: docs/SR.md (committed before the checks).

Usage:
  python experiments/e83_sr_step.py --theorem      # SR-t  -> results/e83_sr_theorem.json
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from e77_s1_retina import R_GRID, THETA  # noqa: E402

RES = HERE.parent / "results"
SEED = 20261221
NK = 30


def poisson(r, theta=THETA):
    return (1 - r ** 2) / (1 - 2 * r * np.cos(theta) + r ** 2)


def ktilde(k, r):
    return np.vander(np.atleast_1d(r), len(k), increasing=True) @ k


def ktilde_abel(k, r):
    """(1 - r) sum_n S_n r^n, with S_n = S_inf for n >= len(k) - 1 (exact tail)."""
    S = np.cumsum(k)
    n = len(k) - 1
    r = np.atleast_1d(r)
    head = np.vander(r, n, increasing=True) @ S[:n]
    return (1 - r) * (head + S[-1] * r ** n / (1 - r))


def odd_roots_01(k):
    """Real roots of K~ in (0, 1) with odd multiplicity (simple roots for random floats)."""
    c = np.trim_zeros(k[::-1], "f")             # highest power first
    if len(c) < 2:
        return []
    rt = np.roots(c)
    rr = sorted(x.real for x in rt if abs(x.imag) < 1e-9 and 0 < x.real < 1)
    out = []
    for x in rr:                               # keep a root if K~ changes sign across it
        a, b = ktilde(k, max(x - 1e-7, 1e-12))[0], ktilde(k, min(x + 1e-7, 1 - 1e-12))[0]
        if a * b < 0:
            out.append(x)
    return out


def random_kernel(rng):
    u = np.arange(NK)
    k = np.zeros(NK)
    for _ in range(rng.integers(1, 4)):
        d = rng.integers(0, 8)
        tau = rng.uniform(0.7, 5.0)
        x = np.clip(u - d, 0, None) / tau
        k += rng.choice([-1, 1]) * rng.uniform(0.2, 1.0) * x ** 3 * np.exp(-x)
    k /= np.abs(k).max()
    k += rng.uniform(0, 0.1) * rng.normal(size=NK)
    return k


def two_atom(k, r1, r2):
    """c1, c2 > 0 so that Phi_d(pi/2) = 0, with K~(r1) > 0 > K~(r2). Returns Phi_d on THETA and w0."""
    A, B = ktilde(k, r1)[0], ktilde(k, r2)[0]
    p1, p2 = poisson(r1, np.pi / 2), poisson(r2, np.pi / 2)
    c1, c2 = 1.0 / (A * p1), 1.0 / (-B * p2)    # c1 A p1 + c2 B p2 = 1 - 1 = 0
    phi = c1 * A * poisson(r1) + c2 * B * poisson(r2)
    return phi, c1 * A + c2 * B


def theorem(n=2000):
    rng = np.random.default_rng(SEED)
    fails = dict(a=0, b=0, c_root=0, c_phi=0, d=0, d_two_atom=0)
    cnt = dict(one_signed=0, opposite_ends=0, cross_and_back=0, cross_no_ktilde_change=0, ktilde_change=0,
               d_one_sign_on_band=0, d_change_on_band=0)
    a_max = 0.0
    band = R_GRID[(R_GRID >= 0.5) & (R_GRID <= 0.99)]
    for _ in range(n):
        k = random_kernel(rng)
        S = np.cumsum(k)
        kt = ktilde(k, R_GRID)
        err = np.abs(kt - ktilde_abel(k, R_GRID)).max() / np.abs(kt).max()
        a_max = max(a_max, err)
        if err >= 1e-10:
            fails["a"] += 1
        nz = np.nonzero(np.abs(S) > 0)[0]
        Sd, Sinf = S[nz[0]], S[-1]
        roots = odd_roots_01(k)
        one = (S >= 0).all() or (S <= 0).all()
        if roots:
            cnt["ktilde_change"] += 1
        if one:
            cnt["one_signed"] += 1
            if roots:
                fails["b"] += 1
        elif Sd * Sinf < 0:
            cnt["opposite_ends"] += 1
            if not roots:
                fails["c_root"] += 1
            else:
                lo = np.linspace(1e-4, 1 - 1e-4, 4001)
                v = ktilde(k, lo)
                r_pos, r_neg = lo[np.argmax(v)], lo[np.argmin(v)]
                phi, w0 = two_atom(k, r_pos, r_neg)
                if not (phi.max() > 0 and phi.min() < 0 and w0 != 0):
                    fails["c_phi"] += 1
        else:
            cnt["cross_and_back"] += 1
            if not roots:
                cnt["cross_no_ktilde_change"] += 1
        if roots:
            vb = ktilde(k, band)
            if (vb > 0).all() or (vb < 0).all():
                cnt["d_one_sign_on_band"] += 1
                s = np.sign(vb[0])
                for _ in range(200):
                    m = rng.integers(1, 5)
                    rj = rng.uniform(0.5, 0.99, m)
                    cj = rng.uniform(0.1, 1.0, m)
                    phi = sum(c * ktilde(k, r)[0] * poisson(r) for c, r in zip(cj, rj))
                    if not (s * phi > 0).all():
                        fails["d"] += 1
                        break
            else:
                cnt["d_change_on_band"] += 1
                phi, w0 = two_atom(k, band[np.argmax(vb)], band[np.argmin(vb)])
                if not (phi.max() > 0 and phi.min() < 0):
                    fails["d_two_atom"] += 1
    out = dict(n_kernels=n, a_max_rel_error=a_max, fails=fails, counts=cnt,
               verdict="pass" if sum(fails.values()) == 0 else "fail")
    (RES / "e83_sr_theorem.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    if "--theorem" in sys.argv:
        theorem()
