"""Tests of the niche K code (docs/K.md): the labels of e42, the three computations of K in e43, and the residue
formula of e41 (Corollary 4.3). None of the tests needs libroadrunner or the BioModels files."""
import pathlib, sys
import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for p in (ROOT / "experiments", ROOT / "semcontrols" / "src"):
    sys.path.insert(0, str(p))

import e42_k1_biomodels as e42
import e43_k1_noise_floor as e43
import e41_k5_criterion as e41


def stable_system(rng, n=6, n_in=3, n_out=2):
    A = rng.normal(size=(n, n))
    A -= (np.max(np.real(np.linalg.eigvals(A))) + 0.5) * np.eye(n)
    return A, rng.normal(size=(n, n_in)), rng.normal(size=(n_out, n))


# ---------------------------------------------------------------- e42: K1a and the labels
def test_k1a_synthetic_kernels_pass():
    assert e42.synthetic()["verdict"] == "pass"


def test_transfer_matches_closed_form():
    A = np.array([[-1.0, 0.0], [1.0, -3.0]])
    B = np.array([[1.0], [0.0]])
    C = np.array([[0.0, 1.0]])
    s = np.array([0.5, 2.0, 1.0 + 1.0j])
    K = e42.transfer(A, B, C, s)[:, 0, 0]
    assert np.allclose(K, 1.0 / ((s + 1) * (s + 3)), rtol=1e-12)


def test_calm_label():
    x = np.linspace(0.1, 10, 200)
    positive = 1.0 / (1 + x)
    sign_change = (1 - x) / (1 + x) ** 2
    tiny_noise = positive.copy()
    tiny_noise[-1] = -1e-12                                  # below SIGN_TOL * max |K|: skipped
    lab = e42.calm_label(np.stack([positive, sign_change, tiny_noise], axis=1))
    assert lab.tolist() == [False, True, False]


def test_osc_label():
    z = np.array([1.0 + 0.0j, 1.0 + 0.1j])
    assert e42.osc_label(np.array([2.0 + 0.0j, 1.0 + 0.0j]), z).tolist() == [0, 0]        # phase 0: label A
    zb = np.array([1.0 + 10.0j])                                                            # theta close to pi/2
    assert e42.osc_label(np.array([1.0 + 1.0j]), zb).tolist() == [1]                      # |phi| > pi/2 - theta: B
    assert e42.osc_label(np.array([1e-14 + 1.0j]), zb).tolist() == [2]                    # Re K about 0: boundary


# ---------------------------------------------------------------- e43: K1n
def test_k1n_a_synthetic_kernels_pass():
    assert e43.synthetic()["verdict"] == "pass"


def test_k_three_agree_on_one_jacobian():
    rng = np.random.default_rng(7)
    A, B, C = stable_system(rng)
    s = np.concatenate([np.geomspace(1e-2, 1e2, 20), 1.0 + 1j * np.geomspace(1e-2, 1e2, 5)])
    Ka, Kb, Kc = e43.k_three(A, A, C, B, B, s)
    assert np.allclose(Ka, Kb, rtol=1e-10, atol=1e-14)
    assert np.array_equal(Ka, Kc)


def test_noise_floor_marks_unresolved_pathway():
    rng = np.random.default_rng(11)
    A, B, C = stable_system(rng, n_in=1, n_out=1)
    A2 = A + 1e-3 * rng.normal(size=A.shape)                    # a second Jacobian with a large error
    r = float(np.exp(np.mean(np.log(np.abs(np.linalg.eigvals(A))))))
    L = e43.labels(A, A2, C, B * 1e-6, B * 1e-6 + 1e-3, r)    # K_c differs from K_a everywhere
    assert bool(L["noise_10"][0, 0])


# ---------------------------------------------------------------- e41: Corollary 4.3 (the residues)
@pytest.mark.parametrize("i", [0, 1, 2])
def test_residue_formula_against_frequency_grid(i):
    from semcontrols.usedflow import _Spec, GRID
    sy, chan = e41.j1_system("R", i)
    s, r, deg = e41.residues(sy["B"], sy["D"], sy["X"], sy["h"], sy["T"], chan)
    assert not deg
    sp = _Spec(sy["B"], sy["D"], sy["S"], sy["X"], sy["h"], sy["T"], chan, GRID)
    z = 1j * sp.w
    vt1 = float(sp.S1[sp.iT, sp.iT])
    sc = float(np.max(np.abs(s)))
    for H in (e41.H_first(0.5, 1.0 / sc), e41.H_first(0.9, 10.0 / sc), e41.H_allpass(sc, 0.3 * sc)):
        var_grid = float(sp.var_T(sp.functionals(H(z) - 1.0)[0]))
        var_res = vt1 - e41.dV_res(s, r, H)
        assert abs(var_grid - var_res) <= 1e-3 * abs(vt1)       # K5 post hoc: the grid error is below 7e-4


def test_label_a_for_identity_like_residues():
    s = np.array([1.0 + 0j, 2.0 + 0j])
    r = np.array([1.0 + 0j, 0.5 + 0j])                          # Phi(t) > 0 for all t and Psi > 0
    assert e41.label(s, r)[0] == "a"
    assert e41.label(s, -r)[0] == "b"
