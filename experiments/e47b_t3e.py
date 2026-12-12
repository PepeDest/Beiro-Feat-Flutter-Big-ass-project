"""T3e of docs/T3.md again, with a lighter but exact form of |H| <= 1 (the first run used 12 GB of RAM at N = 200 and
stopped before the end).

The trace form (Dumitrescu, "Positive Trigonometric Polynomials and Signal Processing Applications", 2007): an FIR
filter h of length N has |H(e^{iw})| <= 1 at all w if and only if there is a matrix X of size N + 1 with
  X >= 0 (positive semidefinite), X[N, N] = 1, X[:N, N] = h, and sum_i X[i, i + k] = delta_{k0} for k = 0 .. N - 1.
(If X >= 0, the Schur complement gives Q = X[:N, :N] >= h h', so |H|^2 <= psi* Q psi = 1. The converse follows from the
spectral factorization of 1 - |H|^2.) One PSD block and N linear equalities, so cvxpy compiles it fast.

Each run writes its own file, so a crash loses one run only.

    python experiments/e47b_t3e.py N DT WHAT        (WHAT: a02 = T3a at delta 0.2, d10 = T3d at Omega/lambda = 10)
"""
import json, pathlib, sys, time
import numpy as np
import scipy.sparse as sps
import cvxpy as cp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e47_t3_sdp as t3                                      # noqa: E402

OUT = ROOT / "results" / "e47b_t3e"


def solve_trace(S, c, delta, N, dt):
    W = t3.gram(S, N, dt)
    cj = c(dt * np.arange(N))
    if cj[0] < 0:
        cj = -cj
    ev, V = np.linalg.eigh(W)
    R = (V * np.sqrt(np.clip(ev, 0, None))).T
    X = cp.Variable((N + 1, N + 1), PSD=True)
    h = X[:N, N]
    rows, cols = [], []
    for k in range(N):
        for i in range(N - k):
            rows.append(k)
            cols.append((i + k) * (N + 1) + i)            # X[i, i + k] in column-major vec of X
    T = sps.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, (N + 1) ** 2))
    e1 = np.zeros(N); e1[0] = 1.0
    cons = [T @ cp.vec(X, order="F") == e1, X[N, N] == 1, cj @ h >= (1 - delta) * cj[0]]
    prob = cp.Problem(cp.Minimize(cp.sum_squares(R @ h)), cons)
    t0 = time.time()
    prob.solve(solver=cp.CLARABEL)
    hv = np.asarray(X.value[:N, N]).ravel()
    om = np.linspace(0, np.pi / dt, 8001)
    Hmax = float(np.max(np.abs(np.exp(-1j * np.outer(om, dt * np.arange(N))) @ hv)))
    return dict(e=float(hv @ W @ hv / W[0, 0]), status=prob.status, sec=time.time() - t0, Hmax=Hmax,
                V_ratio=float(cj @ hv / cj[0]))


def main():
    N, dt, what = int(sys.argv[1]), float(eval(sys.argv[2])), sys.argv[3]
    if what == "a02":
        r = solve_trace(*t3.world("ou"), 0.2, N, dt)
    elif what == "d10":
        r = solve_trace(*t3.world("ou", 10.0), 0.0, N, dt)
    else:
        raise SystemExit("WHAT must be a02 or d10")
    r.update(N=N, dt=dt, what=what)
    OUT.mkdir(exist_ok=True)
    (OUT / f"{what}_N{N}.json").write_text(json.dumps(r, indent=1))
    print(r, flush=True)


if __name__ == "__main__":
    main()
