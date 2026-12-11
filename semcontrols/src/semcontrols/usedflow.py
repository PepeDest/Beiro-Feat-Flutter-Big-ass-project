"""The used flow U_C of variational_life docs/J.md (J1, class C), for a LinearSystem.

U_C = min over causal filters H(w) = p / (1 + i w theta), p in [0, 1], theta >= 0, with V(H) >= V(1), of l(H) - l(0).
The filter acts on the channel: the sensor gets h_hat = H * h + xi instead of h, with xi a Gaussian noise that gives
h_hat the law of h. l(H) is the learning rate d/dtau I(X_{t+tau}; h_t) at 0+ of the agent X about h, and
V = -Var(target). H = 1 is the actual system, H = 0 the full scrambling of the channel.

This is a new copy of `Spec` and `class_C` of variational_life experiments/e33_j1_used_flow.py, with no imports from
that project.
"""
import numpy as np
from scipy.optimize import minimize

GRID = dict(n=28_000, lo=1e-6, hi=1e9)
P_GRID = np.linspace(0.0, 1.0, 51)
TH_GRID = np.concatenate([[0.0], np.geomspace(1e-3, 1e3, 61)])


def _grid(n, lo, hi):
    w = np.geomspace(lo, hi, n)
    dw = np.diff(w)
    q = np.zeros(n); q[:-1] += dw / 2; q[1:] += dw / 2
    return w, 2.0 * q                                   # the integrands are even in omega


class _Spec:
    """All quantities of l(H) are linear in Delta = H - 1 (docs/J.md, J1)."""

    def __init__(self, B, D, S, X, h, T, chan, grid):
        self.Bxx = B[np.ix_(X, X)]
        inp = -B[X, h]
        self.bs = np.where(chan, inp, 0.0)               # the channel: the input of h that the filter changes
        self.bp = np.where(chan, 0.0, inp)               # the push: the input of h into the target, not changed
        self.iT = X.index(T)
        w, q = _grid(**grid)
        G = np.linalg.inv(1j * w[:, None, None] * np.eye(len(X))[None] + self.Bxx[None])
        self.u = G @ self.bs
        self.v = G @ self.bp
        self.wq = q / (2 * np.pi) * 2 * D[h, h] / (B[h, h] ** 2 + w ** 2)
        self.S1 = S[np.ix_(X, X)].copy()
        self.c1 = S[X, h].copy()
        self.Shh = S[h, h]
        self.w = w

    def functionals(self, Delta):
        wq = self.wq if Delta.ndim == 1 else self.wq[:, None]
        R = np.real(np.einsum("n...,ni,nj->...ij", wq * Delta, self.u, np.conj(self.v)))
        dc = np.real(np.einsum("n...,ni->...i", wq * Delta, self.u))
        dk = np.real(np.sum(wq * Delta, axis=0))
        return R, dc, dk

    def learning(self, R, dc, dk):
        Sig = self.S1 + R + np.swapaxes(R, -1, -2)
        c = self.c1 + dc
        kap = self.Shh + dk
        cp = -(c @ self.Bxx.T) + self.bs * np.asarray(kap)[..., None] + self.bp * self.Shh
        A = Sig - c[..., :, None] * c[..., None, :] / self.Shh
        b = np.linalg.solve(A, cp[..., None])[..., 0]
        return np.sum(c * b, axis=-1) / self.Shh

    def l_of(self, Delta):
        return self.learning(*self.functionals(Delta))

    def var_T(self, R):
        return self.S1[self.iT, self.iT] + 2 * R[..., self.iT, self.iT]


def _class_C(sp):
    l0 = float(sp.l_of(-np.ones_like(sp.w)))
    vt1 = sp.S1[sp.iT, sp.iT]
    # relative tolerance (fix of 2026-12-11, docs/J.md, J3-tol): the old 1e-12 * (1 + |vt1|) was absolute for a
    # small Var(target), and the optimizer used it as a margin
    tol = 1e-12 * abs(vt1)
    allvals, best = [], (np.inf, None, None)
    R1, c1_, k1_ = sp.functionals(np.ones_like(sp.w))
    for th in TH_GRID:
        r = 1.0 / (1.0 + 1j * sp.w * th)
        Rr, cr, kr = sp.functionals(r)
        R = P_GRID[:, None, None] * Rr[None] - R1[None]  # Delta = p r - 1, so F(Delta) = p F(r) - F(1)
        dc = P_GRID[:, None] * cr[None] - c1_[None]
        dk = P_GRID * kr - k1_
        l = sp.learning(R, dc, dk)
        feas = sp.var_T(R) <= vt1 + tol
        allvals.append(l)
        for p, lv, ok in zip(P_GRID, l, feas):
            if ok and lv - l0 < best[0]:
                best = (lv - l0, p, th)

    def obj(y):
        p, th = float(np.clip(y[0], 0, 1)), float(np.exp(y[1]))
        R, dc, dk = sp.functionals(p / (1.0 + 1j * sp.w * th) - 1.0)
        l = float(sp.learning(R, dc, dk))
        pen = max(0.0, float(sp.var_T(R) - vt1 - tol))
        obj.ls.append(l)
        return l - l0 + 1e6 * pen
    obj.ls = []
    U, p, th = best
    if th and th > 0:
        r = minimize(obj, [p, np.log(th)], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=400))
        p2, th2 = float(np.clip(r.x[0], 0, 1)), float(np.exp(r.x[1]))
        D = p2 / (1.0 + 1j * sp.w * th2) - 1.0
        R, dc, dk = sp.functionals(D)
        if sp.var_T(R) <= vt1 + tol and float(sp.l_of(D)) - l0 < U:
            U, p, th = float(sp.l_of(D)) - l0, p2, th2
    lmin = float(min(np.min(np.concatenate(allvals)), min(obj.ls) if obj.ls else np.inf))
    return dict(U=float(U), p=float(p), theta=float(th), l0=l0, l1=float(sp.l_of(np.zeros_like(sp.w))),
                l_min_seen=lmin)


def used_flow(system, details=False, grid=GRID):
    """U_C of docs/J.md for a LinearSystem with one environment coordinate and one target coordinate.

    The channel is the input of h into the agent coordinates that are not in `target`. The push is the input of h into
    `target`. If the channel is zero, the filter does not change the law of the process, and U_C = 0 exactly.
    Otherwise h must be autonomous (no input from the agent). With details=True, returns a dict with U, the (p, theta)
    of the minimum, l(0), l(1) and the smallest l that the search saw."""
    if len(system.env) != 1:
        raise ValueError("used_flow needs one environment coordinate")
    h, X = system.env[0], list(system.agent)
    B, D, S = np.asarray(system.B, float), np.asarray(system.D, float), np.asarray(system.S, float)
    chan = np.array([a not in system.target for a in X])
    if not np.any(chan & (B[X, h] != 0)):
        out = dict(U=0.0, p=None, theta=None, l0=None, l1=None, l_min_seen=None, zero_channel=True)
        return out if details else 0.0
    if len(system.target) != 1:
        raise ValueError("used_flow needs one target coordinate when the channel is not zero")
    T = system.target[0]
    if np.any(B[h, X] != 0):
        raise ValueError("used_flow needs an autonomous environment (no input from the agent into h)")
    r = _class_C(_Spec(B, D, S, X, h, T, chan, grid))
    r["zero_channel"] = False
    return r if details else r["U"]
