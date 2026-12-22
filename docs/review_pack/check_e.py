"""Main closed-form numbers of paper E from Table S1. Run it in this folder. Needs numpy (2.0 or later)."""
import csv
from math import log, sqrt
import numpy as np
T = {r["parameter"]: float(r["value"]) for r in csv.DictReader(open("data/table_s1.csv", encoding="utf-8"))}
av, lam, G, t1, t2, Dn, tn = (T[k] for k in ("a_v", "lambda", "G", "tau_1", "tau_2", "D_n", "tau_n"))
w = np.logspace(-7, 5, 20001)
I = lambda f: 2 * np.trapezoid(f * w, np.log(w))
K = (G / t1) / ((1 / t2 + 1j * w) * (1 / t1 + 1 / t2 + 1j * w))
S = 2 * av * lam / (lam**2 + w**2); N = 2 * Dn / (1 / tn**2 + w**2); W = S * abs(K)**2 / N
P = lam / np.pi / (lam**2 + w**2); V1 = I(K.real * S) / (2 * np.pi)
def root(f):
    a, b = 1e-14, 1e14
    for _ in range(80):
        m = sqrt(a * b); a, b = (m, b) if f(m) < 0 else (a, m)
    return m
def e_z(d):
    H = lambda m: np.minimum(1, np.maximum(0, m * N * K.real / abs(K)**2))
    return I(H(root(lambda m: I(H(m) * K.real * S) - (1 - d) * V1 * 2 * np.pi))**2 * W) / I(W)
def e_a(d):
    H = lambda m: np.minimum(1, m * N / abs(K))
    return I(H(root(lambda m: I(H(m) * abs(K) * S) - (1 - d) * V1 * 2 * np.pi))**2 * W) / I(W)
def e_c(d, p=1.0):
    u = lambda n: np.minimum(1, np.sqrt(n * P / (2 * W * p)))
    return I(u(root(lambda n: I(P * np.log(u(n))) - log(1 - d)))**2 * W * p) / I(W * p)
print("beta (bits/s/mm^-2):", round(I(W) / (4 * np.pi) / log(2) * 1e-6, 5))
print("V(1) / (a_v Khat(lambda)):", V1 / (av * (G / t1) / ((1 / t2 + lam) * (1 / t1 + 1 / t2 + lam))))
for d in (0, 0.001, 0.01, 0.05, 0.1, 0.2, 0.5):
    print(f"delta={d}: e_C={e_c(d) if d else 1:.4f} gain={(1-d)**2:.4f} e_Z={e_z(d):.4f} e_A={e_a(d):.4f}")
for R in (2, 10, 100):
    r = [e_c(0.2, p) / 0.64 for wc in (0.1, 1, 10) for x in [w**2 / (w**2 + wc**2)] for p in (1 + (R-1)*x, R - (R-1)*x)]
    print(f"price ratio R={R}: cost ratio {min(r):.3f} to {max(r):.3f}")
print("kinase: correlation / bound =", round(V1 / sqrt(I(N) / (2 * np.pi) * av) / sqrt(I(W) / (4 * np.pi) / lam), 3))
c = list(csv.DictReader(open("data/receptor_check.csv", encoding="utf-8")))
for e in ("centred", "unbiased"):
    q = [abs(float(r[f"observed_{e}"]) - float(r["predicted_ratio"])) / max(3 * float(r[f"se_{e}"]), 0.01) for r in c]
    print(f"receptor, {e}: {sum(x > 1 for x in q)} of {len(q)} fail, largest {max(q):.2f} of the tolerance")
