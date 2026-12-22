"""Main numbers of paper J from the CSV files. Run it in this folder. Needs numpy."""
import csv
import numpy as np
def rd(f):
    r = list(csv.DictReader(open(f"data/{f}", encoding="utf-8")))
    return {k: np.array([x[k] for x in r]) for k in r[0]}
F = lambda a: np.array([float(x) if x not in ("", "None") else np.nan for x in a])
def rank(x):
    _, inv, n = np.unique(x, return_inverse=True, return_counts=True); return (np.cumsum(n) - (n - 1) / 2)[inv]
rho = lambda x, y: float(np.corrcoef(rank(x), rank(y))[0, 1])
def partial(x, y, *z):
    Z = np.c_[np.ones(len(x)), *[rank(a) for a in z]]; q = lambda a: rank(a) - Z @ np.linalg.lstsq(Z, rank(a), rcond=None)[0]
    return float(np.corrcoef(q(x), q(y))[0, 1])
L = rd("linear_systems_2400.csv")
for f in "HR":
    i = (L["family"] == f) & (L["helpful"] == "1"); U, q, S = F(L["U_C"])[i], F(L["q_X"])[i], F(L["S_Z"])[i]
    only = (F(L["p"])[i] == 1) & (F(L["theta"])[i] == 0)
    print(f"family {f}: helpful {i.sum()}, H=1 only {only.sum()}, U_C<0 {(U < -1e-9).sum()}, median U_C/q_X {np.median(U/q):.4f}, "
          f"median S_Z/q_X {np.median(S/q):.4f}, rho(U_C,S_Z) {rho(U, S):.2f}, S_Z>l1 in all systems {(F(L['S_Z']) > F(L['l1']))[L['family'] == f].sum()}")
print("U_C <= q_X in all 2400:", bool((F(L["U_C"]) <= F(L["q_X"])).all()))
H = rd("homeostat_controls_800.csv"); i = H["version"] != "intact"
print(f"no feedback: largest |U_C| {abs(F(H['U_C'])[i]).max()}, median l1-l0 {np.median((F(H['l1'])-F(H['l0']))[i]):.3f}")
C = {k: F(v) for k, v in rd("networks_counts_by_n_m.csv").items()}; n = C["networks"]
print("networks", int(n.sum()), "U_C>1e-9:", round(C["U_C_above_1e-9"].sum() / n.sum(), 4), "by m:",
      {int(m): round(float(C["U_C_above_1e-9"][C["m_reactions"] == m].sum() / n[C["m_reactions"] == m].sum()), 3) for m in range(7)})
import os
name = "networks_all_500000.csv"; name = name if os.path.exists(f"data/{name}") else "networks_sample_100000.csv"
N = rd(name); v = F(N["voi_sim"]); ok = ~np.isnan(v) & (N["path"] == "1")
U, d, M, h = F(N["U_C"]), F(N["l1"]) - F(N["l0"]), F(N["I_Xh"]), F(N["sensor_helps"])
print(f"{name}, {ok.sum()} networks: rho with VoI: U_C {rho(U[ok], v[ok]):.3f}, l1-l0 {rho(d[ok], v[ok]):.3f}, I {rho(M[ok], v[ok]):.3f}, gate {rho(h[ok], v[ok]):.3f}")
o = ok & (h == 1); print(f"  helpful only: U_C {rho(U[o], v[o]):.3f}, l1-l0 {rho(d[o], v[o]):.3f}, I {rho(M[o], v[o]):.3f}")
p = U > 1e-9; q = F(N["q_X"]); s = F(N["sigma_chem"])
print(f"  U_C/q_X median {np.median((U/q)[p]):.3f}, U_C/sigma_chem median {np.median((U/s)[p]):.1e}, largest {np.max((U/s)[p]):.2f}, U_C<=q_X in all {bool((U <= q).all())}")
for f in ("evolution_linear_20000.csv", "evolution_chemical_10000.csv"):
    E = {k: F(x) for k, x in rd(f).items()}; y = E["mean_gain_new_environments"]; i = np.isfinite(y); g = (E["F_final"] - E["F_start"])[i]
    print(f"{f}: rho(lambda,U_C) {rho(E['lambda'], E['U_C_final']):.3f}, U_C>1e-9 {np.mean(E['U_C_final'] > 1e-9):.3f}, partial rho (gain) "
          f"{partial(E['U_C_final'][i], y[i], g):.3f}, (gain, lambda) {partial(E['U_C_final'][i], y[i], g, E['lambda'][i]):.3f}")
