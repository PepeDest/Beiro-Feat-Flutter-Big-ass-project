"""K1-v (docs/K1v.md): a variance viability with two inputs of the same signal (a garbled channel and a push).

V = -Var(y_o). V(H) - V(1) = Re sum_k b_k (H(s_k) - 1), b_k = 2 Res(G, s_k), G(s) = K_i(s) K_j(-s) S(s).
Run from the repository root:
    .venv/Scripts/python.exe experiments/e58_k1v.py --smoke
    .venv/Scripts/python.exe experiments/e58_k1v.py
"""
import argparse
import json
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import quad

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e42_k1_biomodels as e42  # noqa: E402

LAM_X = np.linspace(-4, 4, 401)
T_X = np.linspace(-4, 4, 201)
COND_MAX, GAP_TOL, NORM_TOL, ANG_TOL, POLE_TOL = 1e8, 1e-9, 1e-8, 1e-6, 1e-6
STEPS = (1e-6, 1e-5)
OUT = ROOT / "cluster_out_k" / "k1v"


def k1n_models():
    out = []
    for p in sorted((ROOT / "cluster_out_k" / "k1n").glob("k1n_*.json")):
        r = json.loads(p.read_text())["result"]
        fi = r.get("famI") if r.get("status") == "ok" else None
        if fi and len(set(fi["inp"])) >= 2:
            out.append(dict(id=r["id"], famI=fi))
    return out


def triples(fi):
    by = {}
    lab = {}
    for o, i, c, nz in zip(fi["out"], fi["inp"], fi["calm_10"], fi["noise_10"]):
        by.setdefault(o, []).append(i)
        lab[(o, i)] = "noise" if nz else ("B" if c else "A")
    return [(i, j, o) for o, ins in sorted(by.items()) for i in ins for j in ins if i != j], lab


def eig_form(A, Q, B, r):
    """Poles p and the residue weights beta[o, i, m] with K_oi(s) = sum_m beta / (s - p_m). None if degenerate."""
    p, V = np.linalg.eig(A)
    if np.linalg.cond(V) > COND_MAX:
        return None
    d = np.abs(p[:, None] - p[None, :]) + np.eye(len(p)) * 1e300
    if d.min() < GAP_TOL * r:
        return None
    CV = Q @ V
    VB = np.linalg.solve(V, B)
    return p, CV, VB


def points(ef, i, j, o, lam):
    """For each lam: the weights b (len(lam), 1 + n) at the points s = (lam, -p)."""
    p, CV, VB = ef
    bi = CV[o] * VB[:, i]                     # K_i(s) = sum bi / (s - p)
    aj = CV[o] * VB[:, j]                     # K_j(s) = sum aj / (s - p)
    Ki_lam = (bi[None, :] / (lam[:, None] - p[None, :])).sum(1)
    Kj_nlam = (aj[None, :] / (-lam[:, None] - p[None, :])).sum(1)
    Ki_np = (bi[None, :] / (-p[:, None] - p[None, :])).sum(1)          # K_i(-p_m)
    b_lam = -2.0 * Ki_lam * Kj_nlam
    b_m = -4.0 * lam[:, None] * aj[None, :] * Ki_np[None, :] / (lam[:, None] ** 2 - p[None, :] ** 2)
    return np.concatenate([b_lam[:, None], b_m], axis=1), np.concatenate([[np.nan], -p])


def v_phi(b, sp, lam, t):
    """v (len lam), phi (len lam, len t + 2): t grid, then t = 0, then t = inf (Psi)."""
    s = np.empty((len(lam), b.shape[1]), complex)
    s[:, 0] = lam
    s[:, 1:] = sp[None, 1:]
    v = np.real(b.sum(1))
    ph = np.empty((len(lam), len(t) + 2))
    for k, tt in enumerate(t):
        ph[:, k] = np.real((b * s / (s ** 2 + tt ** 2)).sum(1))
    ph[:, -2] = np.real((b / s).sum(1))
    ph[:, -1] = np.real((b * s).sum(1))
    return v, ph


def cone_meets_quadrant(v, ph):
    """True if a mixture of the points (v, ph) with weights >= 0 has v > 0 and ph < 0."""
    sv = np.max(np.abs(v))
    sp = np.max(np.abs(ph))
    if sv == 0 or sp == 0:
        return False
    x, y = v / sv, ph / sp
    keep = np.hypot(x, y) > NORM_TOL
    if not keep.any():
        return False
    a = np.sort(np.arctan2(y[keep], x[keep]))
    lo, hi = -np.pi / 2 + ANG_TOL, -ANG_TOL
    if np.any((a > lo) & (a < hi)):
        return True
    gaps = np.diff(np.concatenate([a, [a[0] + 2 * np.pi]]))
    k = int(np.argmax(gaps))
    if gaps[k] < np.pi:
        return True                                   # the points span the whole plane
    start = a[(k + 1) % len(a)]                       # the cone: from start, counterclockwise, width 2 pi - gap
    width = 2 * np.pi - gaps[k]
    for sh in (-2 * np.pi, 0.0, 2 * np.pi):
        s0 = start + sh
        if s0 < hi and s0 + width > lo:
            return True
    return False


def label(ef, i, j, o, r):
    lam = r * 10.0 ** LAM_X
    t = r * 10.0 ** T_X
    p = ef[0]
    ok = np.all(np.abs(lam[:, None] + p[None, :]) > POLE_TOL * lam[:, None], axis=1)
    lam = lam[ok]
    b, sp = points(ef, i, j, o, lam)
    v, ph = v_phi(b, sp, lam, t)
    if not np.any(v > NORM_TOL * np.max(np.abs(v))):
        return "N"
    for k in range(ph.shape[1]):
        if cone_meets_quadrant(v, ph[:, k]):
            return "B"
    return "A"


def direct_check(ef, A, Q, B, i, j, o, lam, Hf):
    """Residue form against a frequency integral. Returns (difference, Var(y))."""
    n = A.shape[0]
    I = np.eye(n)
    K = lambda s, col: Q[o] @ np.linalg.solve(s * I - A, B[:, col])
    S = lambda w: 2 * lam / (lam ** 2 + w ** 2)
    f = lambda w: np.real((Hf(1j * w) - 1) * K(1j * w, i) * np.conj(K(1j * w, j))) * S(w)
    g = lambda w: (abs(K(1j * w, i)) ** 2 + abs(K(1j * w, j)) ** 2
                   + 2 * np.real(K(1j * w, i) * np.conj(K(1j * w, j)))) * S(w)
    sc = max(np.max(np.abs(ef[0])), lam)
    bps = np.unique(np.concatenate([[0.0], np.geomspace(sc * 1e-8, sc * 1e8, 33), np.abs(ef[0].imag), [lam]]))
    bps = np.sort(bps)
    ip = lambda fun: sum(quad(fun, a, c, epsabs=0, epsrel=1e-11, limit=400)[0] for a, c in zip(bps[:-1], bps[1:])) \
        + quad(fun, bps[-1], np.inf, epsabs=0, epsrel=1e-11, limit=400)[0]
    dvar = (2 / np.pi) * ip(f)                         # Var(H) - Var(1), both signs of omega
    var1 = (1 / np.pi) * ip(g)
    b, sp = points(ef, i, j, o, np.array([lam]))
    s = np.concatenate([[lam], sp[1:]])
    dV_res = float(np.real((b[0] * (Hf(s) - 1)).sum()))
    return abs(dV_res - (-dvar)), var1


def run_model(rec):
    t0 = time.time()
    path = e42.DATA / f"{rec['id']}.xml"
    out = dict(id=rec["id"])
    res = []
    try:
        for st in STEPS:
            e42.FD_STEP = st
            rr, status = e42.load_model(path)
            if status != "ok":
                out["status"] = f"load_{status}"
                return out
            res.append(rr)
    except Exception as e:
        out.update(status="load_error", error=str(e)[:200])
        return out
    finally:
        e42.FD_STEP = 1e-6
    tri, lab = triples(rec["famI"])
    r = res[0]["r"]
    efs = [eig_form(x["A"], x["Q"], x["fam"]["I"][0], x["r"]) for x in res]
    out.update(status="ok", n_triples=len(tri))
    if any(e is None for e in efs):
        out["degenerate"] = True
        out["rows"] = [dict(i=i, j=j, o=o, label="degenerate", k1n=lab[(o, i)]) for i, j, o in tri]
        out["sec"] = time.time() - t0
        return out
    rows = []
    for i, j, o in tri:
        l1 = label(efs[0], i, j, o, r)
        l2 = label(efs[1], i, j, o, r)
        rows.append(dict(i=i, j=j, o=o, label=l1 if l1 == l2 else "unresolved", l1=l1, l2=l2, k1n=lab[(o, i)]))
    out["rows"] = rows
    # K1v-c
    rng = np.random.default_rng([5801, int(rec["id"][-6:])])
    pick = rng.choice(len(tri), size=min(3, len(tri)), replace=False) if tri else []
    chk = []
    x = res[0]
    for q in pick:
        i, j, o = tri[q]
        for _ in range(2):
            lam = r * 10.0 ** rng.uniform(-2, 2)
            pp, th = rng.uniform(0.1, 0.95), 10.0 ** rng.uniform(-2, 2) / r
            for Hf in (lambda s: pp / (1 + s * th), lambda s: (1 - s * th) / (1 + s * th)):
                try:
                    d, var1 = direct_check(efs[0], x["A"], x["Q"], x["fam"]["I"][0], i, j, o, lam, Hf)
                    chk.append(dict(dev=float(d), var=float(var1), ok=bool(d <= 1e-6 * var1)))
                except Exception as e:
                    chk.append(dict(error=str(e)[:150], ok=False))
    out["check"] = chk
    out["sec"] = time.time() - t0
    return out


def _work(rec):
    try:
        return run_model(rec)
    except Exception as e:
        return dict(id=rec["id"], status="error", error=f"{type(e).__name__}: {str(e)[:200]}")


def analyze():
    rows, chk, models = [], [], []
    for p in sorted(OUT.glob("BIOMD*.json")):
        d = json.loads(p.read_text())
        models.append(dict(id=d["id"], status=d.get("status"), n=d.get("n_triples", 0), deg=d.get("degenerate", False)))
        for x in d.get("rows", []):
            rows.append(dict(x, id=d["id"]))
        chk += d.get("check", [])
    from collections import Counter
    cnt = Counter(x["label"] for x in rows)
    n_ok = sum(c["ok"] for c in chk)
    res = dict(n_models=len(models), models_status=Counter(m["status"] for m in models),
               n_degenerate_models=sum(m["deg"] for m in models), n_triples=len(rows), counts=dict(cnt),
               K1v_c=dict(n=len(chk), n_ok=n_ok, frac=n_ok / max(len(chk), 1),
                          max_rel=max((c["dev"] / c["var"] for c in chk if "dev" in c and c["var"] > 0), default=None)))
    res["K1v_c"]["verdict"] = "pass" if len(chk) and n_ok >= 0.95 * len(chk) else "fail"
    helpful = [x for x in rows if x["label"] in ("A", "B")]
    res["K1v_1"] = dict(n_helpful=len(helpful), frac_B_pooled=sum(x["label"] == "B" for x in helpful) / max(len(helpful), 1))
    per = {}
    for x in helpful:
        per.setdefault(x["id"], []).append(x["label"] == "B")
    fr = [np.mean(v) for v in per.values()]
    res["K1v_1"].update(n_models_helpful=len(per), frac_B_median_over_models=float(np.median(fr)) if fr else None,
                        n_models_with_B=sum(np.any(v) for v in per.values()))
    cmp_ = [x for x in helpful if x["k1n"] in ("A", "B")]
    agree = sum(x["label"] == x["k1n"] for x in cmp_)
    res["K1v_2"] = dict(n=len(cmp_), agree=agree, frac=agree / max(len(cmp_), 1),
                        table={f"{a}->{b}": sum(x["k1n"] == a and x["label"] == b for x in cmp_)
                               for a in "AB" for b in "AB"})
    res["K1v_2"]["verdict"] = "same answer" if res["K1v_2"]["frac"] >= 0.9 else "different answer"
    for a in "AB":
        sub = [x for x in cmp_ if x["k1n"] == a]
        res["K1v_3_channel_" + a] = dict(n=len(sub), frac_B=sum(x["label"] == "B" for x in sub) / max(len(sub), 1))
    if res["K1v_c"]["verdict"] != "pass":
        res["note"] = "K1v-c failed: K1v-1 to K1v-3 are invalid"
    json.dump(res, open(ROOT / "results" / "e58_k1v.json", "w"), indent=1, default=float)
    print(json.dumps(res, indent=1, default=float))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--analyze", action="store_true")
    a = ap.parse_args()
    if a.analyze:
        return analyze()
    recs = k1n_models()
    if a.smoke:
        recs = sorted(recs, key=lambda r: len(r["famI"]["inp"]))[:3]
        for rec in recs:
            d = _work(rec)
            print(d["id"], d.get("status"), d.get("n_triples"), d.get("sec"),
                  {k: sum(x["label"] == k for x in d.get("rows", [])) for k in ("A", "B", "N", "unresolved", "degenerate")},
                  [round(c.get("dev", -1) / max(c.get("var", 1e-300), 1e-300), 12) for c in d.get("check", [])])
        return
    OUT.mkdir(parents=True, exist_ok=True)
    todo = [r for r in recs if not (OUT / f"{r['id']}.json").exists()]
    print("models", len(recs), "to do", len(todo), flush=True)
    with ProcessPoolExecutor(3) as ex:
        for d in ex.map(_work, todo):
            (OUT / f"{d['id']}.json").write_text(json.dumps(d, default=float))
            print(d["id"], d.get("status"), d.get("n_triples"), f"{d.get('sec', 0):.0f}s", flush=True)
    analyze()


if __name__ == "__main__":
    main()
