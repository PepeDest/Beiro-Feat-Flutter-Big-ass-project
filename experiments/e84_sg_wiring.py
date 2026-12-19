"""SG: the wiring diagram decides. Rules: docs/SG.md (committed before this code).

Usage:
  python experiments/e84_sg_wiring.py --theorem              # SG-t  -> results/e84_sg_theorem.json
  python experiments/e84_sg_wiring.py --data [--workers 3]   # SG-1, SG-2, SG-3 -> results/e84_sg_data.json
"""
import json
import pathlib
import sys
import time

import networkx as nx
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
RES = ROOT / "results"
K1OUT = ROOT / "cluster_out_k" / "k1"
OUTDIR = ROOT / "cluster_out_k" / "sg"
SEED = 20261222
EDGE_TOL = 1e-9
MAX_PATHS = 20000
MAX_RESTS = 2000
MAX_SEC = 30.0
GRID = np.geomspace(1e-4, 1e4, 2001)


# --------------------------------------------------------------------------------------------- core
def graph_of(J, tol):
    n = J.shape[0]
    G = nx.DiGraph()
    G.add_nodes_from(range(n))
    thr = tol * np.abs(J).max()
    v, w = np.nonzero(np.abs(J) > thr)
    for a, b in zip(v, w):
        if a != b:
            G.add_edge(int(b), int(a))          # edge w -> v for J[v, w]
    return G


def classify(J, b, o, r, tol=EDGE_TOL, t0=None):
    """The class of one pathway (docs/SG.md). Returns (class, details)."""
    t0 = time.time() if t0 is None else t0
    n = J.shape[0]
    G = graph_of(J, tol)
    bthr = tol * np.abs(b).max()
    entries = [int(e) for e in np.nonzero(np.abs(b) > bthr)[0]]
    reach_o = nx.ancestors(G, o) | {o}
    from_e = set()
    for e in entries:
        from_e |= nx.descendants(G, e) | {e}
    keep = reach_o & from_e
    H = G.subgraph(keep)
    signs = set()
    paths = []
    npaths = 0
    for e in entries:
        if e not in keep:
            continue
        if e == o:
            it = iter([[o]])
        else:
            it = nx.all_simple_paths(H, e, o)
        for p in it:
            npaths += 1
            s = np.sign(b[e]) * np.prod([np.sign(J[p[k + 1], p[k]]) for k in range(len(p) - 1)])
            signs.add(float(s))
            if len(signs) > 1:
                return "incoherent", dict(n_paths_seen=npaths)
            if len(paths) <= MAX_RESTS:
                paths.append(p)
            if npaths > MAX_PATHS or time.time() - t0 > MAX_SEC:
                return "undecided", dict(n_paths_seen=npaths, reason="paths or time")
    if npaths == 0:
        return "no path", {}
    if npaths > MAX_RESTS:
        return "undecided", dict(n_paths_seen=npaths, reason="rests")
    allv = np.arange(n)
    for p in paths:
        rest = np.setdiff1d(allv, p)
        if len(rest):
            ev = np.linalg.eigvals(J[np.ix_(rest, rest)])
            if np.any((np.abs(ev.imag) <= 1e-9 * r) & (ev.real > 1e-9 * r)):
                return "coherent, rest unstable", dict(n_paths=npaths)
        if time.time() - t0 > MAX_SEC:
            return "undecided", dict(n_paths_seen=npaths, reason="time")
    return "coherent", dict(n_paths=npaths, sign=float(next(iter(signs))))


def path_sum(J, b, o, s):
    """Lemma SG: sum over paths of b_e w(P) det(sI - J[rest])."""
    n = J.shape[0]
    G = graph_of(J, 0.0)
    tot = 0.0
    for e in np.nonzero(b)[0]:
        e = int(e)
        it = [[o]] if e == o else nx.all_simple_paths(G, e, o)
        for p in it:
            w = b[e] * np.prod([J[p[k + 1], p[k]] for k in range(len(p) - 1)])
            rest = np.setdiff1d(np.arange(n), p)
            d = np.linalg.det(s * np.eye(len(rest)) - J[np.ix_(rest, rest)]) if len(rest) else 1.0
            tot += w * d
    return tot


def ktf(J, b, o, s):
    n = J.shape[0]
    return np.array([np.linalg.solve(x * np.eye(n) - J, b)[o] for x in np.atleast_1d(s)])


# --------------------------------------------------------------------------------------------- SG-t
def random_net(rng):
    n = int(rng.integers(4, 13))
    p = rng.uniform(0.15, 0.5)
    J = np.where(rng.random((n, n)) < p, rng.normal(0, 1, (n, n)), 0.0)
    np.fill_diagonal(J, -rng.uniform(0.5, 3.0, n))
    b = np.zeros(n)
    for e in rng.choice(n, int(rng.integers(1, 4)), replace=False):
        b[e] = rng.choice([-1, 1]) * rng.uniform(0.3, 1.0)
    o = int(rng.integers(0, n))
    return J, b, o


def stable(J):
    return np.linalg.eigvals(J).real.max() < -1e-9


def make_coherent(J, b, o, rng):
    """Set the signs of the edges used by some entry->o path so that all paths have one sign (gauge g)."""
    n = J.shape[0]
    g = rng.choice([-1.0, 1.0], n)
    G = graph_of(J, 0.0)
    used = set()
    for e in np.nonzero(b)[0]:
        e = int(e)
        if e == o:
            continue
        for p in nx.all_simple_paths(G, e, o):
            used |= {(p[k], p[k + 1]) for k in range(len(p) - 1)}
    J = J.copy()
    for (w, v) in used:
        J[v, w] = abs(J[v, w]) * g[v] * g[w]
    b = b.copy()
    for e in np.nonzero(b)[0]:
        b[e] = abs(b[e]) * g[e]
    return J, b


def theorem():
    rng = np.random.default_rng(SEED)
    # (a) Lemma SG
    errs, na = [], 0
    while na < 1000:
        J, b, o = random_net(rng)
        if not stable(J):
            continue
        na += 1
        for s in np.exp(rng.uniform(np.log(0.01), np.log(100), 5)):
            n = J.shape[0]
            lhs = ktf(J, b, o, s)[0] * np.linalg.det(s * np.eye(n) - J)
            rhs = path_sum(J, b, o, s)
            errs.append(abs(lhs - rhs) / max(abs(lhs), abs(rhs), 1e-300))
    a_max = float(max(errs))
    # (b) coherent networks
    nb, fails_b, tries = 0, 0, 0
    while nb < 2000:
        tries += 1
        J, b, o = random_net(rng)
        J, b = make_coherent(J, b, o, rng)
        if not stable(J):
            continue
        c, _ = classify(J, b, o, 1.0, tol=0.0)
        if c != "coherent":
            continue
        nb += 1
        K = ktf(J, b, o, GRID)
        if not ((K > 0).all() or (K < 0).all()):
            fails_b += 1
    # (c) incoherent networks
    nc, change = 0, 0
    while nc < 2000:
        J, b, o = random_net(rng)
        if not stable(J):
            continue
        c, _ = classify(J, b, o, 1.0, tol=0.0)
        if c != "incoherent":
            continue
        nc += 1
        K = ktf(J, b, o, GRID)
        big = np.abs(K) > 1e-8 * np.abs(K).max()
        if (K[big] > 0).any() and (K[big] < 0).any():
            change += 1
    out = dict(a_n_networks=na, a_max_rel_error=a_max, b_n_networks=nb, b_tries=tries, b_fails=fails_b,
               c_n_incoherent=nc, c_with_sign_change=change, c_fraction=change / nc,
               verdict="pass" if a_max < 1e-9 and fails_b == 0 else "fail")
    (RES / "e84_sg_theorem.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    return out


def theorem_posthoc():
    """Post hoc (not a rule): SG-t (a) again with the same networks, split by "a path exists"."""
    rng = np.random.default_rng(SEED)
    with_path, no_path_abs, na, n_nopath = [], [], 0, 0
    while na < 1000:
        J, b, o = random_net(rng)
        if not stable(J):
            continue
        na += 1
        n = J.shape[0]
        G = graph_of(J, 0.0)
        has = any(e == o or nx.has_path(G, int(e), o) for e in np.nonzero(b)[0])
        n_nopath += not has
        for x in np.exp(rng.uniform(np.log(0.01), np.log(100), 5)):
            lhs = ktf(J, b, o, x)[0] * np.linalg.det(x * np.eye(n) - J)
            rhs = path_sum(J, b, o, x)
            if has:
                with_path.append(abs(lhs - rhs) / max(abs(lhs), abs(rhs), 1e-300))
            else:
                scale = np.abs(b).max() * abs(np.linalg.det(x * np.eye(n) - J))
                no_path_abs.append(abs(lhs - rhs) / scale)
    out = dict(n_networks=na, n_no_path=n_nopath, max_rel_error_with_path=float(max(with_path)),
               max_error_no_path_relative_to_b_det=float(max(no_path_abs)) if no_path_abs else None)
    (RES / "e84_sg_theorem_posthoc.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    return out


# --------------------------------------------------------------------------------------------- SG-1..3
def model_task(args):
    mid, fam, pairs = args            # pairs: list of (out, inp, calm_B)
    from e42_k1_biomodels import DATA, load_model
    t0 = time.time()
    try:
        res, status = load_model(DATA / f"{mid}.xml")
    except Exception as e:
        return dict(id=mid, fam=fam, status="load error " + str(e)[:80])
    if status != "ok":
        return dict(id=mid, fam=fam, status=status)
    J, r = res["J"], res["r"]
    out = dict(id=mid, fam=fam, status="ok", n=int(J.shape[0]), r=r,
               J_pos_real=bool(np.any((np.abs(np.linalg.eigvals(J).imag) <= 1e-9 * r)
                                      & (np.linalg.eigvals(J).real > 1e-9 * r))), rows=[])
    if fam == "I":
        resid = res["info"].get("fam1_proj_residual", 0.0)
        out["proj_residual"] = resid
        if resid > 1e-6:
            out["status"] = "skipped: input not in the range"
            return out
        B = res["BI"]
    else:
        B = res["Nc"]
    for (o, i, cb) in pairs:
        c, det = classify(J, B[:, i], o, r)
        out["rows"].append(dict(out=o, inp=i, calm_B=cb, cls=c, **{k: v for k, v in det.items() if k != "sign"}))
    out["sec"] = time.time() - t0
    return out


def data(workers=3):
    OUTDIR.mkdir(exist_ok=True)
    jobs = []
    allII = []
    for f in sorted(K1OUT.glob("k1_BIOMD*.json")):
        d = json.loads(f.read_text())["result"]
        if d.get("status") != "ok":
            continue
        mid = d["id"]
        if "famI" in d and d["famI"]["out"]:
            F = d["famI"]
            jobs.append((mid, "I", list(zip(F["out"], F["inp"], F["calm_B"]))))
        if "famII" in d:
            F = d["famII"]
            allII += [(mid, o, i, cb) for o, i, cb in zip(F["out"], F["inp"], F["calm_B"])]
    rng = np.random.default_rng(SEED)
    pick = rng.choice(len(allII), 5000, replace=False)
    byid = {}
    for j in pick:
        mid, o, i, cb = allII[j]
        byid.setdefault(mid, []).append((o, i, cb))
    jobs += [(mid, "II", pr) for mid, pr in sorted(byid.items())]
    print(f"{len(jobs)} model jobs ({sum(j[1] == 'I' for j in jobs)} family I), {len(allII)} family II pathways",
          flush=True)
    todo = [j for j in jobs if not (OUTDIR / f"{j[0]}_{j[1]}.json").exists()]
    from multiprocessing import Pool
    with Pool(workers) as p:
        for res in p.imap_unordered(model_task, todo):
            (OUTDIR / f"{res['id']}_{res['fam']}.json").write_text(json.dumps(res))
            print(time.strftime("%H:%M:%S"), res["id"], res["fam"], res["status"], len(res.get("rows", [])),
                  f"{res.get('sec', 0):.0f} s", flush=True)
    analyze()


CLASSES = ("coherent", "coherent, rest unstable", "incoherent", "no path", "undecided")


def analyze():
    out = {}
    for fam in ("I", "II"):
        rows, skipped, models = [], [], 0
        for f in sorted(OUTDIR.glob(f"*_{fam}.json")):
            d = json.loads(f.read_text())
            if d["status"] != "ok":
                skipped.append((d["id"], d["status"]))
                continue
            models += 1
            rows += [dict(r, id=d["id"]) for r in d["rows"]]
        tab = {c: dict(n=sum(r["cls"] == c for r in rows),
                       calm_B=sum(r["cls"] == c and r["calm_B"] for r in rows)) for c in CLASSES}
        viol = [dict(id=r["id"], out=r["out"], inp=r["inp"]) for r in rows if r["cls"] == "coherent" and r["calm_B"]]
        n = len(rows)
        inc = tab["incoherent"]
        out[f"family_{fam}"] = dict(
            models=models, pathways=n, skipped=skipped, classes=tab,
            certified_fraction=tab["coherent"]["n"] / n if n else None,
            calmB_among_incoherent=inc["calm_B"] / inc["n"] if inc["n"] else None,
            violations=viol, verdict="agree" if not viol else f"{len(viol)} violations")
    (RES / "e84_sg_data.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("violations", "skipped")}
                      for k, v in out.items()}, indent=1))
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--theorem" in a:
        theorem()
    if "--theorem-posthoc" in a:
        theorem_posthoc()
    if "--data" in a:
        data(int(a[a.index("--workers") + 1]) if "--workers" in a else 3)
    if "--analyze" in a:
        analyze()
