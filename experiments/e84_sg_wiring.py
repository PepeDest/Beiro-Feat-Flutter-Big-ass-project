"""SG: the wiring diagram decides. Rules: docs/SG.md (committed before this code).

Usage:
  python experiments/e84_sg_wiring.py --theorem              # SG-t  -> results/e84_sg_theorem.json
  python experiments/e84_sg_wiring.py --data [--workers 3]   # SG-1..3 stage 1 (3 s) -> results/e84_sg_data.json
  python experiments/e84_sg_wiring.py --make-stage2          # task list for the cluster (time-undecided pathways)
  python experiments/e84_sg_wiring.py --stage2 --part 1/1 --workers 4   # stage 2 (30 s), cluster
  python experiments/e84_sg_wiring.py --analyze              # both stages together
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


class _Timeout(Exception):
    pass


def simple_paths(H, s, t, deadline):
    """All simple paths s -> t in the same order as networkx.all_simple_paths, but with the time limit checked
    inside the search (networkx can search for hours between two paths, so a check between paths is not enough)."""
    path, inpath, stack, k = [], set(), [iter([s])], 0
    while stack:
        k += 1
        if not k & 255 and time.time() > deadline:
            raise _Timeout
        nxt = next((c for c in stack[-1] if c not in inpath), None)
        if nxt is None:
            stack.pop()
            if path:
                inpath.discard(path.pop())
            continue
        if nxt == t:
            yield path + [t]
            continue
        path.append(nxt)
        inpath.add(nxt)
        stack.append(iter(H[nxt]))


def classify(J, b, o, r, tol=EDGE_TOL, t0=None, max_sec=MAX_SEC):
    try:
        return _classify(J, b, o, r, tol, t0, max_sec)
    except _Timeout:
        return "undecided", dict(reason="time")


def _classify(J, b, o, r, tol=EDGE_TOL, t0=None, max_sec=MAX_SEC):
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
            it = simple_paths(H, e, o, t0 + max_sec)
        for p in it:
            npaths += 1
            s = np.sign(b[e]) * np.prod([np.sign(J[p[k + 1], p[k]]) for k in range(len(p) - 1)])
            signs.add(float(s))
            if len(signs) > 1:
                return "incoherent", dict(n_paths_seen=npaths)
            if len(paths) <= MAX_RESTS:
                paths.append(p)
            if npaths > MAX_PATHS:
                return "undecided", dict(n_paths_seen=npaths, reason="paths")
            if time.time() - t0 > max_sec:
                return "undecided", dict(n_paths_seen=npaths, reason="time")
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
        if time.time() - t0 > max_sec:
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
# Two stages (docs/SG.md, "Change of the run plan"): stage 1 here with a 3 s limit, stage 2 on the cluster with the
# pre-registered 30 s limit for the pathways that stage 1 leaves "undecided" because of time.
MATS = OUTDIR / "mats"
SG2DIR = ROOT / "cluster_out_k" / "sg2"
STAGE1_SEC = 3.0
CHUNK1 = 100
CHUNK2 = 10
TASKS2 = ROOT / "cluster" / "data" / "sg_stage2_tasks.json"


def model_mats(mid):
    """J, input columns, r of one model: from the cache if there, else from load_model of K1 (then cached)."""
    f = MATS / f"{mid}.npz"
    if f.exists():
        z = np.load(f)
        return dict(J=z["J"], BI=z["BI"], Nc=z["Nc"], r=float(z["r"]), resid=float(z["resid"])), "ok"
    from e42_k1_biomodels import DATA, load_model
    res, status = load_model(DATA / f"{mid}.xml")
    if status != "ok":
        return None, status
    n0 = np.asarray(res["J"]).shape[0]
    m = dict(J=np.asarray(res["J"], float), BI=np.asarray(res.get("BI", np.zeros((n0, 0))), float),
             Nc=np.asarray(res.get("Nc", np.zeros((n0, 0))), float),
             r=float(res["r"]), resid=float(res["info"].get("fam1_proj_residual", 0.0)))
    MATS.mkdir(parents=True, exist_ok=True)
    tmp = MATS / f"{mid}.{time.time_ns()}.tmp.npz"
    np.savez(tmp, **m)
    try:
        tmp.replace(f)
    except OSError:
        tmp.unlink(missing_ok=True)
    return m, "ok"


def preload(mid):
    t0 = time.time()
    try:
        _, st = model_mats(mid)
    except Exception as e:
        st = "load error " + str(e)[:80]
    return mid, st, time.time() - t0


def model_task(args):
    mid, fam, pairs, cap, tag = args            # pairs: list of (out, inp, calm_B)
    t0 = time.time()
    try:
        m, status = model_mats(mid)
    except Exception as e:
        return dict(id=mid, fam=fam, tag=tag, status="load error " + str(e)[:80])
    if status != "ok":
        return dict(id=mid, fam=fam, tag=tag, status=status)
    J, r = m["J"], m["r"]
    ev = np.linalg.eigvals(J)
    out = dict(id=mid, fam=fam, tag=tag, cap=cap, status="ok", n=int(J.shape[0]), r=r,
               J_pos_real=bool(np.any((np.abs(ev.imag) <= 1e-9 * r) & (ev.real > 1e-9 * r))), rows=[])
    if fam == "I":
        out["proj_residual"] = m["resid"]
        if m["resid"] > 1e-6:
            out["status"] = "skipped: input not in the range"
            return out
        B = m["BI"]
    else:
        B = m["Nc"]
    for (o, i, cb) in pairs:
        c, det = classify(J, B[:, i], o, r, max_sec=cap)
        out["rows"].append(dict(out=o, inp=i, calm_B=cb, cls=c, **{k: v for k, v in det.items() if k != "sign"}))
    out["sec"] = time.time() - t0
    return out


def all_jobs():
    jobs, allII = [], []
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
    return jobs, len(allII)


def data(workers=3):
    """Stage 1. Model jobs finished in the first run (whole-model files, 30 s) stay. The rest: chunks, 3 s."""
    OUTDIR.mkdir(exist_ok=True)
    jobs, nII = all_jobs()
    print(f"{len(jobs)} model jobs ({sum(j[1] == 'I' for j in jobs)} family I), {nII} family II pathways", flush=True)
    todo = []
    for mid, fam, pairs in jobs:
        if (OUTDIR / f"{mid}_{fam}.json").exists():
            continue
        for k in range(0, len(pairs), CHUNK1):
            tag = f"c{k // CHUNK1}"
            if not (OUTDIR / f"{mid}_{fam}_{tag}.json").exists():
                todo.append((mid, fam, pairs[k:k + CHUNK1], STAGE1_SEC, tag))
    todo.sort(key=lambda j: -len(j[2]))
    print(f"stage 1: {len(todo)} chunks, {sum(len(j[2]) for j in todo)} pathways, limit {STAGE1_SEC} s", flush=True)
    from multiprocessing import Pool
    need = sorted({j[0] for j in todo if not (MATS / f"{j[0]}.npz").exists()})
    print(f"load {len(need)} models first (one load for each model)", flush=True)
    with Pool(workers) as p:
        for mid, st, sec in p.imap_unordered(preload, need):
            print(time.strftime("%H:%M:%S"), "loaded", mid, st, f"{sec:.0f} s", flush=True)
        for res in p.imap_unordered(model_task, todo):
            (OUTDIR / f"{res['id']}_{res['fam']}_{res['tag']}.json").write_text(json.dumps(res))
            print(time.strftime("%H:%M:%S"), res["id"], res["fam"], res["tag"], res["status"],
                  len(res.get("rows", [])), f"{res.get('sec', 0):.0f} s", flush=True)
    analyze()


def stage1_files():
    return [f for f in sorted(OUTDIR.glob("BIOMD*.json"))]


def make_stage2():
    """The task list for the cluster: every stage-1 pathway (limit 3 s) that is "undecided" because of time."""
    pending = {}
    for f in stage1_files():
        d = json.loads(f.read_text())
        if d.get("status") != "ok" or d.get("cap", MAX_SEC) >= MAX_SEC:
            continue
        for r in d["rows"]:
            if r["cls"] == "undecided" and r.get("reason") == "time":
                pending.setdefault((d["id"], d["fam"]), []).append((r["out"], r["inp"], r["calm_B"]))
    tasks = []
    for (mid, fam), pairs in sorted(pending.items()):
        for k in range(0, len(pairs), CHUNK2):
            tasks.append(dict(id=mid, fam=fam, tag=f"t{k // CHUNK2}", pairs=pairs[k:k + CHUNK2]))
    TASKS2.parent.mkdir(parents=True, exist_ok=True)
    TASKS2.write_text(json.dumps(tasks))
    mids = sorted({t["id"] for t in tasks})
    print(f"stage 2: {len(tasks)} tasks, {sum(len(t['pairs']) for t in tasks)} pathways, {len(mids)} models")
    return tasks, mids


def stage2(part="1/1", workers=4):
    """Stage 2 (cluster): the tasks of make_stage2 from the saved matrices, limit 30 s. Needs only numpy, networkx."""
    tasks = json.loads(TASKS2.read_text())
    k, n = (int(x) for x in part.split("/"))
    mine = [t for j, t in enumerate(tasks) if j % n == k - 1]
    SG2DIR.mkdir(parents=True, exist_ok=True)
    todo = [(t["id"], t["fam"], [tuple(p) for p in t["pairs"]], MAX_SEC, t["tag"]) for t in mine
            if not (SG2DIR / f"{t['id']}_{t['fam']}_{t['tag']}.json").exists()]
    log = SG2DIR / "progress.log"
    with open(log, "a") as fh:
        fh.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} part {part}: {len(mine)} tasks, {len(todo)} to do, "
                 f"{workers} workers\n")
    from multiprocessing import Pool
    done = 0
    with Pool(workers) as p:
        for res in p.imap_unordered(model_task, todo):
            (SG2DIR / f"{res['id']}_{res['fam']}_{res['tag']}.json").write_text(json.dumps(res))
            done += 1
            with open(log, "a") as fh:
                fh.write(f"{time.strftime('%H:%M:%S')} part {part} {done}/{len(todo)} {res['id']} {res['fam']} "
                         f"{res['tag']} {res['status']} {res.get('sec', 0):.0f} s\n")
    with open(log, "a") as fh:
        fh.write(f"{time.strftime('%H:%M:%S')} part {part} finished\n")


CLASSES = ("coherent", "coherent, rest unstable", "incoherent", "no path", "undecided")


def analyze():
    over = {}
    for f in sorted(SG2DIR.glob("BIOMD*.json")) if SG2DIR.exists() else []:
        d = json.loads(f.read_text())
        if d.get("status") == "ok":
            for r in d["rows"]:
                over[(d["id"], d["fam"], r["out"], r["inp"])] = r
    out = {}
    for fam in ("I", "II"):
        rows, skipped, ids = [], [], set()
        n_time1 = n_repl = 0
        for f in stage1_files():
            d = json.loads(f.read_text())
            if d["fam"] != fam:
                continue
            if d["status"] != "ok":
                skipped.append((d["id"], d.get("tag"), d["status"]))
                continue
            ids.add(d["id"])
            stage1 = d.get("cap", MAX_SEC) < MAX_SEC
            for r in d["rows"]:
                r = dict(r, id=d["id"], stage=1 if stage1 else 0)
                if stage1 and r["cls"] == "undecided" and r.get("reason") == "time":
                    n_time1 += 1
                    key = (d["id"], fam, r["out"], r["inp"])
                    if key in over:
                        n_repl += 1
                        r = dict(over[key], id=d["id"], stage=2)
                    else:
                        r["reason"] = "time, stage 2 not run"
                rows.append(r)
        tab = {c: dict(n=sum(r["cls"] == c for r in rows),
                       calm_B=sum(r["cls"] == c and r["calm_B"] for r in rows)) for c in CLASSES}
        und = [r for r in rows if r["cls"] == "undecided"]
        viol = [dict(id=r["id"], out=r["out"], inp=r["inp"]) for r in rows if r["cls"] == "coherent" and r["calm_B"]]
        n = len(rows)
        inc = tab["incoherent"]
        out[f"family_{fam}"] = dict(
            models=len(ids), pathways=n, skipped=skipped, classes=tab,
            undecided_reasons={k: sum(r.get("reason") == k for r in und) for k in sorted({r.get("reason") for r in und}, key=str)},
            stage1_time_undecided=n_time1, replaced_by_stage2=n_repl,
            certified_fraction=tab["coherent"]["n"] / n if n else None,
            calmB_among_incoherent=inc["calm_B"] / inc["n"] if inc["n"] else None,
            violations=viol, verdict="agree" if not viol else f"{len(viol)} violations")
    (RES / "e84_sg_data.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("violations", "skipped")}
                      for k, v in out.items()}, indent=1))
    return out


if __name__ == "__main__":
    a = sys.argv[1:]

    def opt(name, default):
        return a[a.index(name) + 1] if name in a else default

    if "--theorem" in a:
        theorem()
    if "--theorem-posthoc" in a:
        theorem_posthoc()
    if "--data" in a:
        data(int(opt("--workers", 3)))
    if "--make-stage2" in a:
        make_stage2()
    if "--stage2" in a:
        stage2(opt("--part", "1/1"), int(opt("--workers", 4)))
    if "--analyze" in a:
        analyze()
