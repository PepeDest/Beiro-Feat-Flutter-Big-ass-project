"""K1-m (docs/K1m.md): which circuits make the "calm B" pathways of K1 family I.

For each model of K1 with coupled pathways in family I: the steady state, J and the raw input columns again (the code
of K1, experiments/e42_k1_biomodels.py), then for each coupled pathway (boundary species -> state species):
- the calm label again, from the reduced system (as K1) and from the full Jacobian (K1m-a);
- the signed graph of J: the signs of all simple paths from the input to the output (incoherent = both signs);
- for coherent pathways with "calm B": the real eigenvalues of J off each path (K1m-b);
- the shape of K on the real grid (reversal or dip, adapter or not) and the sign of the shortest paths (K1m-4).

    python experiments/e51_k1m.py --smoke          # the graph sizes and the time only, no labels
    python experiments/e51_k1m.py --run OUT        # all models, one JSON file for each model in OUT
    python experiments/e51_k1m.py --analyze OUT    # the verdicts, into results/e51_k1m.json
"""
import argparse, json, pathlib, sys, time
from collections import deque
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e42_k1_biomodels as k1  # noqa: E402

K1_OUT = ROOT / "cluster_out_k" / "k1"
STEP_CAP = 300_000            # DFS steps: stage 1 (one input, all outputs) and stage 2 (one output)
PATH_CAP = 10_000             # stored paths for one coherent "calm B" pathway (K1m-b)
DROP_TOL = 1e-10              # the sensitivity check: edges below DROP_TOL x max |J| (or max |b|) are dropped
ADAPT_TOL = 0.1               # "adapter": |K| at the first grid point <= ADAPT_TOL x max |K|
REAL_TOL = 1e-9               # a real eigenvalue: |imag| <= REAL_TOL x |mu|


def model_list():
    out = []
    for p in sorted(K1_OUT.glob("k1_BIOMD*.json")):
        r = json.loads(p.read_text())["result"]
        if r.get("status") == "ok" and r.get("famI") and len(r["famI"]["out"]):
            out.append(r)
    return out


# ---------------------------------------------------------------- the signed graph
def graph(J, tol=0.0):
    """out[j] = list of (i, sign) for the edges j -> i (J[i, j] != 0, i != j)."""
    n = J.shape[0]
    thr = tol * np.max(np.abs(J)) if tol > 0 else 0.0
    out = [[] for _ in range(n)]
    for i, j in zip(*np.nonzero(np.abs(J) > thr)):
        if i != j:
            out[j].append((int(i), 1 if J[i, j] > 0 else -1))
    return out


def entries(b, tol=0.0):
    thr = tol * np.max(np.abs(b)) if tol > 0 and np.max(np.abs(b)) > 0 else 0.0
    return [(int(i), 1 if b[i] > 0 else -1) for i in np.flatnonzero(np.abs(b) > thr)]


def reach(adj, n):
    """R[v] = the nodes reachable from v by a path of length >= 1 (an index array)."""
    R = []
    for v in range(n):
        seen = np.zeros(n, dtype=bool)
        st = [w for w, _ in adj[v]]
        while st:
            w = st.pop()
            if not seen[w]:
                seen[w] = True
                st.extend(u for u, _ in adj[w] if not seen[u])
        R.append(np.flatnonzero(seen))
    return R


def path_signs(adj, ent, n, cap=STEP_CAP):
    """Stage 1. All simple paths from the entry nodes: mask[v] (bit 1 = a positive path to v, bit 2 = a negative
    path) and 'complete' (False if the DFS stopped at the step cap). A path from entry i is i -> ... -> v, its sign is
    the sign of b_i times the signs of its edges. The trivial path (v = i) counts."""
    mask = np.zeros(n, dtype=np.int8)
    steps = 0
    on = np.zeros(n, dtype=bool)
    for i0, s0 in ent:
        mask[i0] |= 1 if s0 > 0 else 2
    for i0, s0 in ent:
        stack = [(i0, s0, 0)]
        on[i0] = True
        while stack:
            v, s, k = stack[-1]
            if k < len(adj[v]):
                stack[-1] = (v, s, k + 1)
                w, e = adj[v][k]
                if on[w]:
                    continue
                steps += 1
                if steps > cap:
                    on[:] = False
                    return mask, False
                sw = s * e
                mask[w] |= 1 if sw > 0 else 2
                on[w] = True
                stack.append((w, sw, 0))
            else:
                on[v] = False
                stack.pop()
    return mask, True


def resolve_target(adj, ent, y, n, cap=STEP_CAP, R=None):
    """Stage 2, for one output y when stage 1 stopped at the cap and found one sign only. Returns (mask, how):
    - 'balanced': the nodes that the entries reach and that reach y carry signs sigma with sign(edge u -> v) =
      sigma_u sigma_v on every edge among them (and on the input edges). Then every path has the same sign.
    - 'search': a DFS over the paths to y (only through nodes that reach y) found both signs, or it ended.
    - 'cap': the DFS stopped at the step cap with one sign only (unresolved)."""
    R = reach(adj, n) if R is None else R
    fwd = np.zeros(n, dtype=bool)
    for i, _ in ent:
        fwd[i] = True
        fwd[R[i]] = True
    back = np.array([v == y or bool(np.any(R[v] == y)) for v in range(n)])
    U = fwd & back
    # the balance test: a virtual source node n with the input edges
    sig = {n: 1}
    nb = {n: [(i, s) for i, s in ent if U[i]]}
    for v in np.flatnonzero(U):
        nb.setdefault(int(v), [])
    for v in np.flatnonzero(U):
        for w, e in adj[v]:
            if U[w]:
                nb[int(v)].append((w, e)); nb[w].append((int(v), e))
    for i, s in ent:
        if U[i]:
            nb[i].append((n, s))
    ok, st = True, [n]
    while st and ok:
        v = st.pop()
        for w, e in nb[v]:
            if w not in sig:
                sig[w] = sig[v] * e; st.append(w)
            elif sig[w] != sig[v] * e:
                ok = False; break
    if ok and y in sig:
        return (1 if sig[y] > 0 else 2), "balanced"
    # the search, with an early stop when both signs are found
    mask, steps = 0, 0
    on = np.zeros(n, dtype=bool)
    for i0, s0 in ent:
        if not back[i0]:
            continue
        if i0 == y:
            mask |= 1 if s0 > 0 else 2
            continue
        stack = [(i0, s0, 0)]
        on[i0] = True
        while stack:
            v, s, k = stack[-1]
            if k < len(adj[v]):
                stack[-1] = (v, s, k + 1)
                w, e = adj[v][k]
                if on[w] or not back[w]:
                    continue
                steps += 1
                if steps > cap:
                    return mask, "cap"
                sw = s * e
                if w == y:
                    mask |= 1 if sw > 0 else 2
                    if mask == 3:
                        return 3, "search"
                    continue
                on[w] = True
                stack.append((w, sw, 0))
            else:
                on[v] = False
                stack.pop()
    return mask, "search"


def paths_to(adj, ent, y, n, cap=PATH_CAP, step_cap=STEP_CAP, R=None):
    """The node lists of the simple paths from the entries to y (at most cap paths). Returns (paths, complete).
    A path never visits a node that cannot reach y."""
    R = reach(adj, n) if R is None else R
    good = np.array([bool(np.any(R[v] == y)) for v in range(n)])
    paths, steps = [], 0
    on = np.zeros(n, dtype=bool)
    for i0, _ in ent:
        if i0 == y:
            paths.append([y])
            continue
        if not good[i0]:
            continue
        stack, cur = [(i0, 0)], [i0]
        on[i0] = True
        while stack:
            v, k = stack[-1]
            if k < len(adj[v]):
                stack[-1] = (v, k + 1)
                w, _ = adj[v][k]
                if on[w] or not (good[w] or w == y):
                    continue
                steps += 1
                if steps > step_cap:
                    on[:] = False
                    return paths, False
                if w == y:
                    paths.append(cur + [y])
                    if len(paths) > cap:
                        on[:] = False
                        return paths[:cap], False
                    continue
                on[w] = True
                cur.append(w)
                stack.append((w, 0))
            else:
                on[v] = False
                cur.pop()
                stack.pop()
    return paths, True


def shortest_signs(adj, ent, n):
    """BFS from the entries: dist[v] and the set of signs of the shortest paths (bit mask). Exact: a shortest walk is
    a simple path."""
    dist = np.full(n, -1)
    mask = np.zeros(n, dtype=np.int8)
    q = deque()
    for i, s in ent:
        if dist[i] < 0:
            dist[i] = 0
            q.append(i)
        mask[i] |= 1 if s > 0 else 2
    order = []
    while q:
        v = q.popleft()
        order.append(v)
        for w, _ in adj[v]:
            if dist[w] < 0:
                dist[w] = dist[v] + 1
                q.append(w)
    for v in order:                                   # BFS order: all layer-d nodes are done before layer d + 1
        for w, e in adj[v]:
            if dist[w] == dist[v] + 1:
                m = mask[v]
                if e < 0:
                    m = ((m & 1) << 1) | ((m & 2) >> 1)
                mask[w] |= m
    return dist, mask


def offpath_negative(J, path, lam):
    """True if det(lam I - J off the path) < 0 for some lam of the grid: an odd number of real eigenvalues > lam."""
    rest = np.setdiff1d(np.arange(J.shape[0]), path)
    if len(rest) == 0:
        return False, None
    mu = np.linalg.eigvals(J[np.ix_(rest, rest)])
    real = np.real(mu[np.abs(np.imag(mu)) <= REAL_TOL * np.abs(mu)])
    real = real[real > lam[0]]
    if len(real) == 0:
        return False, None
    cnt = np.sum(real[None, :] > lam[:, None], axis=1)
    return bool(np.any(cnt % 2 == 1)), float(np.max(real))


# ---------------------------------------------------------------- synthetic circuits (part of K1m-a)
def synthetic():
    """Three small circuits with a known answer. Node 0 takes the input, the last node is the output."""
    cases = {
        # input -> y fast (+), input -> v -| y slow (-): K = (s - 1.8) / ((s + 1)^2 (s + 0.2))
        "iffl": (np.array([[-1, 0, 0], [1, -0.2, 0], [1, -2, -1.0]]), True, 3, None),
        # input -> y, y -> z -| y: one path, negative feedback: K = (s + 0.01) / (...)
        "negative_feedback": (np.array([[-1, 0, 0], [0, -0.01, 1], [1, -1, -1.0]]), False, 1, False),
        # input -> y, an unstable self-activating p off the path, y -| p, p -> y: a zero at s = 0.5
        "offpath_loop": (np.array([[-1, 0, 0], [0, 0.5, -2], [1, 1, -2.0]]), True, 1, True),
    }
    out, ok_all = {}, True
    for name, (J, calmB, mref, offref) in cases.items():
        n = J.shape[0]
        b = np.zeros(n); b[0] = 1.0
        ev = np.linalg.eigvals(J)
        r = float(np.exp(np.mean(np.log(np.abs(ev)))))
        lam = r * 10.0 ** k1.REAL_X
        K = np.array([np.linalg.solve(l * np.eye(n) - J, b)[n - 1] for l in lam])
        cb = bool(k1.calm_label(K[:, None])[0])
        adj, ent = graph(J), entries(b)
        mask, _ = path_signs(adj, ent, n)
        item = dict(stable=bool(np.max(ev.real) < 0), calm_B=cb, mask=int(mask[n - 1]))
        ok = item["stable"] and cb == calmB and item["mask"] == mref
        if offref is not None:
            paths, _ = paths_to(adj, ent, n - 1, n)
            neg = any(offpath_negative(J, np.array(P), lam)[0] for P in paths)
            item["offpath_negative"] = neg
            ok = ok and neg == offref
        item["ok"] = bool(ok)
        ok_all = ok_all and ok
        out[name] = item
    out["ok"] = bool(ok_all)
    return out


# ---------------------------------------------------------------- one model
def run_model(rec):
    t0 = time.time()
    path = k1.DATA / f"{rec['id']}.xml"
    res, status = k1.load_model(path)
    out = dict(id=rec["id"], name=rec["name"], status=status)
    if status != "ok" or res.get("BI") is None:
        return out
    A, Q, J, BI, r = res["A"], res["Q"], res["J"], res["BI"], res["r"]
    n, nin = J.shape[0], BI.shape[1]
    lam = r * 10.0 ** k1.REAL_X
    # the reduced system, as K1
    a = k1.analyze_linear(A, Q.T @ BI, Q, r)
    Kr = a["Kr"]
    # the full Jacobian with the raw input columns
    I = np.eye(n)
    Kf = np.stack([np.linalg.solve(l * I - J, BI) for l in lam])          # (grid, n, nin)
    calm_full = k1.calm_label(Kf)
    rho = float(np.max(np.abs(np.linalg.eigvals(A))))
    adj, adj_d = graph(J), graph(J, DROP_TOL)
    R, R_d = reach(adj, n), reach(adj_d, n)
    f = rec["famI"]
    stored = {(o, i): c for o, i, c in zip(f["out"], f["inp"], f["calm_B"])}
    out.update(n=n, n_inputs=nin, n_edges=int(sum(len(x) for x in adj)), r=r, rho=rho,
               lam_max_over_rho=float(lam[-1] / rho), inputs=res["bnames"], outputs=res["ids"])
    pw = []
    for i in range(nin):
        ent, ent_d = entries(BI[:, i]), entries(BI[:, i], DROP_TOL)
        mask, complete = path_signs(adj, ent, n)
        mask_d, complete_d = path_signs(adj_d, ent_d, n)
        how, how_d = {}, {}
        for y in range(n):
            if a["coupled"][y, i] and not complete and mask[y] != 3:
                mask[y], how[y] = resolve_target(adj, ent, y, n, R=R)
            if a["coupled"][y, i] and a["calm_B"][y, i] and not complete_d and mask_d[y] != 3:
                mask_d[y], how_d[y] = resolve_target(adj_d, ent_d, y, n, R=R_d)
        dist, smask = shortest_signs(adj, ent, n)
        for y in range(n):
            if not a["coupled"][y, i]:
                continue
            K = Kr[:, y, i]
            m = np.max(np.abs(K))
            big = np.flatnonzero(np.abs(K) > k1.SIGN_TOL * m)
            item = dict(out=y, inp=i, calm_B=bool(a["calm_B"][y, i]), calm_B_stored=stored.get((y, i)),
                        calm_B_full=bool(calm_full[y, i]),
                        mask=int(mask[y]), complete=bool(complete or mask[y] == 3 or how.get(y) in ("balanced", "search")),
                        how=how.get(y, "stage1"),
                        mask_drop=int(mask_d[y]),
                        complete_drop=bool(complete_d or mask_d[y] == 3 or how_d.get(y) in ("balanced", "search")),
                        dist=int(dist[y]), short_mask=int(smask[y]),
                        s_lo=int(np.sign(K[big[0]])), s_hi=int(np.sign(K[big[-1]])),
                        dc_ratio=float(abs(K[0]) / m))
            # K1m-b: a coherent "calm B" pathway needs a negative off-path determinant somewhere on the grid
            if item["calm_B"] and item["mask"] in (1, 2) and complete:
                paths, pc = paths_to(adj, ent, y, n, R=R)
                neg, mu = False, None
                for P in paths:
                    ng, mm = offpath_negative(J, np.array(P), lam)
                    if ng:
                        neg, mu = True, mm
                        break
                item.update(n_paths=len(paths), paths_complete=bool(pc), offpath_negative=neg, offpath_mu=mu)
            pw.append(item)
    out["pathways"] = pw
    out["sec"] = time.time() - t0
    return out


def smoke():
    """The graph sizes and the time of the path search only. No labels are read or printed."""
    for rec in model_list():
        t0 = time.time()
        res, status = k1.load_model(k1.DATA / f"{rec['id']}.xml")
        if status != "ok":
            print(rec["id"], status); continue
        J, BI = res["J"], res["BI"]
        n = J.shape[0]
        adj = graph(J)
        nz = np.abs(J[~np.eye(n, dtype=bool)])
        small = int(np.sum((nz > 0) & (nz <= DROP_TOL * np.max(nz)))) if np.max(nz) > 0 else 0
        t1 = time.time()
        comp, hows = [], {}
        R = reach(adj, n)
        for i in range(BI.shape[1]):
            ent = entries(BI[:, i])
            mask, c = path_signs(adj, ent, n)
            comp.append(c)
            if not c:
                for y in range(n):
                    if mask[y] != 3 and mask[y] != 0:
                        h = resolve_target(adj, ent, y, n, R=R)[1]
                        hows[h] = hows.get(h, 0) + 1
        print(f"{rec['id']} n={n} edges={sum(len(x) for x in adj)} small={small} inputs={BI.shape[1]} "
              f"complete={sum(comp)}/{len(comp)} stage2={hows} load={t1 - t0:.1f}s paths={time.time() - t1:.1f}s",
              flush=True)


def run_all(out_dir):
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for rec in model_list():
        f = out_dir / f"{rec['id']}.json"
        if f.exists():
            continue
        try:
            res = run_model(rec)
        except Exception as e:
            res = dict(id=rec["id"], status="error", error=str(e)[:200])
        f.write_text(json.dumps(res))
        print(rec["id"], res.get("status"), f"{res.get('sec', 0):.1f}s", flush=True)


# ---------------------------------------------------------------- verdicts
def analyze(out_dir):
    out_dir = pathlib.Path(out_dir)
    recs = [json.loads(p.read_text()) for p in sorted(out_dir.glob("BIOMD*.json"))]
    P = [(m, p) for m in recs if m.get("status") == "ok" for p in m["pathways"]]
    res = dict(models=len(recs), models_ok=sum(m.get("status") == "ok" for m in recs), pathways=len(P))
    # K1m-a
    same = sum(p["calm_B"] == bool(p["calm_B_stored"]) for _, p in P if p["calm_B_stored"] is not None)
    missing = sum(p["calm_B_stored"] is None for _, p in P)
    agree_full = [p["calm_B"] == p["calm_B_full"] for _, p in P]
    ok_i = same >= 0.999 * len(P) and missing <= 0.001 * len(P)
    ok_ii = sum(agree_full) >= 0.99 * len(P)
    syn = synthetic()
    res["K1m-a"] = dict(synthetic=syn, same_as_stored=same, not_in_stored=missing, full_agree=int(sum(agree_full)),
                        verdict="pass" if syn["ok"] and ok_i and ok_ii else "fail")
    # the set for K1m-b, -1, -3: "calm B" in the reduced and in the full system
    B = [(m, p) for m, p in P if p["calm_B"] and p["calm_B_full"]]
    Bres = [(m, p) for m, p in B if p["mask"] == 3 or p["complete"]]
    inc = [(m, p) for m, p in Bres if p["mask"] == 3]
    coh = [(m, p) for m, p in Bres if p["mask"] in (1, 2)]
    coh_res = [(m, p) for m, p in coh if p.get("paths_complete") or p.get("offpath_negative")]
    expl = [(m, p) for m, p in coh_res if p.get("offpath_negative")]
    unexpl = [dict(model=m["id"], input=m["inputs"][p["inp"]], output=m["outputs"][p["out"]])
              for m, p in coh_res if not p.get("offpath_negative")]
    res["K1m-b"] = dict(calm_B=len(B), resolved=len(Bres), incoherent=len(inc), coherent=len(coh),
                        coherent_resolved=len(coh_res), coherent_offpath=len(expl), unexplained=unexpl[:50],
                        n_unexplained=len(unexpl),
                        verdict="pass" if not unexpl and len(coh) - len(coh_res) <= 0.05 * len(B) else "fail")
    # K1m-1
    unres1 = len(B) - len(Bres)
    frac_inc = len(inc) / len(Bres) if Bres else None
    if len(B) == 0 or unres1 > 0.2 * len(B):
        v1 = "not testable"
    else:
        v1 = "incoherent paths dominate" if frac_inc >= 0.9 else "feedback has a real share"
    res["K1m-1"] = dict(frac_incoherent=frac_inc, unresolved=unres1, verdict=v1)
    # K1m-2: among the resolved incoherent pathways (full and reduced labels agree), the fraction with "calm B"
    agreeP = [(m, p) for m, p in P if p["calm_B"] == p["calm_B_full"]]
    incP = [(m, p) for m, p in agreeP if p["mask"] == 3]
    unresP = sum(1 for _, p in agreeP if p["mask"] != 3 and not p["complete"])
    fB = sum(p["calm_B"] for _, p in incP) / len(incP) if incP else None
    if not incP or unresP > 0.2 * len(agreeP):
        v2 = "not testable"
    else:
        v2 = "incoherence is almost enough" if fB >= 0.5 else "incoherence is common, calm B is not"
    cohP = [(m, p) for m, p in agreeP if p["mask"] in (1, 2) and p["complete"]]
    res["K1m-2"] = dict(incoherent=len(incP), frac_calm_B_in_incoherent=fB, coherent=len(cohP),
                        frac_calm_B_in_coherent=(sum(p["calm_B"] for _, p in cohP) / len(cohP) if cohP else None),
                        frac_incoherent_all=len(incP) / len(agreeP) if agreeP else None,
                        unresolved=unresP, verdict=v2)
    # K1m-3: shapes
    rev = [p for _, p in B if p["s_lo"] != p["s_hi"]]
    ad_B = [p for _, p in B if p["dc_ratio"] <= ADAPT_TOL]
    A_ = [p for _, p in agreeP if not p["calm_B"]]
    ad_A = [p for p in A_ if p["dc_ratio"] <= ADAPT_TOL]
    res["K1m-3"] = dict(calm_B=len(B), reversal=len(rev), dip=len(B) - len(rev),
                        adapter_in_B=len(ad_B), adapter_in_A=len(ad_A), calm_A=len(A_),
                        reversal_and_adapter=sum(p["dc_ratio"] <= ADAPT_TOL for p in rev))
    # K1m-4: the early sign is the sign of the shortest paths, where the grid end is past the spectrum
    chk = [(m, p) for m, p in P if m["lam_max_over_rho"] >= 10 and p["short_mask"] in (1, 2)]
    good = sum((p["s_hi"] > 0) == (p["short_mask"] == 1) for _, p in chk)
    res["K1m-4"] = dict(n=len(chk), agree=good, verdict="pass" if chk and good >= 0.95 * len(chk) else "fail")
    # the sensitivity check (descriptive)
    res["drop_check"] = dict(incoherent_B=len(inc),
                             still_incoherent=sum(p["mask_drop"] == 3 for _, p in inc),
                             drop_incomplete=sum(not p["complete_drop"] and p["mask_drop"] != 3 for _, p in inc))
    # by model
    by = {}
    for m, p in B:
        d = by.setdefault(m["id"], dict(model=m["id"], name=m["name"], calm_B=0, incoherent=0, reversal=0, adapter=0))
        d["calm_B"] += 1
        d["incoherent"] += p["mask"] == 3
        d["reversal"] += p["s_lo"] != p["s_hi"]
        d["adapter"] += p["dc_ratio"] <= ADAPT_TOL
    for m in recs:
        if m.get("status") == "ok" and m["id"] in by:
            by[m["id"]]["pathways"] = len(m["pathways"])
    res["by_model"] = sorted(by.values(), key=lambda d: -d["calm_B"])
    res["seconds"] = sum(m.get("sec", 0) for m in recs)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--run")
    ap.add_argument("--analyze")
    a = ap.parse_args()
    if a.smoke:
        print(json.dumps(synthetic(), indent=1))
        smoke()
    if a.run:
        run_all(a.run)
    if a.analyze:
        res = analyze(a.analyze)
        (ROOT / "results" / "e51_k1m.json").write_text(json.dumps(res, indent=1))
        print(json.dumps({k: v for k, v in res.items() if k != "by_model"}, indent=1))


if __name__ == "__main__":
    main()
