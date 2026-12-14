"""K1-e (docs/K1e.md): the K1n sieve on the curated models that K1 excludes for events or rate rules.

Two changes to the K1 loader (e42.load_model), and nothing else:
  1. Events. A "timed" event has a trigger that uses only the time, numbers, constant parameters and parameters that
     no rule sets. If all events of a model are timed, the model enters without its events (the system before or
     between the stimuli). A model with one or more other events stays out ("e_state_event").
  2. Rate rules. Each symbol with a rate rule (a species, a boundary species or a parameter) is one more state variable.
     A rate rule on a compartment keeps the model out ("e_compartment_rule"). The reduction Q is the K1 reduction for
     the species, and the identity for the rate rule variables.

The rest is the code of K1n (e43): the steady state, the Jacobian with two steps, families I and II, the calm test
with the noise floor. A model that takes more than TIME_LIMIT seconds gets the status "timeout".

    python experiments/e60_k1e.py --smoke      # 3 models, the loader only
    python experiments/e60_k1e.py              # all models, then the verdicts
    python experiments/e60_k1e.py --analyze    # the verdicts only
"""
import argparse
import json
import multiprocessing as mp
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e42_k1_biomodels as e42  # noqa: E402
import e43_k1_noise_floor as e43  # noqa: E402

DATA = ROOT / "cluster" / "data" / "biomodels_curated"
K1 = ROOT / "cluster_out_k" / "k1"
K1N = ROOT / "cluster_out_k" / "k1n"
OUT = ROOT / "cluster_out_k" / "k1e"
SEED, N_BOOT, N_REG = 20261214, 2000, 20
WORKERS, TIME_LIMIT = 2, 1800.0
RHS_TOL = 0.1


# ---------------------------------------------------------------- the model without its timed events
def prepare(path):
    """Returns (sbml string or None, info)."""
    import libsbml
    doc = libsbml.readSBMLFromFile(str(path))
    m = doc.getModel()
    ruled = {r.getVariable() for r in m.getListOfRules() if r.isAssignment() or r.isRate()}
    info = dict(n_events=m.getNumEvents(), n_rate_rules=sum(r.isRate() for r in m.getListOfRules()),
                n_algebraic=sum(r.isAlgebraic() for r in m.getListOfRules()))
    info["type"] = ("both" if info["n_events"] and info["n_rate_rules"] else
                    "events" if info["n_events"] else "rates" if info["n_rate_rules"] else "none")
    if info["n_algebraic"]:
        return None, dict(info, status="e_algebraic")
    if any(r.isRate() and m.getCompartment(r.getVariable()) for r in m.getListOfRules()):
        return None, dict(info, status="e_compartment_rule")

    def names(a, out):
        if a is None:
            return out
        if a.getType() == libsbml.AST_NAME_TIME:
            out.add("#time")
        elif a.getType() in (libsbml.AST_NAME, libsbml.AST_NAME_AVOGADRO):
            out.add(a.getName() if a.getType() == libsbml.AST_NAME else "#other")
        elif a.getType() in (libsbml.AST_FUNCTION, libsbml.AST_FUNCTION_DELAY):
            out.add("#function")                         # a user function or a delay: not checked, so not timed
        for i in range(a.getNumChildren()):
            names(a.getChild(i), out)
        return out

    def timed_name(n):
        if n == "#time":
            return True
        if n.startswith("#"):
            return False
        p = m.getParameter(n) or m.getCompartment(n)
        return p is not None and (p.getConstant() or n not in ruled)

    for e in m.getListOfEvents():
        nm = names(e.getTrigger().getMath() if e.isSetTrigger() else None, set())
        if "#time" not in nm or not all(timed_name(n) for n in nm):
            return None, dict(info, status="e_state_event")
    while m.getNumEvents():
        m.removeEvent(0)
    return libsbml.writeSBMLToString(doc), dict(info, status="prepared")


# ---------------------------------------------------------------- the loader of K1 with rate rules
def load_model(sbml, fd_step, keep_unstable=False):
    """e42.load_model with the rate rule variables as states. For a model without rate rules the code path and the
    numbers are those of e42 (check K1e-s2). keep_unstable=True (K1-o only) returns an unstable model too, with the
    status "unstable"."""
    import roadrunner
    roadrunner.Logger.setLevel(roadrunner.Logger.LOG_ERROR)
    info = {}
    rr = roadrunner.RoadRunner(sbml)
    m = rr.model
    rsym = list(m.getRateRuleSymbols())
    all_ids = list(m.getFloatingSpeciesIds())
    ruled = set(rr.getAssignmentRuleIds())
    sidx = np.array([i for i, s in enumerate(all_ids) if s not in ruled and s not in rsym], dtype=int)
    ids = [all_ids[i] for i in sidx]
    info.update(n_float=len(ids), n_rate_states=len(rsym), n_bound=m.getNumBoundarySpecies(), n_rxn=m.getNumReactions())
    if not 2 <= len(ids) + len(rsym) <= e42.N_MAX:
        return info, "rule1_size"
    rs = roadrunner.RoadRunner(sbml)
    rs.conservedMoietyAnalysis = True

    def rates_rr(r):
        if not rsym:
            return np.zeros(0)
        # getValue("x'") and not getRatesOfChangeNamedArray(): the second one crashes with the moiety analysis
        return np.array([r.getValue(s + "'") for s in rsym])

    def ss_ok():
        x = np.concatenate([np.array(rs.model.getFloatingSpeciesConcentrations()),
                            [rs.model.getValue(s) for s in rsym]])
        res = np.concatenate([np.abs(rs.model.getFloatingSpeciesConcentrationRates()), np.abs(rates_rr(rs))])
        res = float(np.max(res)) if len(res) else 0.0
        return res <= e42.SS_TOL * max(1.0, float(np.max(np.abs(x)))), res
    try:
        rs.steadyState()
        good, res = ss_ok()
    except Exception:
        good, res = False, np.inf
    if not good:
        try:
            rs.reset(); rs.simulate(0, 1e4, 1000); rs.steadyState()
            good, res = ss_ok()
            info["ss_fallback"] = True
        except Exception:
            good = False
    if not good:
        return info, "rule2_steady_state"
    xs = dict(zip(rs.model.getFloatingSpeciesIds(), rs.model.getFloatingSpeciesConcentrations()))
    x = np.concatenate([[xs[i] for i in ids], [rs.model.getValue(s) for s in rsym]])
    info["ss_residual"] = float(res)
    ns = len(ids)
    if len(x) and np.min(x[:ns], initial=0.0) < -e42.NEG_TOL:
        return info, "rule3_negative"

    def setx(xx):
        xx = np.asarray(xx, float)
        if ns:
            m.setFloatingSpeciesConcentrations(sidx, xx[:ns])
        for k, s in enumerate(rsym):
            m.setValue(s, float(xx[ns + k]))

    def f(xx):
        setx(xx)
        return np.concatenate([np.array(m.getFloatingSpeciesConcentrationRates())[sidx], rates_rr(rr)])
    setx(x)
    xb = np.array(m.getBoundarySpeciesConcentrations())
    n = len(x)
    J = np.zeros((n, n))
    for j in range(n):
        h = fd_step * max(abs(x[j]), 1e-9)
        xp, xm = x.copy(), x.copy(); xp[j] += h; xm[j] -= h
        J[:, j] = (f(xp) - f(xm)) / (2 * h)
    setx(x)
    all_b = list(m.getBoundarySpeciesIds())
    bidx = [j for j, s in enumerate(all_b) if s not in ruled and s not in rsym]
    bnames, Bin = [all_b[j] for j in bidx], []
    for j in bidx:
        h = fd_step * max(abs(xb[j]), 1e-9)
        m.setBoundarySpeciesConcentrations(np.array([j]), np.array([xb[j] + h])); fp = f(x)
        m.setBoundarySpeciesConcentrations(np.array([j]), np.array([xb[j] - h])); fm = f(x)
        m.setBoundarySpeciesConcentrations(np.array([j]), np.array([xb[j]]))
        Bin.append((fp - fm) / (2 * h))
    setx(x)
    try:
        N = rr.getFullStoichiometryMatrix()
        Nn, rn, cn = np.array(N), list(N.rownames), list(N.colnames)
    except Exception:                                           # a model without reactions: no stoichiometry
        Nn, rn, cn = np.zeros((len(all_ids), 0)), all_ids, []
    if Nn.ndim != 2:
        Nn = Nn.reshape(len(rn), -1)
    vol = np.array(m.getCompartmentVolumes())
    if ns:
        rows = [rn.index(i) for i in ids]
        vi = np.array([vol[m.getCompartmentIndexForFloatingSpecies(int(i))] for i in sidx])
        Ns = Nn[rows] / vi[:, None]
        U, sv, _ = np.linalg.svd(Ns, full_matrices=False)
        rank = int(np.sum(sv > e42.RANK_TOL * (sv[0] if len(sv) else 0)))
        Qs = U[:, :rank]
    else:
        Ns, Qs, rank = np.zeros((0, Nn.shape[1])), np.zeros((0, 0)), 0
    nr = len(rsym)
    Q = np.zeros((ns + nr, rank + nr))
    Q[:ns, :rank] = Qs
    Q[ns:, rank:] = np.eye(nr)
    if Q.shape[1] == 0:
        return info, "rule4_no_dynamics"
    Nc = np.vstack([Ns, np.zeros((nr, Ns.shape[1]))])
    A = Q.T @ J @ Q
    ev = np.linalg.eigvals(A)
    r = float(np.exp(np.mean(np.log(np.abs(ev)))))
    info.update(rank=rank + nr, r=r, max_re=float(np.max(ev.real)))
    status = "ok"
    if not np.max(ev.real) < -e42.STAB_TOL * r:
        if not keep_unstable:
            return info, "rule4_unstable"
        status = "unstable"
    fam = {}
    if Bin:
        BI = np.array(Bin).T
        fam["I"] = (Q.T @ BI, bnames)
    if Nc.shape[1]:
        fam["II"] = (Q.T @ Nc, cn)
    return dict(info=info, A=A, Q=Q, fam=fam, r=r, rr=rr, f=f, setx=setx, x=x, ns=ns, rsym=rsym, ids=ids, ev=ev,
                bidx=bidx, bnames=bnames, xb=xb, m=m), status


def rhs_check(sbml):
    """K1e-c: at the initial state, f (the state rates as the loader reads them) against a short simulation."""
    import roadrunner
    rr = roadrunner.RoadRunner(sbml)
    m = rr.model
    rsym = list(m.getRateRuleSymbols())
    if not rsym:
        return None
    ruled = set(rr.getAssignmentRuleIds())
    all_ids = list(m.getFloatingSpeciesIds())
    sidx = np.array([i for i, s in enumerate(all_ids) if s not in ruled and s not in rsym], dtype=int)

    def state():
        return np.concatenate([np.array(m.getFloatingSpeciesConcentrations())[sidx], [m.getValue(s) for s in rsym]])
    x0 = state()
    f0 = np.concatenate([np.array(m.getFloatingSpeciesConcentrationRates())[sidx], [rr.getValue(s + "'") for s in rsym]])
    ns = len(sidx)
    xr, fr = x0[ns:], f0[ns:]
    big = np.abs(fr) > 1e-6 * max(float(np.max(np.abs(f0))), 1e-300)
    if not big.any():
        return dict(ok=True, err=0.0, note="all rate rule rates are zero at t = 0")
    scale = np.maximum(np.abs(xr), 1e-6 * max(float(np.max(np.abs(x0))), 1e-300))
    T = float(np.min(scale[big] / np.abs(fr[big])))
    best = (np.inf, None)
    # three steps: a unit error gives the same wrong factor at each step, a curved path gives a smaller error at a
    # smaller step. The smallest error of the three counts.
    for dt in (1e-4 * T, 1e-6 * T, 1e-8 * T):
        try:
            rr.reset()
            rr.integrator.relative_tolerance = 1e-10
            rr.integrator.absolute_tolerance = 1e-14
            rr.simulate(0, dt, 2)
        except Exception:
            continue
        d = (state()[ns:] - xr) / dt
        # the floor 1e-9 |x| / dt: the change of a slow variable in dt can be below the precision of x
        err = np.abs(d - fr) / (np.abs(fr) + 1e-9 * np.abs(xr) / dt + 1e-300)
        best = min(best, (float(np.max(err[big])), dt))
    return dict(ok=bool(best[0] <= RHS_TOL), err=best[0], dt=best[1])


def run_model(path):
    """e43.run_model with prepare() and the new loader."""
    t0 = time.time()
    sbml, info = prepare(path)
    out = dict(id=path.stem, **{k: v for k, v in info.items() if k != "status"})
    if sbml is None:
        out["status"] = info["status"]
        return out
    try:
        out["rhs_check"] = rhs_check(sbml)
    except Exception as e:
        out["rhs_check"] = dict(ok=False, error=str(e)[:200])
    try:
        r1, st1 = load_model(sbml, 1e-6)
        if st1 != "ok":
            out.update(status=st1, info=r1)
            return out
        r2, st2 = load_model(sbml, e43.STEP_B)
    except Exception as e:
        out.update(status="rule1_load", error=str(e)[:200])
        return out
    out.update(status="ok", second_ok=st2 == "ok", info=r1["info"])
    if st2 != "ok":
        out["status"] = "second_load_" + str(st2)
        return out
    for fam, (B1, names) in r1["fam"].items():
        if B1.shape[1] == 0 or fam not in r2["fam"]:
            continue
        B2 = r2["fam"][fam][0]
        if B2.shape != B1.shape:
            out[f"fam{fam}_error"] = "shape"
            continue
        L = e43.labels(r1["A"], r2["A"], r1["Q"], B1, B2, r1["r"])
        o, i = np.nonzero(L["coupled"])
        d = dict(out=o.tolist(), inp=i.tolist())
        for F in e43.FACTORS:
            d[f"calm_{F:g}"] = L[f"calm_{F:g}"][o, i].astype(int).tolist()
            d[f"noise_{F:g}"] = L[f"noise_{F:g}"][o, i].astype(int).tolist()
        out[f"fam{fam}"] = d
    out["sec"] = time.time() - t0
    return out


def regression(ids):
    """K1e-s2: on K1n models without events and rate rules, the new loader gives the A and the labels of K1n."""
    rows = []
    for mid in ids:
        p = DATA / f"{mid}.xml"
        e42.FD_STEP = 1e-6
        a, st_a = e42.load_model(p)
        b, st_b = load_model(p.read_text(encoding="utf-8"), 1e-6)
        if st_a != "ok" or st_b != "ok":
            rows.append(dict(id=mid, ok=st_a == st_b, st=[str(st_a), str(st_b)]))
            continue
        dev = float(np.max(np.abs(a["A"] - b["A"])) / max(np.max(np.abs(a["A"])), 1e-300))
        ok = dev <= 1e-12 and set(a["fam"]) == set(b["fam"])
        for k in a["fam"]:
            if k in b["fam"]:
                ok = ok and np.allclose(a["fam"][k][0], b["fam"][k][0], rtol=1e-12, atol=0)
        rows.append(dict(id=mid, ok=bool(ok), dev=dev))
    return dict(rows=rows, verdict="pass" if all(r["ok"] for r in rows) else "fail")


# ---------------------------------------------------------------- the run, with a time limit for each model
def _child(path, q):
    try:
        r = run_model(pathlib.Path(path))
    except Exception as e:
        r = dict(id=pathlib.Path(path).stem, status="error", error=f"{type(e).__name__}: {str(e)[:200]}")
    q.put(r)


def run_all(paths, outdir, prefix, workers=WORKERS, limit=TIME_LIMIT, target=_child):
    """Runs each model in its own process. A process over the limit is stopped and the model gets "timeout"."""
    outdir.mkdir(parents=True, exist_ok=True)
    todo = [p for p in paths if not (outdir / f"{prefix}{pathlib.Path(p).stem}.json").exists()]
    print("to do", len(todo), flush=True)
    active = {}
    ctx = mp.get_context("spawn")
    while todo or active:
        while todo and len(active) < workers:
            p = todo.pop(0)
            q = ctx.Queue()
            pr = ctx.Process(target=target, args=(str(p), q))
            pr.start()
            active[p] = (pr, q, time.time())
        time.sleep(0.5)
        for p, (pr, q, t0) in list(active.items()):
            res = None
            try:
                res = q.get_nowait()
            except Exception:
                pass
            if res is None and time.time() - t0 > limit:
                pr.terminate(); pr.join(5)
                res = dict(id=pathlib.Path(p).stem, status="timeout", limit=limit)
            if res is None and not pr.is_alive() and pr.exitcode not in (0, None):
                res = dict(id=pathlib.Path(p).stem, status="crash", exitcode=pr.exitcode)
            if res is not None:
                pr.join(5)
                sec = time.time() - t0
                (outdir / f"{prefix}{pathlib.Path(p).stem}.json").write_text(json.dumps(dict(result=res, seconds=sec),
                                                                                        default=float))
                print(pathlib.Path(p).stem, res.get("status"), f"{sec:.0f}s", flush=True)
                del active[p]


def k1e_ids():
    ids = []
    for p in sorted(K1.glob("k1_BIOMD*.json")):
        d = json.loads(p.read_text())
        r = d.get("result", d)
        if r.get("status") == "rule1_events_or_rate_rules":
            ids.append(r["id"])
    return ids


def k1n_ok_ids():
    ids = []
    for p in sorted(K1N.glob("k1n_BIOMD*.json")):
        r = json.loads(p.read_text())["result"]
        if r.get("status") == "ok":
            ids.append(r["id"])
    return ids


# ---------------------------------------------------------------- the verdicts
def per_model(folder, prefix):
    st, fam, typ = {}, {}, {}
    for p in sorted(folder.glob(f"{prefix}BIOMD*.json")):
        r = json.loads(p.read_text())["result"]
        st[r.get("status")] = st.get(r.get("status"), 0) + 1
        typ[r["id"]] = r.get("type")
        fi = r.get("famI") if r.get("status") == "ok" else None
        if fi:
            noise = np.array(fi["noise_10"], bool)
            calm = np.array(fi["calm_10"], bool)
            fam[r["id"]] = (int((~noise).sum()), int((calm & ~noise).sum()), len(noise))
    return st, fam, typ


def analyze():
    from e59_k1x import pooled, famII_counts, per_model as per_model_k1n
    res = dict(K1e_s=json.loads((OUT / "k1e_synthetic.json").read_text())["verdict"],
               K1e_s2=json.loads((OUT / "k1e_regression.json").read_text())["verdict"])
    st, fe, typ = per_model(OUT, "k1e_")
    rhs = [json.loads(p.read_text())["result"].get("rhs_check") for p in OUT.glob("k1e_BIOMD*.json")]
    entered = [json.loads(p.read_text())["result"] for p in OUT.glob("k1e_BIOMD*.json")]
    entered = [r for r in entered if r.get("status") == "ok"]
    rc = [r["rhs_check"] for r in entered if r.get("rhs_check")]
    n_ok = sum(bool(c.get("ok")) for c in rc)
    res["K1e_c"] = dict(models=len(rc), passed=n_ok,
                        verdict="pass" if (not rc or n_ok >= 0.95 * len(rc)) else "fail")
    fe = {k: v for k, v in fe.items() if v[0] > 0}
    by_type = {}
    for t in ("events", "rates", "both"):
        by_type[t] = dict(status={}, famI_models=sum(typ.get(k) == t for k in fe))
    for p in OUT.glob("k1e_BIOMD*.json"):
        r = json.loads(p.read_text())["result"]
        s = by_type.setdefault(r.get("type"), dict(status={}, famI_models=0))["status"]
        s[r.get("status")] = s.get(r.get("status"), 0) + 1
    res["K1e_1"] = dict(status=st, by_type=by_type, famI_models=len(fe), famI_pathways=sum(v[2] for v in fe.values()),
                        famI_resolved=sum(v[0] for v in fe.values()),
                        famI_noise=sum(v[2] - v[0] for v in fe.values()), famII=famII_counts(OUT, "k1e_BIOMD"),
                        rhs_checks=len([c for c in rhs if c]))
    _, fn = per_model_k1n(K1N, "k1n_BIOMD")
    fn = {k: v for k, v in fn.items() if v[0] > 0}
    pe, pn = pooled(fe, list(fe)), pooled(fn, list(fn))
    if len(fe) >= 2:
        rng = np.random.default_rng(SEED)
        ke, kn = np.array(list(fe)), np.array(list(fn))
        d = [pooled(fe, rng.choice(ke, len(ke))) - pooled(fn, rng.choice(kn, len(kn))) for _ in range(N_BOOT)]
        lo, hi = np.nanquantile(d, [0.025, 0.975])
        verdict = "higher" if lo > 0 else ("lower" if hi < 0 else "no difference")
    else:
        lo = hi = np.nan
        verdict = "too few models"
    res["K1e_2"] = dict(frac_K1e=pe, frac_K1n=pn, d=pe - pn, ci=[float(lo), float(hi)], models_K1e=len(fe),
                        models_K1n=len(fn), verdict=verdict)
    allf = dict(fn, **{"e_" + k: v for k, v in fe.items()})
    res["K1e_3"] = dict(frac_pooled=pooled(allf, list(allf)), models=len(allf),
                        models_with_calm_B=sum(v[1] > 0 for v in allf.values()),
                        resolved=sum(v[0] for v in allf.values()))
    if res["K1e_s"] != "pass" or res["K1e_s2"] != "pass" or res["K1e_c"]["verdict"] != "pass":
        res["note"] = "a check failed: K1e-1 to K1e-3 are invalid"
    (ROOT / "results" / "e60_k1e.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analyze", action="store_true")
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    if a.analyze:
        return analyze()
    ids = k1e_ids()
    print("K1-e models", len(ids), flush=True)
    if a.smoke:
        for mid in ids[:3]:
            r = run_model(DATA / f"{mid}.xml")
            print(mid, r.get("status"), r.get("type"), r.get("rhs_check"), flush=True)
        return
    OUT.mkdir(parents=True, exist_ok=True)
    syn = e43.synthetic()
    (OUT / "k1e_synthetic.json").write_text(json.dumps(syn, default=float))
    rng = np.random.default_rng(SEED)
    okids = k1n_ok_ids()
    reg = regression(sorted(rng.choice(okids, size=min(N_REG, len(okids)), replace=False).tolist()))
    (OUT / "k1e_regression.json").write_text(json.dumps(reg, default=float))
    print("K1e-s", syn.get("verdict"), "K1e-s2", reg["verdict"], flush=True)
    run_all([DATA / f"{i}.xml" for i in ids], OUT, "k1e_")
    analyze()


if __name__ == "__main__":
    main()
