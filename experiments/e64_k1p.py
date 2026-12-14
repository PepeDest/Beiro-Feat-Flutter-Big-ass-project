"""K1-p (docs/K1p.md): the heat of the reactions of K1 with the Gibbs energies of eQuilibrator.

Runs in the separate environment .venv_eq (Python 3.12, equilibrator-api 0.8.1, libroadrunner 2.12.0):

    .venv_eq/Scripts/python.exe experiments/e64_k1p.py --smoke 3   # 3 models, the coverage only
    .venv_eq/Scripts/python.exe experiments/e64_k1p.py             # all K1n models, then the verdicts
"""
import argparse
import json
import pathlib
import re
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import eq_env  # noqa: E402,F401  (the eQuilibrator data in data_open/equilibrator/)

DATA = ROOT / "cluster" / "data" / "biomodels_curated"
K1N = ROOT / "cluster_out_k" / "k1n"
OUT = ROOT / "cluster_out_k" / "k1p"
SEED, N_PERM = 20261214, 10000
SIGMA_MAX = 20.0                 # kJ/mol: a larger uncertainty of the standard Gibbs energy leaves the reaction out
SS_TOL = 1e-9
NAMESPACES = ("kegg.compound", "chebi", "bigg.metabolite", "metanetx.chemical")
PAT = re.compile(r"(kegg\.compound|chebi|bigg\.metabolite|metanetx\.chemical)[/:]+([A-Za-z0-9_:.\-]+)", re.I)


# ---------------------------------------------------------------- units
def unit_factor(ud, kinds_ok):
    """The factor of a libsbml UnitDefinition to the SI-like base (mole, litre, second). None if a unit is not in
    kinds_ok (a dict kind -> factor of one unit of this kind in the base)."""
    import libsbml
    if ud is None or ud.getNumUnits() == 0:
        return None
    f = 1.0
    for i in range(ud.getNumUnits()):
        u = ud.getUnit(i)
        k = libsbml.UnitKind_toString(u.getKind())
        if k not in kinds_ok:
            return None
        f *= (u.getMultiplier() * 10.0 ** u.getScale() * kinds_ok[k]) ** u.getExponent()
    return f


def conc_factor(species, model):
    """Factor from the roadrunner concentration of a species (amount / compartment size, in model units) to mol/L.
    None if the substance is not in moles or the size is not a volume."""
    import libsbml
    if species.getHasOnlySubstanceUnits():
        ud = species.getDerivedUnitDefinition()                 # the substance unit only
        fs = unit_factor(ud, {"mole": 1.0})
        comp = model.getCompartment(species.getCompartment())
        fv = unit_factor(comp.getDerivedUnitDefinition() if comp else None, {"litre": 1.0, "metre": 1000.0})
        if fs is None or fv is None:
            return None
        kinds = {libsbml.UnitKind_toString(comp.getDerivedUnitDefinition().getUnit(i).getKind()):
                 comp.getDerivedUnitDefinition().getUnit(i).getExponent()
                 for i in range(comp.getDerivedUnitDefinition().getNumUnits())}
        if not (kinds.get("litre") == 1 or kinds.get("metre") == 3):
            return None
        return fs / fv
    ud = species.getDerivedUnitDefinition()
    if ud is None:
        return None
    kinds = {libsbml.UnitKind_toString(ud.getUnit(i).getKind()): ud.getUnit(i).getExponent()
             for i in range(ud.getNumUnits())}
    if kinds.get("mole") != 1 or not (kinds.get("litre") == -1 or kinds.get("metre") == -3):
        return None
    return unit_factor(ud, {"mole": 1.0, "litre": 1.0, "metre": 1000.0})


# ---------------------------------------------------------------- one model
def annotations(sp):
    import libsbml
    out = []
    for i in range(sp.getNumCVTerms()):
        cv = sp.getCVTerm(i)
        if cv.getQualifierType() == libsbml.BIOLOGICAL_QUALIFIER and \
                cv.getBiologicalQualifierType() in (libsbml.BQB_IS, libsbml.BQB_IS_VERSION_OF):
            for j in range(cv.getNumResources()):
                m = PAT.search(cv.getResourceURI(j))
                if m:
                    out.append((m.group(1).lower(), m.group(2)))
    out.sort(key=lambda a: NAMESPACES.index(a[0]))
    return out


def steady_state(path):
    """The steady state of K1 (the code path of e42.load_model, rule 2)."""
    import roadrunner
    roadrunner.Logger.setLevel(roadrunner.Logger.LOG_ERROR)
    rs = roadrunner.RoadRunner(str(path))
    rs.conservedMoietyAnalysis = True

    def ok():
        x = np.array(rs.model.getFloatingSpeciesConcentrations())
        res = np.max(np.abs(rs.model.getFloatingSpeciesConcentrationRates())) if len(x) else 0.0
        return res <= SS_TOL * max(1.0, float(np.max(np.abs(x))))
    try:
        rs.steadyState()
        good = ok()
    except Exception:
        good = False
    if not good:
        rs.reset(); rs.simulate(0, 1e4, 1000); rs.steadyState()
        good = ok()
    if not good:
        return None
    m = rs.model
    conc = dict(zip(m.getFloatingSpeciesIds(), m.getFloatingSpeciesConcentrations()))
    conc.update(zip(m.getBoundarySpeciesIds(), m.getBoundarySpeciesConcentrations()))
    rates = dict(zip(m.getReactionIds(), m.getReactionRates()))
    N = rs.getFullStoichiometryMatrix()
    return conc, rates, list(N.colnames)


def price_model(path, cc, Q_):
    import libsbml
    from equilibrator_api import Reaction
    doc = libsbml.readSBMLFromFile(str(path))
    m = doc.getModel()
    out = dict(id=path.stem, n_rxn=m.getNumReactions())
    ss = steady_state(path)
    if ss is None:
        out["status"] = "no_steady_state"
        return out
    conc, rates, cols = ss
    out["columns"] = cols
    water = cc.get_compound("kegg:C00001")
    proton = cc.get_compound("kegg:C00080")
    cpd_of, fac_of = {}, {}
    for sp in m.getListOfSpecies():
        c = None
        for ns, acc in annotations(sp):
            acc = acc.replace("CHEBI:", "")
            c = cc.get_compound(f"{ns}:{acc}" if ns != "chebi" else f"chebi:CHEBI:{acc}")
            if c is not None:
                break
        cpd_of[sp.getId()] = c
        fac_of[sp.getId()] = conc_factor(sp, m)
    rows = []
    for rx in m.getListOfReactions():
        r = dict(id=rx.getId(), J=float(rates.get(rx.getId(), np.nan)))
        parts = {}
        for sign, lst in ((-1.0, rx.getListOfReactants()), (1.0, rx.getListOfProducts())):
            for sr in lst:
                st = sr.getStoichiometry() if sr.isSetStoichiometry() else 1.0
                parts[sr.getSpecies()] = parts.get(sr.getSpecies(), 0.0) + sign * st
        parts = {k: v for k, v in parts.items() if v != 0}
        if not parts:
            rows.append(dict(r, status="empty")); continue
        if any(cpd_of.get(s) is None for s in parts):
            rows.append(dict(r, status="not_mapped")); continue
        cpds = [cpd_of[s] for s in parts]
        if len({id(c) for c in cpds}) < len(cpds) or len({c.id for c in cpds}) < len(cpds):
            rows.append(dict(r, status="same_compound_twice")); continue
        if any(fac_of.get(s) is None for s in parts if cpd_of[s] not in (water, proton)):
            rows.append(dict(r, status="units_unknown")); continue
        rxn = Reaction({cpd_of[s]: v for s, v in parts.items()})
        try:
            balanced = rxn.is_balanced()
        except Exception:
            balanced = False
        if not balanced:
            rows.append(dict(r, status="not_balanced")); continue
        dg0 = cc.standard_dg_prime(rxn)
        s0 = float(dg0.error.m_as("kJ/mol"))
        if not s0 <= SIGMA_MAX:
            rows.append(dict(r, status="uncertain", sigma=s0)); continue
        bad = False
        for s in parts:
            if cpd_of[s] in (water, proton):
                continue
            cm = conc[s] * fac_of[s] if s in conc else np.nan
            if not cm > 0:
                bad = True; break
            rxn.set_abundance(cpd_of[s], Q_(float(cm), "M"))
        if bad:
            rows.append(dict(r, status="zero_concentration")); continue
        dg = cc.dg_prime(rxn)
        rows.append(dict(r, status="priced", dg0=float(dg0.value.m_as("kJ/mol")), sigma=s0,
                         dg=float(dg.value.m_as("kJ/mol")), heat=float(-r["J"] * dg.value.m_as("kJ/mol"))))
    out["rows"] = rows
    out["status"] = "ok"
    return out


# ---------------------------------------------------------------- the verdicts
def k1n_ok():
    ids = {}
    for p in sorted(K1N.glob("k1n_BIOMD*.json")):
        r = json.loads(p.read_text())["result"]
        if r.get("status") == "ok":
            ids[r["id"]] = r
    return ids


def reaction_labels(k1n, cols):
    """For each reaction id: "B" if it is the input of a resolved calm B pathway of family II (F = 10), "A" if it has
    resolved pathways and none is calm B, None otherwise."""
    f2 = k1n.get("famII")
    lab = {}
    if not f2:
        return lab
    inp = np.array(f2["inp"]); calm = np.array(f2["calm_10"], bool); noise = np.array(f2["noise_10"], bool)
    for j, rid in enumerate(cols):
        sel = (inp == j) & ~noise
        if sel.any():
            lab[rid] = "B" if calm[sel].any() else "A"
    return lab


def analyze(res, k1):
    from scipy.stats import rankdata
    st, rst = {}, {}
    priced, wrong, n_models_priced = 0, 0, 0
    strata = []
    for mid, r in res.items():
        st[r["status"]] = st.get(r["status"], 0) + 1
        if r["status"] != "ok":
            continue
        rows = r["rows"]
        for x in rows:
            rst[x["status"]] = rst.get(x["status"], 0) + 1
        pr = [x for x in rows if x["status"] == "priced" and np.isfinite(x["heat"])]
        if pr:
            n_models_priced += 1
        priced += len(pr)
        wrong += sum(1 for x in pr if x["J"] * x["dg"] > 0 and abs(x["dg"]) > 2 * x["sigma"])
        lab = reaction_labels(k1[mid], r["columns"])
        L = [(x["heat"], lab.get(x["id"])) for x in pr if lab.get(x["id"])]
        if any(l == "B" for _, l in L) and any(l == "A" for _, l in L):
            h = np.array([a for a, _ in L]); b = np.array([l == "B" for _, l in L])
            pct = (rankdata(h) - 0.5) / len(h)
            strata.append((pct, b))
    res_out = dict(K1p_1=dict(models=st, reactions=rst, priced=priced, models_with_priced=n_models_priced),
                   K1p_2=dict(priced=priced, against_second_law=wrong, fraction=wrong / max(priced, 1)))
    if len(strata) < 10:
        res_out["K1p_3"] = dict(models=len(strata), verdict="not testable")
        return res_out

    def stat(sts):
        pb = np.concatenate([p[b] for p, b in sts]); pa = np.concatenate([p[~b] for p, b in sts])
        return float(pb.mean() - pa.mean())
    S = stat(strata)
    rng = np.random.default_rng(SEED)
    null = []
    for _ in range(N_PERM):
        null.append(stat([(p, rng.permutation(b)) for p, b in strata]))
    null = np.array(null)
    pval = float((np.sum(np.abs(null) >= abs(S)) + 1) / (N_PERM + 1))
    verdict = "no evidence" if pval >= 0.05 else ("calm B reactions dissipate more" if S > 0 else
                                                     "calm B reactions dissipate less")
    nb = int(sum(b.sum() for _, b in strata)); na = int(sum((~b).sum() for _, b in strata))
    res_out["K1p_3"] = dict(models=len(strata), reactions_B=nb, reactions_A=na, S=S, p=pval, verdict=verdict)
    return res_out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--analyze", action="store_true")
    a = ap.parse_args()
    from equilibrator_api import ComponentContribution, Q_
    cc = ComponentContribution()            # defaults: pH 7.5, ionic strength 0.25 M, pMg 3, 298.15 K
    atp = cc.parse_reaction_formula("kegg:C00002 + kegg:C00001 = kegg:C00008 + kegg:C00009")
    k1 = k1n_ok()
    ids = sorted(k1)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.smoke:
        for mid in ids[:a.smoke]:
            r = price_model(DATA / f"{mid}.xml", cc, Q_)
            st = {}
            for x in r.get("rows", []):
                st[x["status"]] = st.get(x["status"], 0) + 1
            print(mid, r["status"], st, flush=True)
        return
    t0 = time.time()
    res = {}
    for mid in ids:
        f = OUT / f"k1p_{mid}.json"
        if f.exists() and not a.analyze:
            res[mid] = json.loads(f.read_text()); continue
        if a.analyze and f.exists():
            res[mid] = json.loads(f.read_text()); continue
        try:
            r = price_model(DATA / f"{mid}.xml", cc, Q_)
        except Exception as e:
            r = dict(id=mid, status="error", error=f"{type(e).__name__}: {str(e)[:200]}")
        f.write_text(json.dumps(r, default=float))
        res[mid] = r
        print(mid, r["status"], f"{time.time() - t0:.0f}s", flush=True)
    out = analyze(res, k1)
    dg_atp = cc.physiological_dg_prime(atp)
    out["ATP"] = dict(dg0_prime=float(cc.standard_dg_prime(atp).value.m_as("kJ/mol")),
                      dg_prime_1mM=float(dg_atp.value.m_as("kJ/mol")),
                      bits_per_ATP=float(-dg_atp.value.m_as("kJ/mol") / (8.314462618e-3 * 298.15 * np.log(2))))
    (ROOT / "results" / "e64_k1p.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
