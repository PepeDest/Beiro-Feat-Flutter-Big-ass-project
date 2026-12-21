"""Step PE (docs/PE.md): a small PEtab v1 simulator on libroadrunner.

It gives, for one PEtab problem and one vector of parameter values: the simulated observables of every row of the
measurement table, the noise of every row and the negative log-likelihood. The step PE uses it for the Fisher
information, for the filter of the parameter samples, and for the steady state at the reference condition.

The check of this code is rule PE-t(a) of docs/PE.md: the simulated observables at the nominal parameters must agree with
the file simulations.tsv of the problem.
"""
import math, pathlib, re, warnings
import numpy as np

warnings.filterwarnings("ignore")

RTOL, ATOL, MAX_STEPS = 1e-8, 1e-12, 200000
RTOL2, ATOL2, MAX_STEPS2 = 1e-6, 1e-10, 1000000    # second try for a condition that fails
SS_TOL = 1e-9                      # the same steady-state rule as K1 (e42_k1_biomodels.SS_TOL)
T_PRE = 1e7                        # time of the long simulation before the steady-state solver


def _nan(v):
    return v is None or (isinstance(v, float) and math.isnan(v))


def _split(v):
    """The overrides of one measurement row: a list of numbers or parameter ids."""
    if _nan(v) or (isinstance(v, str) and v.strip() == ""):
        return []
    if isinstance(v, (int, float)):
        return [float(v)]
    out = []
    for s in str(v).split(";"):
        s = s.strip()
        try:
            out.append(float(s))
        except ValueError:
            out.append(s)
    return out


class PetabSim:
    def __init__(self, yaml_path):
        import petab, roadrunner, libsbml, sympy
        from petab.v1 import parameter_mapping as pm
        roadrunner.Logger.setLevel(roadrunner.Logger.LOG_ERROR)
        self.dir = pathlib.Path(yaml_path).parent
        p = petab.Problem.from_yaml(str(yaml_path))
        self.p = p
        sbml_file = self.dir / "model.xml"
        self.rr = roadrunner.RoadRunner(str(sbml_file))
        integ = self.rr.getIntegrator()
        integ.setValue("relative_tolerance", RTOL)
        integ.setValue("absolute_tolerance", ATOL)
        integ.setValue("maximum_num_steps", MAX_STEPS)
        doc = libsbml.readSBMLFromFile(str(sbml_file))
        m = doc.getModel()
        self.species = {s.getId(): bool(s.getHasOnlySubstanceUnits()) for s in m.getListOfSpecies()}
        self.compartments = {c.getId() for c in m.getListOfCompartments()}
        self.sbml_params = {q.getId() for q in m.getListOfParameters()}
        self.rules = {r.getVariable(): libsbml.formulaToL3String(r.getMath()) for r in m.getListOfRules()
                      if r.isAssignment()}
        self.reactions = [r.getId() for r in m.getListOfReactions()]
        # parameters with an initial assignment: roadrunner computes them in reinit() from the init values
        self.ia = []
        for ia in m.getListOfInitialAssignments():
            sym = ia.getSymbol()
            if sym in self.species:
                continue
            ex = sympy.sympify(libsbml.formulaToL3String(ia.getMath()).replace("^", "**"), locals=_SYMPY_LOCALS)
            fs = sorted(str(q) for q in ex.free_symbols)
            self.ia.append((sym, fs, sympy.lambdify([sympy.Symbol(q) for q in fs], ex, modules=["numpy"])))
        self.ia_targets = {a[0] for a in self.ia}
        self.explicit = set(p.parameter_df.index) | set(p.condition_df.columns)
        self.n_events = m.getNumEvents()
        # parameters of the PEtab table
        pdf = p.parameter_df
        self.pids = list(pdf.index)
        self.scale = {i: (pdf.loc[i, "parameterScale"] if "parameterScale" in pdf else "lin") for i in self.pids}
        self.nominal = {i: float(pdf.loc[i, "nominalValue"]) for i in self.pids}
        self.est = [i for i in self.pids if int(pdf.loc[i, "estimate"]) == 1]
        self.lb = {i: float(pdf.loc[i, "lowerBound"]) for i in self.est}
        self.ub = {i: float(pdf.loc[i, "upperBound"]) for i in self.est}
        # conditions and their mapping (model parameter -> number or PEtab parameter id)
        self.sc = p.get_simulation_conditions_from_measurement_df()
        if "preequilibrationConditionId" not in self.sc:
            self.sc["preequilibrationConditionId"] = ""
        self.sc = self.sc.fillna("")
        mdf0 = p.measurement_df.copy()              # the overrides of each row are read in _row, not here
        for c in ("observableParameters", "noiseParameters"):
            if c in mdf0:
                mdf0[c] = np.nan
        self.maps = pm.get_optimization_to_simulation_parameter_mapping(
            p.condition_df, mdf0, p.parameter_df, p.observable_df, model=p.model, warn_unmapped=False,
            scaled_parameters=False, fill_fixed_parameters=True)
        cdf = p.condition_df
        self.cond_species = {}                     # condition -> {species or compartment: number or id}
        for cid in cdf.index:
            d = {}
            for col in cdf.columns:
                if col in self.species or col in self.compartments:
                    d[col] = cdf.loc[cid, col]
            self.cond_species[cid] = d
        # observables and noise: sympy expressions, then one function for each observable
        odf = p.observable_df
        self.obs = {}
        for oid in odf.index:
            tr = odf.loc[oid, "observableTransformation"] if "observableTransformation" in odf else "lin"
            nd = odf.loc[oid, "noiseDistribution"] if "noiseDistribution" in odf else "normal"
            tr = "lin" if _nan(tr) else tr
            nd = "normal" if _nan(nd) else nd
            fo = sympy.sympify(str(odf.loc[oid, "observableFormula"]).replace("^", "**"), locals=_SYMPY_LOCALS)
            fn = sympy.sympify(str(odf.loc[oid, "noiseFormula"]).replace("^", "**"), locals=_SYMPY_LOCALS)
            self.obs[oid] = dict(tr=tr, nd=nd, fo=fo, fn=fn)
        # the symbols the formulas need from the simulation
        need = set()
        for o in self.obs.values():
            for s in (o["fo"].free_symbols | o["fn"].free_symbols):
                need.add(str(s))
        self.sel_ids = sorted(n for n in need if n in self.species or n in self.compartments or n in self.rules
                              or (n in self.sbml_params and n not in self.pids))
        self.sel = ["time"] + [(f"[{n}]" if n in self.species and not self.species[n] else n) for n in self.sel_ids]
        self.lamb = {}
        for oid, o in self.obs.items():
            syms = sorted({str(s) for s in o["fo"].free_symbols | o["fn"].free_symbols})
            fsyms = [sympy.Symbol(s) for s in syms]
            o["syms"] = syms
            o["f_obs"] = sympy.lambdify(fsyms, o["fo"], modules=["numpy", {"Piecewise": _pw}])
            o["f_noise"] = sympy.lambdify(fsyms, o["fn"], modules=["numpy", {"Piecewise": _pw}])
        # the measurement rows, grouped by simulation condition
        mdf = p.measurement_df.copy()
        if "preequilibrationConditionId" not in mdf:
            mdf["preequilibrationConditionId"] = ""
        mdf["preequilibrationConditionId"] = mdf["preequilibrationConditionId"].fillna("")
        for c in ("observableParameters", "noiseParameters"):
            if c not in mdf:
                mdf[c] = np.nan
        self.mdf = mdf.reset_index(drop=True)
        self.groups = []
        for k, row in self.sc.iterrows():
            sim_id, pre_id = row["simulationConditionId"], row["preequilibrationConditionId"]
            idx = np.flatnonzero((self.mdf.simulationConditionId == sim_id).values
                                 & (self.mdf.preequilibrationConditionId == pre_id).values)
            self.groups.append(dict(sim=sim_id, pre=pre_id, rows=idx, map=self.maps[k]))
        self.y = self.mdf.measurement.values.astype(float)

    # ------------------------------------------------------------------ parameters
    def theta_from_scaled(self, x):
        """x: the scaled values of self.est. Returns the linear values of all PEtab parameters."""
        th = dict(self.nominal)
        for i, v in zip(self.est, x):
            s = self.scale[i]
            th[i] = 10.0 ** v if s == "log10" else (math.exp(v) if s == "log" else v)
        return th

    def scaled_nominal(self):
        """A log-scale nominal value of 0 (Lang_PLOSComputBiol2024 has three) counts as the lower bound."""
        return np.array([self._sc(i, self.nominal[i] if (self.nominal[i] > 0 or self.scale[i] == "lin")
                                  else self.lb[i]) for i in self.est])

    def scaled_bounds(self):
        """A log-scale lower bound of 0 counts as 10^-5 times the nominal value (docs/PE.md)."""
        lo = []
        for i in self.est:
            v = self.lb[i]
            if self.scale[i] in ("log10", "log") and v <= 0:
                v = 1e-5 * self.nominal[i]
            lo.append(self._sc(i, v))
        return np.array(lo), np.array([self._sc(i, self.ub[i]) for i in self.est])

    def _sc(self, i, v):
        s = self.scale[i]
        return math.log10(v) if s == "log10" else (math.log(v) if s == "log" else v)

    def _val(self, v, th):
        if isinstance(v, str):
            return th[v]
        return float(v)

    # ------------------------------------------------------------------ one condition
    def _apply(self, mp, cond_id, th, species_too):
        rr = self.rr
        for k, v in mp.items():
            if k.startswith("observableParameter") or k.startswith("noiseParameter"):
                continue
            if _nan(v):
                continue
            if k in self.species or k in self.compartments:
                continue
            if k in self.ia_targets and k not in self.explicit:
                continue                                   # the initial assignment gives this value (below)
            val = self._val(v, th)
            try:
                rr.model.setValue(f"init({k})", val)     # the initial assignments use the init values
            except Exception:
                pass
            try:
                rr.model.setValue(k, val)
            except Exception:
                pass
        if species_too and cond_id:
            for k, v in self.cond_species.get(cond_id, {}).items():
                if _nan(v):
                    continue
                val = self._val(v, th) if isinstance(v, str) else float(v)
                if k in self.compartments:
                    rr.setValue(k, val)
                elif self.species[k]:
                    rr.setValue(k, val)
                else:
                    rr.setValue(f"[{k}]", val)

    def reinit(self):
        """Time, species and parameters back to their init values. The parameters with an initial assignment are
        computed again from the init values (a plain reset() keeps their old values)."""
        import roadrunner as R
        sr = R.SelectionRecord
        self.rr.reset(int(sr.TIME | sr.RATE | sr.FLOATING | sr.GLOBAL_PARAMETER | sr.COMPARTMENT))

    def _reset(self):
        rr = self.rr
        rr.resetAll()                      # parameters, species and time back to the SBML values

    def steady(self):
        """Long simulation, then the steady-state solver. Returns the relative residual (K1 rule)."""
        rr = self.rr
        t0 = rr.model.getTime()
        try:
            rr.simulate(t0, t0 + T_PRE, 2)
        except Exception:
            pass
        try:
            rr.steadyStateSolver.setValue("allow_presimulation", False)
        except Exception:
            pass
        try:
            rr.steadyState()
        except Exception:
            pass
        x = np.array(rr.model.getFloatingSpeciesConcentrations())
        if len(x) == 0:
            return 0.0
        res = float(np.max(np.abs(rr.model.getFloatingSpeciesConcentrationRates())))
        return res / max(1.0, float(np.max(np.abs(x))))

    def prepare(self, g, th):
        """Set the model to the state at time 0 of group g (pre-equilibration included). Returns the steady-state
        residual of the pre-equilibration, or 0."""
        rr = self.rr
        self._reset()
        pre_map, sim_map = g["map"][0], g["map"][1]
        res = 0.0
        if g["pre"]:
            self._apply(pre_map, g["pre"], th, True)
            self.reinit()
            self._apply(pre_map, None, th, False)
            self._apply_species_only(g["pre"], th)
            res = self.steady()
            x = np.array(rr.model.getFloatingSpeciesConcentrations())
            ids = list(rr.model.getFloatingSpeciesIds())
            self._apply(sim_map, None, th, False)
            # species of the simulation condition override the pre-equilibrated values
            self._apply_species_only(g["sim"], th)
            rr.model.setTime(0.0)
        else:
            self._apply(sim_map, g["sim"], th, False)
            self.reinit()
            self._apply(sim_map, None, th, False)
            self._apply_species_only(g["sim"], th)
        return res

    def _apply_species_only(self, cond_id, th):
        rr = self.rr
        for k, v in self.cond_species.get(cond_id, {}).items():
            if _nan(v):
                continue
            val = self._val(v, th)
            if k in self.compartments:
                rr.setValue(k, val)
            elif self.species[k]:
                rr.setValue(k, val)
            else:
                rr.setValue(f"[{k}]", val)

    # ------------------------------------------------------------------ all rows
    def simulate(self, th):
        """Returns (h, sigma, ok): the simulated observable and the noise of each measurement row."""
        n = len(self.mdf)
        h, sig = np.full(n, np.nan), np.full(n, np.nan)
        ok = True
        rr = self.rr
        for g in self.groups:
            hg, sg, okg = self._sim_group(g, th, False)
            if not okg:
                hg, sg, okg = self._sim_group(g, th, True)
            h[g["rows"]], sig[g["rows"]] = hg, sg
            ok = ok and okg
        return h, sig, ok

    def _tol(self, loose):
        integ = self.rr.getIntegrator()
        integ.setValue("relative_tolerance", RTOL2 if loose else RTOL)
        integ.setValue("absolute_tolerance", ATOL2 if loose else ATOL)
        integ.setValue("maximum_num_steps", MAX_STEPS2 if loose else MAX_STEPS)

    def _sim_group(self, g, th, loose):
        rr = self.rr
        self._tol(loose)
        n = len(self.mdf)
        h, sig = np.full(n, np.nan), np.full(n, np.nan)
        ok = True
        if True:
            try:
                self.prepare(g, th)
                rows = g["rows"]
                tt = self.mdf.time.values[rows].astype(float)
                fin = np.unique(tt[np.isfinite(tt)])
                vals = {}
                if len(fin):
                    t_all = np.unique(np.concatenate([[0.0], fin]))
                    if len(t_all) == 1:
                        t_all = np.array([0.0, 1e-12])
                    s = rr.simulate(times=t_all, selections=self.sel)
                    s = np.array(s)
                    for j, t in enumerate(t_all):
                        vals[float(t)] = s[j, 1:]
                if np.any(~np.isfinite(tt)):
                    self.steady()
                    vals[math.inf] = np.array([rr.getValue(q) for q in self.sel[1:]])
                for r in rows:
                    t = float(self.mdf.time.values[r])
                    v = vals[math.inf if not np.isfinite(t) else t]
                    h[r], sig[r] = self._row(r, v, th, t)
            except Exception:
                ok = False
        self._tol(False)
        rows = g["rows"]
        ok = ok and bool(np.all(np.isfinite(h[rows])))
        return h[rows], sig[rows], ok

    def _row(self, r, v, th, t):
        row = self.mdf.iloc[r]
        o = self.obs[row.observableId]
        env = dict(zip(self.sel_ids, v))
        op = _split(row.observableParameters)
        npar = _split(row.noiseParameters)
        args = []
        for s in o["syms"]:
            m1 = re.fullmatch(r"observableParameter(\d+)_(.+)", s)
            m2 = re.fullmatch(r"noiseParameter(\d+)_(.+)", s)
            if m1 and m1.group(2) == row.observableId:
                args.append(self._val(op[int(m1.group(1)) - 1], th))
            elif m2 and m2.group(2) == row.observableId:
                args.append(self._val(npar[int(m2.group(1)) - 1], th))
            elif s in env:
                args.append(env[s])
            elif s in th:
                args.append(th[s])
            elif s in ("t", "time"):
                args.append(t)
            else:
                args.append(self.rr.getValue(s))
        return float(o["f_obs"](*args)), float(o["f_noise"](*args))

    def nllh(self, h, sig):
        """The negative log-likelihood of PEtab v1 (normal or Laplace, on lin, log or log10 scale)."""
        tot = 0.0
        for oid, o in self.obs.items():
            msk = (self.mdf.observableId == oid).values
            y, hh, s = self.y[msk], h[msk], sig[msk]
            tr = o["tr"]
            if tr == "log":
                y, hh = np.log(y), np.log(hh)
            elif tr == "log10":
                y, hh = np.log10(y), np.log10(hh)
            if o["nd"] == "laplace":
                tot += float(np.sum(np.log(2 * s) + np.abs(y - hh) / s))
            else:
                tot += float(np.sum(0.5 * np.log(2 * np.pi * s * s) + 0.5 * ((y - hh) / s) ** 2))
            if tr == "log":
                tot += float(np.sum(np.log(self.y[msk])))
            elif tr == "log10":
                tot += float(np.sum(np.log(self.y[msk] * np.log(10))))
        return tot

    def transformed(self, h):
        """The simulated observables on the scale of the noise model (for the Fisher information)."""
        out = h.copy()
        for oid, o in self.obs.items():
            msk = (self.mdf.observableId == oid).values
            if o["tr"] == "log":
                out[msk] = np.log(h[msk])
            elif o["tr"] == "log10":
                out[msk] = np.log10(h[msk])
        return out

    def measured_species(self):
        """The species that the observable formulas use, directly or through assignment rules."""
        import sympy
        seen, todo, out = set(), [], set()
        for o in self.obs.values():
            todo += [str(s) for s in o["fo"].free_symbols]
        while todo:
            s = todo.pop()
            if s in seen:
                continue
            seen.add(s)
            if s in self.species:
                out.add(s)
            elif s in self.rules:
                expr = sympy.sympify(self.rules[s].replace("^", "**"), locals=_SYMPY_LOCALS)
                todo += [str(q) for q in expr.free_symbols]
        return sorted(out)


def _pw(*args):
    """Piecewise for lambdify: pairs (value, condition), the last condition may be True."""
    out = None
    for val, cond in reversed(args):
        out = val if out is None else np.where(cond, val, out)
    return out


import sympy as _sp
_SYMPY_LOCALS = {n: _sp.Symbol(n) for n in ("beta", "gamma", "zeta", "E", "I", "N", "O", "Q", "S", "lambda")}
_SYMPY_LOCALS.update({"ln": _sp.log, "exp": _sp.exp, "log": _sp.log, "log10": lambda x: _sp.log(x, 10),
                      "sqrt": _sp.sqrt, "abs": _sp.Abs})


def reference_check(S, h):
    """Rule PE-t(a): the simulated observables against the file simulations.tsv, matched on the keys of each row.
    Returns (max relative error, number of rows matched, number of rows) or (None, 0, n) if there is no usable file."""
    import pandas as pd
    f = S.dir / "simulations.tsv"
    n = len(S.mdf)
    if not f.exists():
        return None, 0, n
    sim = pd.read_csv(f, sep="\t")

    # the files write the overrides as numbers, the measurement table as parameter ids: the key leaves them out,
    # and rows with the same key are matched in their order
    def key(df, i):
        def g(c):
            if c not in df:
                return ""
            v = df[c].iloc[i]
            if _nan(v):
                return ""
            if c == "time":
                try:
                    return f"{float(v):.6g}"
                except (TypeError, ValueError):
                    return str(v)
            return str(v)
        return tuple(g(c) for c in ("observableId", "simulationConditionId", "preequilibrationConditionId", "time"))
    # some files flatten the observable id ("obs__par__cond"): keep its first part when that is an observable
    oid = sim.observableId.astype(str)
    sim = sim.assign(observableId=[o if o in S.obs else (o.split("__")[0] if o.split("__")[0] in S.obs else o)
                                   for o in oid])
    ref = {}
    for i in range(len(sim)):
        ref.setdefault(key(sim, i), []).append(float(sim.simulation.iloc[i]))
    r = np.full(n, np.nan)
    used = {}
    for i in range(n):
        k = key(S.mdf, i)
        j = used.get(k, 0)
        if k in ref and j < len(ref[k]):
            r[i] = ref[k][j]
        used[k] = j + 1
    m = np.isfinite(r)
    if m.sum() == 0:
        return None, 0, n
    # a file that holds the measurements in place of the simulations is not a reference
    same = np.abs(r[m] - S.y[m]) <= 1e-9 * np.maximum(np.abs(S.y[m]), 1e-300)
    if np.mean(same) >= 0.9:
        return None, 0, n
    floor = 1e-6 * np.max(np.abs(r[m]))
    err = np.abs(h[m] - r[m]) / np.maximum(np.abs(r[m]), max(floor, 1e-300))
    return float(np.nanmax(np.where(np.isfinite(err), err, np.inf))), int(m.sum()), n
