"""An independent evaluator of the reaction rates of an SBML model, for the exact Jacobian of K1-r (docs/K1r.md).

It reads the kinetic laws, the assignment rules and the function definitions with libsbml and evaluates them with its
own code (not the roadrunner code). The values of the parameters and the compartment sizes come from a roadrunner
object at the steady state. The evaluator works with complex numbers, so the complex-step derivative

    dv/dx_j = Im v(x + i h e_j) / h,   h = 1e-30 max(|x_j|, 1e-9)

is exact to the rounding of one evaluation (there is no difference of two close numbers).
A model is "covered" only if the evaluator gives the roadrunner reaction rates at the steady state and at perturbed
states (the check is in e53_k1r.py).
"""
import math
import numpy as np
import libsbml

L = libsbml


class Unsupported(Exception):
    pass


def _re(x):
    return x.real if isinstance(x, complex) else (np.real(x) if isinstance(x, np.ndarray) else x)


class Evaluator:
    def __init__(self, path, rr):
        doc = L.readSBMLFromFile(str(path))
        m = doc.getModel()
        if m is None:
            raise Unsupported("no model")
        self.m = m
        self.funcs = {}
        for fd in m.getListOfFunctionDefinitions():
            lam = fd.getMath()
            if lam is None:
                raise Unsupported("function without math")
            n = lam.getNumChildren()
            args = [lam.getChild(k).getName() for k in range(n - 1)]
            self.funcs[fd.getId()] = (args, lam.getChild(n - 1))
        rm = rr.model
        self.comp = dict(zip(rm.getCompartmentIds(), rm.getCompartmentVolumes()))
        self.par = dict(zip(rm.getGlobalParameterIds(), rm.getGlobalParameterValues()))
        self.sp_comp, self.sp_amount = {}, {}
        for s in m.getListOfSpecies():
            self.sp_comp[s.getId()] = s.getCompartment()
            self.sp_amount[s.getId()] = bool(s.getHasOnlySubstanceUnits())
        self.rules = {}
        for r in m.getListOfRules():
            if r.isAssignment():
                self.rules[r.getVariable()] = r.getMath()
            else:
                raise Unsupported("rate or algebraic rule")
        self.rxn = []
        for r in m.getListOfReactions():
            kl = r.getKineticLaw()
            if kl is None or kl.getMath() is None:
                raise Unsupported("reaction without kinetic law")
            loc = {}
            for p in list(kl.getListOfParameters()) + list(kl.getListOfLocalParameters()):
                loc[p.getId()] = p.getValue()
            self.rxn.append((r.getId(), kl.getMath(), loc))
        self.time = float(rr.model.getTime())

    # -------------------------------------------------------------- the symbols
    def _value(self, name, env, cache, args):
        if args is not None and name in args:
            return args[name]
        if name in env["local"]:
            return env["local"][name]
        if name in cache:
            return cache[name]
        if name in self.rules:
            if name in env["busy"]:
                raise Unsupported("cyclic rules")
            env["busy"].add(name)
            # a rule does not see the local parameters of the reaction that asks for it
            v = self.ev(self.rules[name], dict(conc=env["conc"], local={}, busy=env["busy"]), cache, None)
            env["busy"].discard(name)
            cache[name] = v
            return v
        if name in env["conc"]:
            c = env["conc"][name]
            v = c * self.comp[self.sp_comp[name]] if self.sp_amount[name] else c
            cache[name] = v
            return v
        if name in self.par:
            return self.par[name]
        if name in self.comp:
            return self.comp[name]
        raise Unsupported(f"unknown symbol {name}")

    # -------------------------------------------------------------- the math
    def ev(self, a, env, cache, args):
        t = a.getType()
        nc = a.getNumChildren()
        ch = lambda k: self.ev(a.getChild(k), env, cache, args)
        if t == L.AST_INTEGER:
            return float(a.getInteger())
        if t in (L.AST_REAL, L.AST_REAL_E, L.AST_RATIONAL):
            return float(a.getReal())
        if t == L.AST_NAME:
            return self._value(a.getName(), env, cache, args)
        if t == L.AST_NAME_TIME:
            return self.time
        if t == L.AST_NAME_AVOGADRO:
            return 6.02214179e23
        if t == L.AST_CONSTANT_E:
            return math.e
        if t == L.AST_CONSTANT_PI:
            return math.pi
        if t == L.AST_CONSTANT_TRUE:
            return True
        if t == L.AST_CONSTANT_FALSE:
            return False
        if t == L.AST_PLUS:
            s = 0.0
            for k in range(nc):
                s = s + ch(k)
            return s
        if t == L.AST_MINUS:
            return -ch(0) if nc == 1 else ch(0) - ch(1)
        if t == L.AST_TIMES:
            p = 1.0
            for k in range(nc):
                p = p * ch(k)
            return p
        if t == L.AST_DIVIDE:
            return ch(0) / ch(1)
        if t in (L.AST_POWER, L.AST_FUNCTION_POWER):
            b, e = ch(0), ch(1)
            if not isinstance(e, complex) and float(e).is_integer() and abs(e) < 64:
                return b ** int(e)
            return np.power(complex(b), e) if isinstance(b, complex) or _re(b) < 0 else b ** e
        if t == L.AST_FUNCTION_EXP:
            return np.exp(ch(0))
        if t == L.AST_FUNCTION_LN:
            return np.log(ch(0))
        if t == L.AST_FUNCTION_LOG:
            if nc == 1:
                return np.log10(ch(0))
            return np.log(ch(1)) / np.log(ch(0))
        if t == L.AST_FUNCTION_ROOT:
            if nc == 1:
                return np.sqrt(ch(0))
            return ch(1) ** (1.0 / ch(0))
        if t == L.AST_FUNCTION_ABS:
            x = ch(0)
            return -x if _re(x) < 0 else x
        if t in (L.AST_FUNCTION_FLOOR, L.AST_FUNCTION_CEILING):
            x = _re(ch(0))
            return float(math.floor(x) if t == L.AST_FUNCTION_FLOOR else math.ceil(x))
        trig = {L.AST_FUNCTION_SIN: np.sin, L.AST_FUNCTION_COS: np.cos, L.AST_FUNCTION_TAN: np.tan,
                L.AST_FUNCTION_SINH: np.sinh, L.AST_FUNCTION_COSH: np.cosh, L.AST_FUNCTION_TANH: np.tanh,
                L.AST_FUNCTION_ARCSIN: np.arcsin, L.AST_FUNCTION_ARCCOS: np.arccos,
                L.AST_FUNCTION_ARCTAN: np.arctan}
        if t in trig:
            return trig[t](ch(0))
        if t == L.AST_FUNCTION_PIECEWISE:
            for k in range(0, nc - 1, 2):
                if bool(ch(k + 1)):
                    return ch(k)
            if nc % 2 == 1:
                return ch(nc - 1)
            raise Unsupported("piecewise without otherwise")
        rel = {L.AST_RELATIONAL_EQ: lambda x, y: x == y, L.AST_RELATIONAL_NEQ: lambda x, y: x != y,
               L.AST_RELATIONAL_GT: lambda x, y: x > y, L.AST_RELATIONAL_GEQ: lambda x, y: x >= y,
               L.AST_RELATIONAL_LT: lambda x, y: x < y, L.AST_RELATIONAL_LEQ: lambda x, y: x <= y}
        if t in rel:
            vals = [_re(ch(k)) for k in range(nc)]
            return all(rel[t](vals[k], vals[k + 1]) for k in range(nc - 1))
        if t == L.AST_LOGICAL_AND:
            return all(bool(ch(k)) for k in range(nc))
        if t == L.AST_LOGICAL_OR:
            return any(bool(ch(k)) for k in range(nc))
        if t == L.AST_LOGICAL_NOT:
            return not bool(ch(0))
        if t == L.AST_LOGICAL_XOR:
            return sum(bool(ch(k)) for k in range(nc)) % 2 == 1
        if hasattr(L, "AST_FUNCTION_MAX") and t in (L.AST_FUNCTION_MAX, L.AST_FUNCTION_MIN):
            vals = [ch(k) for k in range(nc)]
            key = [_re(v) for v in vals]
            return vals[int(np.argmax(key) if t == L.AST_FUNCTION_MAX else np.argmin(key))]
        if t == L.AST_FUNCTION:
            name = a.getName()
            if name not in self.funcs:
                raise Unsupported(f"unknown function {name}")
            fargs, body = self.funcs[name]
            vals = {fa: ch(k) for k, fa in enumerate(fargs)}
            return self.ev(body, env, {}, vals)
        raise Unsupported(f"AST type {t} ({a.getName()})")

    def rates(self, conc):
        """conc: dict species id -> concentration (floating and boundary). Returns the reaction rates (array)."""
        cache = {}
        out = []
        for rid, math_, loc in self.rxn:
            env = dict(conc=conc, local=loc, busy=set())
            out.append(self.ev(math_, env, cache, None))
        return np.array(out, dtype=complex)
