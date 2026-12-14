"""D8 part 2 (docs/D8.md): the synthetic cell of Ruzzante et al. 2023, rebuilt, with zero-information controls.

State: y = Y_S (signal outside, 0..5), s = X_Sper (perceived level, 0..5), xin = X_Sin (0..5), tox = X_ptox (0..8).
The system is X = (xin, s, tox). Exact propagation of the law (no sampling). The paper gives the rules in words, so 8
variants of the open choices are computed, and one is selected by a rule fixed before the run (docs/D8.md, D8.12).

    python experiments/e76_d8_ruzzante.py
"""
import itertools
import json
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
T_END, T_STAR, P_DEG, DEAD_BITS, TOX_MAX = 14, 6, 0.1, 100.0, 8
LEVELS = range(6)

# Fig. 2a of the paper, read by eye before the run (bits, t = 0..14). Written in docs/D8.md, D8.12.
FIG_ACTUAL = [-2.3, -2.3, -2.3, -2.3, -3, -23, -23, -23, -37, -53, -70, -87, -103, -103, -103]
FIG_SCRAMBLED = [-2.3, -2.3, -2.3, -2.3, -3, -40, -40, -40, -52, -65, -78, -92, -103, -103, -103]


def step(state, var):
    """All (probability, next state) pairs of one step. var = (r5, internalize_first, degrade_first)."""
    r5, int_first, deg_first = var
    y, s, xin, tox = state
    if tox == 0:                                       # dead: the system is frozen (rule 8)
        outs = [(1.0, (y, s, xin, tox))]
        if y > 0:
            outs = [(1 - P_DEG, (y, s, xin, tox)), (P_DEG, (0, s, xin, tox))]
        return outs
    branches = [(1 - P_DEG, False), (P_DEG, True)] if y > 0 else [(1.0, False)]
    outs = []
    for p, deg in branches:
        yy, ss, xi, tx = y, s, xin, tox
        if deg and deg_first:                          # rule 2: S goes away, the receptors see 0
            yy, ss = 0, 0
        tx = tx - 1                                    # rule 4: release of 1 level
        if r5 and yy > 0:                              # rule 5: new toxin while S is present
            tx = min(TOX_MAX, tx + 1)

        def internalize(xi, ss):
            return xi + 1 if ss > xi else xi           # rule 3
        if int_first:
            xi = internalize(xi, ss)
        if yy > 0 and yy - xi <= 1 and tx > 0:         # rule 6: production of Y_S levels, then rule 7
            tx = min(TOX_MAX, tx + yy)
            yy, ss = 0, 0
        if not int_first:
            xi = internalize(xi, ss)
        if deg and not deg_first:
            yy, ss = 0, 0
        outs.append((p, (yy, ss, xi, max(tx, 0))))
    return outs


def propagate(p0, var):
    """p0: dict state -> prob. Returns the law of the system X = (xin, s, tox) at t = 0..T_END."""
    laws, p = [], dict(p0)
    for t in range(T_END + 1):
        lx = {}
        for (y, s, xin, tox), q in p.items():
            lx[(xin, s, tox)] = lx.get((xin, s, tox), 0.0) + q
        laws.append(lx)
        if t == T_END:
            break
        nxt = {}
        for st, q in p.items():
            for pp, ns in step(st, var):
                nxt[ns] = nxt.get(ns, 0.0) + q * pp
        p = nxt
    return laws


def viability(lx):
    """V = -S: Shannon entropy of the system in bits, plus 100 bits for each unit of probability in the dead states."""
    q = np.array([v for v in lx.values() if v > 0])
    dead = sum(v for (xin, s, tox), v in lx.items() if tox == 0)
    return float(-(-(q * np.log2(q)).sum() + DEAD_BITS * dead))


def mutual_info(joint):
    """joint: dict (s, y) -> prob."""
    ps, py = {}, {}
    for (s, y), q in joint.items():
        ps[s] = ps.get(s, 0) + q; py[y] = py.get(y, 0) + q
    return float(sum(q * np.log2(q / (ps[s] * py[y])) for (s, y), q in joint.items() if q > 0))


PY0 = {y: (0.2 if y >= 1 else 0.0) for y in LEVELS}     # rule 1: Y_S uniform on 1..5


def initial(channel):
    """channel: dict y -> dict s -> prob. X_Sin = 0, X_ptox = 5 (rule 1)."""
    p0, joint = {}, {}
    for y, py in PY0.items():
        if py == 0:
            continue
        for s, q in channel[y].items():
            if q > 0:
                p0[(y, s, 0, 5)] = p0.get((y, s, 0, 5), 0) + py * q
                joint[(s, y)] = joint.get((s, y), 0) + py * q
    return p0, joint


def partitions():
    """The 32 coarse-grainings of the ordered levels 0..5 into blocks of adjacent levels."""
    for cuts in itertools.product([0, 1], repeat=5):
        blocks, cur = [], [0]
        for lev, c in zip(range(1, 6), cuts):
            if c:
                blocks.append(cur); cur = [lev]
            else:
                cur.append(lev)
        blocks.append(cur)
        yield blocks


def coarse_channel(blocks):
    """p(s | phi(y)) of the actual law (s = y): s is uniform over the levels of the block that have p(y) > 0."""
    ch = {}
    for b in blocks:
        w = {lev: PY0[lev] for lev in b}
        tot = sum(w.values())
        for y in b:
            ch[y] = {s: (w[s] / tot if tot > 0 else (1.0 if s == y else 0.0)) for s in b}
    return ch


def run_variant(var):
    out = {}
    act = {y: {y: 1.0} for y in LEVELS}
    p0, j = initial(act)
    Va = [viability(l) for l in propagate(p0, var)]
    out["I_actual"] = mutual_info(j); out["V_actual"] = Va
    scr = {y: {s: PY0[s] for s in LEVELS} for y in LEVELS}
    p0, j = initial(scr)
    out["V_scrambled"] = [viability(l) for l in propagate(p0, var)]
    rows = []
    for blocks in partitions():
        p0, j = initial(coarse_channel(blocks))
        V = [viability(l) for l in propagate(p0, var)]
        rows.append(dict(blocks=blocks, I=mutual_info(j), V6=V[T_STAR]))
    out["interventions"] = rows
    keep = [r for r in rows if abs(r["V6"] - Va[T_STAR]) <= 0.01]
    imin = min(r["I"] for r in keep)
    out["I_S"] = imin
    out["optimal"] = [r["blocks"] for r in keep if abs(r["I"] - imin) < 1e-9]
    out["max_dV6_of_optimal"] = max(abs(r["V6"] - Va[T_STAR]) for r in keep if abs(r["I"] - imin) < 1e-9)
    blind = {}
    for c in LEVELS:                                   # constant perception: no information at t = 0
        p0, j = initial({y: {c: 1.0} for y in LEVELS})
        blind[c] = [viability(l) for l in propagate(p0, var)]
    out["V_blind"] = blind
    rms = np.sqrt(np.mean((np.array(Va) - FIG_ACTUAL) ** 2 + (np.array(out["V_scrambled"]) - FIG_SCRAMBLED) ** 2) / 2)
    out["rms_fig"] = float(rms)
    return out


def ffree(v, floor, full):
    return float((v - floor) / (full - floor)) if full != floor else float("nan")


def main():
    res = {}
    for var in itertools.product([False, True], repeat=3):
        name = f"r5={int(var[0])},int_first={int(var[1])},deg_first={int(var[2])}"
        res[name] = run_variant(var)
    sel = min(res, key=lambda k: res[k]["rms_fig"])
    summ = {}
    for name, r in res.items():
        t = T_STAR
        floor, full = r["V_blind"][0][t], r["V_actual"][t]
        best_c = max(range(6), key=lambda c: r["V_blind"][c][t])
        summ[name] = dict(rms_fig=r["rms_fig"], I_S=r["I_S"], optimal=r["optimal"],
                          V6_actual=full, V6_scrambled=r["V_scrambled"][t], V6_floor=floor,
                          best_constant=best_c, V6_best_constant=r["V_blind"][best_c][t],
                          F_free_best_constant=ffree(r["V_blind"][best_c][t], floor, full),
                          F_free_scrambled=ffree(r["V_scrambled"][t], floor, full),
                          F_free_best_constant_by_t={tt: ffree(r["V_blind"][best_c][tt], r["V_blind"][0][tt],
                                                               r["V_actual"][tt]) for tt in range(5, 13)})
    s = summ[sel]
    agrees = (abs(s["I_S"] - 1.92) <= 0.01 and [1, 2] in [b for o in s["optimal"] for b in o]
              and s["rms_fig"] <= 5)
    verdicts = dict(selected=sel, D8_3s="agrees" if agrees else "disagrees",
                    D8_3=dict(F_free_best_constant=s["F_free_best_constant"], F_free_scrambled=s["F_free_scrambled"],
                              range_over_variants=[min(v["F_free_best_constant"] for v in summ.values()),
                                                   max(v["F_free_best_constant"] for v in summ.values())]))
    (ROOT / "results" / "e76_d8_ruzzante.json").write_text(json.dumps(dict(verdicts=verdicts, summary=summ,
                                                                           full=res), indent=1))
    print(json.dumps(dict(verdicts=verdicts, selected=s), indent=1))


if __name__ == "__main__":
    main()
