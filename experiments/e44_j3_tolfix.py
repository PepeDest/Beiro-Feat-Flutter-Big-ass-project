"""docs/J.md, step J3-tol (rule written 2026-12-11, before this run): U_C again with the relative tolerance of
used_flow, for the J3 networks and the J1 systems whose old optimum is not H = 1.

For each such network: the screen (Var(target) at the old (p, theta), on the grid of used_flow). If the old optimum is
still feasible with the new tolerance, U_C does not change. Otherwise used_flow (or class_C of e33 for J1) runs again.

    python experiments/e44_j3_tolfix.py --j3 --workers 4      # J3: writes cluster_out_j/j3n_tolfix/ (resumes)
    python experiments/e44_j3_tolfix.py --j1                  # J1: writes results/e33_j1_used_flow_tolfix.json
    python experiments/e44_j3_tolfix.py --summary             # the counts of the changes
"""
import argparse, json, os, pathlib, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
for p in (HERE, ROOT / "src", ROOT / "semcontrols" / "src"):
    sys.path.insert(0, str(p))

OLD = ROOT / "cluster_out_j" / "j3n"
NEW = ROOT / "cluster_out_j" / "j3n_tolfix"


def is_one(p, th):
    return p is not None and p >= 1 - 1e-9 and th <= 1e-9


def screen_and_fix(row):
    import e35_j3_crn as e35
    from semcontrols.usedflow import _Spec, GRID, used_flow
    net = e35.draw(row["k"])
    x = e35.steady(net)
    s, _, _ = e35.lna(net, x)
    X, h, T = list(s.agent), s.env[0], s.target[0]
    chan = np.array([a not in s.target for a in X])
    B, D, S = np.asarray(s.B, float), np.asarray(s.D, float), np.asarray(s.S, float)
    # pre-screen (docs/J.md, J3-tol, deviation before the run): the exact rise from the residues of Corollary 4.3.
    # Below -1e-3 Var(target) the old optimum is feasible on the grid too (the grid error is below 7e-4 Var, K5a)
    import e41_k5_criterion as e41
    rs, rr, deg = e41.residues(B, D, X, h, T, chan)
    vt1_exact = float(S[T, T])
    if not deg:
        rise_exact = -e41.dV_res(rs, rr, e41.H_first(row["p"], row["theta"]))
        if rise_exact < -1e-3 * abs(vt1_exact):
            return dict(changed=False, rise_rel=rise_exact / vt1_exact, screen="exact")
    sp = _Spec(B, D, S, X, h, T, chan, GRID)
    vt1 = float(sp.S1[sp.iT, sp.iT])
    R = sp.functionals(row["p"] / (1 + 1j * sp.w * row["theta"]) - 1.0)[0]
    rise = float(sp.var_T(R)) - vt1
    if rise <= 1e-12 * abs(vt1):
        return dict(changed=False, rise_rel=rise / vt1, screen="grid")
    r = used_flow(s, details=True)
    return dict(changed=True, rise_rel=rise / vt1, U_old=row["U"], p_old=row["p"], theta_old=row["theta"],
                U=r["U"], p=r["p"], theta=r["theta"], l_min=r["l_min_seen"])


def do_file(name):
    out = NEW / name
    if out.exists():
        return name, 0
    d = json.loads((OLD / name).read_text())
    n_fix = 0
    for row in d["result"]:
        if not row.get("ok") or row.get("p") is None or is_one(row["p"], row["theta"]):
            continue
        f = screen_and_fix(row)
        row["tolfix_rise_rel"] = f["rise_rel"]
        if f["changed"]:
            n_fix += 1
            row["tolfix"] = dict(U_old=f["U_old"], p_old=f["p_old"], theta_old=f["theta_old"])
            row["U"], row["p"], row["theta"] = f["U"], f["p"], f["theta"]
            row["l_min"] = min(row["l_min"], f["l_min"]) if row.get("l_min") is not None else f["l_min"]
    d["tolfix"] = dict(date="2026-12-11", n_changed=n_fix)
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(d))
    tmp.replace(out)
    return name, n_fix


def run_j3(workers, limit=None):
    from concurrent.futures import ProcessPoolExecutor
    NEW.mkdir(exist_ok=True)
    names = sorted(f.name for f in OLD.glob("*.json"))[:limit]
    t0, done, total = time.time(), 0, 0
    with ProcessPoolExecutor(workers) as ex:
        for name, n in ex.map(do_file, names):
            done += 1; total += n
            if done % 20 == 0 or done == len(names):
                print(f"{time.strftime('%H:%M:%S')} {done}/{len(names)} files, {total} changed, "
                      f"{(time.time() - t0) / 3600:.2f} h", flush=True)


def run_j1():
    import e31_h_energy as e31
    import e33_j1_used_flow as e33
    old = json.loads((ROOT / "results" / "e33_j1_used_flow.json").read_text())
    rows, changed = [], 0
    for r in old["rows"]:
        r = dict(r)
        if not is_one(r["p_C"], r["theta_C"]):
            sy = e31.family_h()[r["i"]] if r["fam"] == "H" else e31.draw_r(r["i"])
            sp = e33.Spec(sy, e31.Grid(**e33.GRID))
            vt1 = float(sp.S1[sp.iT, sp.iT])
            R = sp.functionals(r["p_C"] / (1 + 1j * sp.w * r["theta_C"]) - 1.0)[0]
            rise = float(sp.var_T(R)) - vt1
            r["tolfix_rise_rel"] = rise / vt1
            if rise > 1e-12 * abs(vt1):
                C = e33.class_C(sp)
                r["tolfix"] = dict(U_old=r["U_C"], p_old=r["p_C"], theta_old=r["theta_C"])
                r.update(U_C=C["U"], p_C=C["p"], theta_C=C["theta"])
                changed += 1
        rows.append(r)
    out = dict(note="docs/J.md, J3-tol: U_C with the relative tolerance", n_changed=changed, rows=rows)
    (ROOT / "results" / "e33_j1_used_flow_tolfix.json").write_text(json.dumps(out, indent=1))
    print("J1 changed:", changed)


def summary():
    ch, big, nfile = [], 0.0, 0
    for f in sorted(NEW.glob("*.json")):
        nfile += 1
        for r in json.loads(f.read_text())["result"]:
            if "tolfix" in r:
                ch.append(dict(k=r["k"], helpful=r["helpful"], U_old=r["tolfix"]["U_old"], U=r["U"]))
    d = [c["U"] - c["U_old"] for c in ch]
    res = dict(files=nfile, n_changed=len(ch), n_changed_helpful=sum(c["helpful"] for c in ch),
               max_rise_U=max(d) if d else 0.0, min_rise_U=min(d) if d else 0.0,
               n_U_was_pos_now_not=sum(1 for c in ch if c["U_old"] > 1e-9 >= c["U"]),
               n_U_was_not_now_pos=sum(1 for c in ch if c["U_old"] <= 1e-9 < c["U"]), changed=ch[:200])
    (ROOT / "results" / "e44_j3_tolfix_summary.json").write_text(json.dumps(res, indent=1))
    print({k: v for k, v in res.items() if k != "changed"})


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--j3", action="store_true")
    ap.add_argument("--j1", action="store_true")
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    if a.j3:
        run_j3(a.workers, a.limit)
    if a.j1:
        run_j1()
    if a.summary:
        summary()
