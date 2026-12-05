"""Niche J, step J2 (docs/J.md): the used flow U_C on the controls of semcontrols. Rules J2a-J2i and the expectations
are in docs/J.md (fixed before this run).

    python experiments/e34_j2_semcontrols.py            # the full run (2 workers)
    python experiments/e34_j2_semcontrols.py --smoke    # 3 organisms and 3 readers, for the code only
"""
import json
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "semcontrols" / "src"))
sys.path.insert(0, str(Path(__file__).parent))
import semcontrols as sc  # noqa: E402
from semcontrols import controls, scores  # noqa: E402
from common import RES, save_json  # noqa: E402

C1_IDS = [d["i"] for d in json.load(open(RES / "e23_b4a_homeostat.json"))["organisms"]]


def heat_and_l(s):
    """q_X and l_X = sum of M_ii over the agent (docs/H.md, H1), M = B - D S^-1."""
    Dd = np.diag(s.D); M = s.B - s.D @ np.linalg.inv(s.S)
    q = np.diag(s.B @ s.S @ M.T) / Dd
    return float(q[s.agent].sum()), float(np.diag(M)[s.agent].sum())


def run_homeostat(args):
    i, version = args
    s = controls.homeostat(i, version)
    r = scores.used_flow(s, details=True)
    q_X, l_M = heat_and_l(s)
    return dict(name=s.name, i=i, version=version, q_X=q_X, l_M=l_M, **r)


def run_reader(j):
    s = controls.reader(j)
    r = scores.used_flow(s, details=True)
    return dict(name=s.name, j=j, **r)


def main(smoke=False):
    t0 = time.time()
    ids = [0, 1, 2] if smoke else list(range(400))
    rids = [0, 1, 2] if smoke else list(range(200))
    jobs = [(i, v) for i in ids for v in ("intact", "nofeedback")]
    with ProcessPoolExecutor(2) as ex:
        hom = list(ex.map(run_homeostat, jobs, chunksize=1))
        rea = list(ex.map(run_reader, rids, chunksize=1))
    cache = {r["name"]: r["U"] for r in hom + rea}
    by = {(r["i"], r["version"]): r for r in hom}
    v, res = {}, {}

    # J2a: the package against J1, and l(1) against sum M_ii
    old = {r["i"]: r["U_C"] for r in json.load(open(RES / "e33_j1_used_flow.json"))["rows"] if r["fam"] == "H"}
    d1 = max(abs(by[(i, "intact")]["U"] - old[i]) / (1 + abs(old[i])) for i in ids)
    d2 = max(abs(r["l1"] - r["l_M"]) / max(abs(r["l_M"]), 1e-300) for r in hom)
    res["J2a"] = dict(max_dev_vs_J1=d1, max_rel_dev_l1=d2)
    v["J2a"] = "pass" if (d1 <= 1e-9 and d2 <= 1e-6) else "fail"
    # J2b: Lemma 1
    lmin = min(r["l_min_seen"] for r in hom)
    res["J2b"] = dict(min_l=lmin)
    v["J2b"] = "pass" if lmin >= -1e-9 else "fail"
    # J2c: Theorem 1
    marg = min(r["q_X"] - r["l0"] - r["U"] for r in hom)
    res["J2c"] = dict(min_margin=marg)
    v["J2c"] = "pass" if marg >= -1e-9 else "fail"
    # J2d-J2f: check() of the package, on the stored values
    score = lambda s: cache[s.name]
    chk = sc.check(linear_score=score, homeostat_ids=ids, n_readers=len(rids))
    ids_c1 = [i for i in C1_IDS if i in ids]
    chk_c1 = sc.check(linear_score=score, homeostat_ids=ids_c1, n_readers=len(rids))
    res["J2d"] = chk["homeostat_zero"]; v["J2d"] = chk["homeostat_zero"]["verdict"]
    res["J2e"] = dict(c1=chk_c1["homeostat_order"], all_400=chk["homeostat_order"])
    v["J2e"] = chk_c1["homeostat_order"]["verdict"]
    res["J2f"] = chk["reader_zero"]; v["J2f"] = chk["reader_zero"]["verdict"]
    res["J2f"]["n_zero_channel"] = sum(r["zero_channel"] for r in rea)
    # J2g: the tests of the package
    pt = subprocess.run([sys.executable, "-m", "pytest", "-q", str(ROOT / "semcontrols" / "tests")],
                        capture_output=True, text=True, cwd=ROOT)
    res["J2g"] = dict(returncode=pt.returncode, tail=pt.stdout.strip().splitlines()[-1] if pt.stdout else "")
    v["J2g"] = "pass" if pt.returncode == 0 else "fail"
    # J2h: descriptive, without feedback
    nf = [by[(i, "nofeedback")] for i in ids]
    U = np.array([r["U"] for r in nf]); l0 = np.array([r["l0"] for r in nf]); l1 = np.array([r["l1"] for r in nf])
    neg = U < -1e-9
    res["J2h"] = dict(n=len(nf), n_negative=int(neg.sum()),
                      U_over_l0=[float(np.median(U / l0)), float(np.min(U / l0)), float(np.max(U / l0))],
                      n_l1_minus_l0_positive=int(np.sum(l1 - l0 > 1e-9)),
                      l1_minus_l0=[float(np.median(l1 - l0)), float(np.min(l1 - l0)), float(np.max(l1 - l0))],
                      p_at_min=[float(r["p"]) for r in nf], theta_at_min=[float(r["theta"]) for r in nf],
                      n_min_at_p0=int(sum(r["p"] == 0.0 for r in nf)))
    # J2i: the row of the README table
    res["J2i"] = dict(homeostat_zero=v["J2d"], homeostat_order=v["J2e"], reader_zero=v["J2f"], rocks_order="n/a",
                      order_frac_c1=chk_c1["homeostat_order"]["frac"], order_ci_c1=chk_c1["homeostat_order"]["ci"])
    res["time_s"] = time.time() - t0
    name = "e34_j2_semcontrols_smoke" if smoke else "e34_j2_semcontrols"
    save_json(name + ".json", dict(verdicts=v, results=res, homeostats=hom, readers=rea))
    small = {k: (dict(x for x in r.items() if k != "J2h" or x[0] not in ("p_at_min", "theta_at_min"))
                 if isinstance(r, dict) else r) for k, r in res.items()}
    lines = ["# E34: the used flow U_C on the controls of semcontrols (docs/J.md, J2)", "",
             "| Rule | Verdict |", "|---|---|"] + [f"| {k} | {x} |" for k, x in v.items()]
    lines += ["", "```", json.dumps(small, indent=1, default=float), "```"]
    (RES / (name + ".md")).write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main(smoke="--smoke" in sys.argv)
