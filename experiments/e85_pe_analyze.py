"""Step PE (docs/PE.md): the verdicts of PE-1, PE-2 and PE-3 from cluster_out_pe/."""
import json
import numpy as np
from e85_pe_petab import OUT, RES, MODELS, N_MIN, ROBUST_HI, ROBUST_LO, CLEAR_Q


def model_table(name):
    jf = OUT / f"{name}.json"
    if not jf.exists():
        return dict(model=name, status="missing")
    o = json.loads(jf.read_text())
    row = dict(model=name, status=o.get("status"), ref_status=o.get("ref_status"), ref_err=o.get("ref_err"),
               n_sampled=o.get("n_sampled"), n_acc=o.get("n_acc"), n_sim=o.get("n_sim"),
               sample_status=o.get("sample_status"), sec=o.get("sec"), rank=o.get("rank"),
               n_out=len(o.get("outputs", [])), n_in=len(o.get("inputs", [])))
    nf = OUT / f"{name}.npz"
    if o.get("status") != "ok" or not nf.exists():
        return row
    z = np.load(nf)
    c0, b0, q0 = z["c0"], z["b0"], z["q0"]
    row["n_path"] = int(c0.sum())
    row["n_B0"] = int((c0 & b0).sum())
    if "Cs" not in z.files or len(z["Cs"]) == 0:
        row["n_valid"] = 0
        return row
    ok = z["ok"]
    Cs, Bs, Qs = z["Cs"][ok], z["Bs"][ok], z["Qs"][ok]
    row["n_valid"] = int(ok.sum())
    nv = Cs.sum(axis=0)
    fB = np.where(nv > 0, (Cs & Bs).sum(axis=0) / np.maximum(nv, 1), np.nan)
    fclear = np.where(nv > 0, (Cs & Bs & (Qs >= CLEAR_Q)).sum(axis=0) / np.maximum(nv, 1), np.nan)
    cls = np.full(c0.shape, "", dtype=object)
    cls[c0 & (nv < N_MIN)] = "too_few"
    sel = c0 & (nv >= N_MIN)
    cls[sel & (fB >= ROBUST_HI)] = "robust_B"
    cls[sel & (fB <= ROBUST_LO)] = "robust_A"
    cls[sel & (fB > ROBUST_LO) & (fB < ROBUST_HI)] = "depends"
    row["classes"] = {}
    for lab0, msk0 in (("B0", c0 & b0), ("A0", c0 & ~b0)):
        row["classes"][lab0] = {k: int(((cls == k) & msk0).sum()) for k in ("robust_B", "robust_A", "depends",
                                                                             "too_few")}
    rb = np.argwhere((cls == "robust_B") & (q0 >= CLEAR_Q))
    row["robust_clear_B"] = [dict(output=o["outputs"][i], input=o["inputs"][j], fB=float(fB[i, j]),
                                  f_clear=float(fclear[i, j]), q0=float(q0[i, j]), n_valid=int(nv[i, j]))
                             for i, j in rb]
    row["n_robust_B"] = int((cls == "robust_B").sum())
    row["n_robust_clear_B"] = len(rb)
    if "X" in z.files and len(z["X"]):
        row["median_sd_scaled"] = float(np.median(np.std(z["X"], axis=0)))
        row["median_dnllh"] = float(np.median(z["D"]))
    return row


def analyze():
    rows = [model_table(m) for m in MODELS]
    lines = []
    tot = {}
    for grp, accept in (("checked", ("pass",)), ("not_checked", ("not_checked",))):
        t = dict(models=0, paths=0, B0=0, classes={"B0": {}, "A0": {}}, robust_clear_B=0, models_with_rcB=0)
        for r in rows:
            if r.get("status") != "ok" or r.get("ref_status") not in accept or r.get("n_valid", 0) < N_MIN:
                continue
            t["models"] += 1
            t["paths"] += r["n_path"]
            t["B0"] += r["n_B0"]
            for k0 in ("B0", "A0"):
                for k, v in r["classes"][k0].items():
                    t["classes"][k0][k] = t["classes"][k0].get(k, 0) + v
            t["robust_clear_B"] += r["n_robust_clear_B"]
            t["models_with_rcB"] += int(r["n_robust_clear_B"] > 0)
        tot[grp] = t
    v1 = "yes" if tot["checked"]["robust_clear_B"] >= 1 else "no"
    res = dict(models=rows, totals=tot, verdict_PE1=v1)
    RES.mkdir(exist_ok=True)
    (RES / "e85_pe_results.json").write_text(json.dumps(res, indent=1, default=float))
    for r in rows:
        lines.append(f"{r['model']:30s} {str(r.get('status')):18s} ref={str(r.get('ref_status')):11s} "
                     f"acc={r.get('n_acc')} valid={r.get('n_valid')} paths={r.get('n_path')} B0={r.get('n_B0')} "
                     f"classes={r.get('classes')} rcB={r.get('n_robust_clear_B')}")
    lines.append(json.dumps(tot, indent=1))
    lines.append(f"PE-1 verdict: {v1}")
    txt = "\n".join(lines)
    (RES / "e85_pe_results.log").write_text(txt, encoding="utf-8")
    print(txt)
