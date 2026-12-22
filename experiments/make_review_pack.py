"""Make the package for the external reviewers: one folder and one zip for each paper (PDF, data, rules, check script).

    python experiments/make_review_pack.py d e f j k      -> review_pack/ (not in git). --text-only keeps the data files
    python experiments/make_review_pack.py zip            -> one zip for each paper
    python experiments/make_review_pack.py chat           -> two files for each paper, for a chat with no code
    python experiments/make_review_pack.py all            -> one zip with the five papers and a general README

The CSV files come from the stored outputs. The script computes nothing new, except sums and means over runs. Each
folder also gets check_numbers.py, which computes the main numbers of the paper from the CSV files only.
"""
import csv
import gzip
import json
import pathlib
import shutil
import subprocess
import sys
import zipfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "review_pack"
RES = ROOT / "results"
TEXT = ROOT / "docs" / "review_pack"
DOCS = dict(d=["D", "D3dt", "D2open", "D8"], e=["E", "E2", "E6", "E7", "E8", "T3"], f=["F", "F1bias", "C"],
            j=["H", "J", "J7", "J8", "J13", "T4"],
            k=["K", "K1m", "K1x", "K1o", "K1v", "SG", "SR", "PE", "PEz", "PEm", "K2", "K3", "K4", "K4c", "K4d", "K7", "K8"])


def g(x):
    if isinstance(x, bool):
        return int(x)
    return f"{x:.8g}" if isinstance(x, float) else x


def write(path, head, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(head)
        for r in rows:
            w.writerow([g(x) for x in r])
            n += 1
    print(f"  {path.relative_to(OUT)}: {n} rows, {path.stat().st_size / 1e6:.2f} MB", flush=True)


def load(p):
    return json.loads(pathlib.Path(p).read_text())


def clean(o):
    """Drop the machine names."""
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items() if k not in ("host", "hostname", "machine")}
    return [clean(v) for v in o] if isinstance(o, list) else o


def copy_json(names, dst):
    dst.mkdir(parents=True, exist_ok=True)
    for n in names:
        (dst / n).write_text(json.dumps(clean(load(RES / n)), indent=1))


def build_d(d):
    r = load(RES / "e27_d_rochester.json")
    rows = [(s["v"], s["R"], e, v, se, s["runs"]) for s in r["d1"].values()
            for e, v, se in zip(s["curve"]["eta"], s["curve"]["V"], s["curve"]["se"])]
    write(d / "forager_curves.csv", ["v", "R", "eta", "mean_life", "se", "n_runs"], rows)
    write(d / "forager_sets.csv", ["v", "R", "eta_c_hat", "ci_low", "ci_high", "eta_c_eq4", "V_eta0", "V_eta1", "V_eq11",
                                   "F_free_blind", "F_free_deaf"],
          [(s["v"], s["R"], s["eta_c_hat"], *s["ci"], s["eta_c_pred"], s["V_actual"], s["V_eta1"], s["eq11"],
            s["F_free"][0], s["F_free_deaf"][0] if s.get("F_free_deaf") else "") for s in r["d1"].values()])
    allr, raw = [], []
    for f in sorted((ROOT / "cluster_out" / "d2").glob("*.json")):
        t = load(f)
        k, v = t["task"], t["result"]["r"]
        kind = {0: "no_agent", 1: "agent", 2: "still_agent"}.get(k["agent"], k["agent"])
        m = sum(v) / len(v)
        sd = (sum((x - m) ** 2 for x in v) / (len(v) - 1)) ** 0.5
        allr.append((k["topo"], kind, k["K"], k["eta"], m, sd, len(v)))
        if kind != "agent" or k["eta"] in (0.0, 1.0):
            raw += [(k["topo"], kind, k["K"], k["eta"], i, x) for i, x in enumerate(v)]
    write(d / "kuramoto_means.csv", ["graph", "kind", "coupling", "eta", "mean_r", "sd_r", "n_runs"], allr)
    write(d / "kuramoto_runs.csv", ["graph", "kind", "coupling", "eta", "run", "r"], raw)
    copy_json(["e81_d2_open_choices.json", "e81_d2_posthoc.json", "e63_d3dt.json", "e67_d8_pinero.json",
               "e68_d8_daisy.json", "e76_d8_ruzzante.json", "e66_d8_brand.json"], d / "json")


def build_e(d):
    write(d / "table_s1.csv", ["parameter", "value", "unit"],
          [("a_v", 157.1, "um^2/s^2"), ("lambda", 0.862, "1/s"), ("G", 1.73, "-"), ("tau_1", 0.05, "s"),
           ("tau_2", 9.9, "s"), ("D_n", 7.2e-4, "1/s"), ("tau_n", 11.75, "s")])
    p = load(RES / "e71_e8_prices.json")["sets"]
    write(d / "price_ratios.csv", ["price_family", "delta", "cost_of_optimum", "cost_of_plain_gain", "ratio"],
          [(k, x, v["cost_opt"], v["gain"], v["ratio"]) for k, s in p.items() for x, v in s.items() if isinstance(v, dict)])
    q = load(RES / "e69b_e6_estimator_posthoc.json")
    write(d / "receptor_check.csv", ["case", "predicted_ratio", "observed_centred", "se_centred", "observed_unbiased",
                                     "se_unbiased"],
          [(k, v["pred"], v["centred"]["obs"], v["centred"]["se"], v["raw"]["obs"], v["raw"]["se"])
           for k, v in q.items() if isinstance(v, dict) and "pred" in v])
    copy_json(["e30_e_coli.json", "e30b_posthoc_z_check.json", "e39_e_causal.json", "e40_e_exact.json",
               "e40b_e_exact_large_delta.json", "e47_t3_sdp.json", "e69_e6_nonlinear.json", "e70_e7_stages.json",
               "e70b_e7_bound_fix.json", "e72_e6b_pws.json"], d / "json")
    shutil.copy(ROOT / "paper_e" / "proofs" / "PROOFS.md", d / "PROOFS.md")


def _f_unit(f):
    sys.path.insert(0, str(ROOT / "experiments"))
    import e28_f_cld_map as m
    t = load(f)
    u = t["task"]["unit"]
    return u, {"_".join(map(str, k)): v for k, v in m.scores(t["result"], u).items()}


def build_f(d):
    with ProcessPoolExecutor(3) as ex:
        units = list(ex.map(_f_unit, sorted((ROOT / "cluster_out" / "f").glob("f_*.json")), chunksize=20))
    keys = list(units[0][1])
    write(d / "units_840_scores.csv", ["seed", "unit", "kind", "parameters", "life_V", "tau_star", *keys],
          [(u["seed"], u["i"], u["kind"], json.dumps(u["p"]), u["V"], u["tau_star"], *(s[k] for k in keys)) for u, s in units])
    b = [load(f) for f in sorted((ROOT / "cluster_out_k" / "f1bias_grid").glob("f1g_*.json"))]
    write(d / "filled_cells_840.csv", ["seed", "unit", "kind", "life_V", "filled_cells_80", "bias_js_80"],
          [(r["seed"], r["i"], r["kind"], r["V"], r["filled_80_null"], r["js_80_null"]) for r in b])
    copy_json(["e28_f_cld_map.json", "e75_f1bias_grid.json", "e65_f1bias.json"], d / "json")


def _net(f):
    return [r for r in load(f)["result"]]


def _sim(f):
    return [(r["k"], r["voi_sim"], r["se_voi"], r.get("var_ln_sim"), r.get("var_ln_lna")) if r["ok"]
            else (r["k"], None, None, None, r.get("reason")) for r in load(f)["result"]]


def _lin(f):
    out = []
    for l in load(f)["result"]:
        if not l.get("ok", True):
            continue
        a, b = l["records"][0], l["records"][-1]
        e = [x["F_final"] - x["F_start"] for x in l["new_envs"]]
        s = l.get("sim_final") or {}
        out.append((l["par"]["j"], l["par"]["lam"], l["par"]["tau_E"], a["F"], b["F"], b["U"], b["l0"], b["l1"], b["I_Xh"],
                    b["q_X"], sum(e) / len(e), s.get("voi_sim", ""), s.get("se_voi", "")))
    return out


def build_j(d):
    import random
    s = {(r["fam"], r["i"]): r for r in load(RES / "e31_h_energy.json")["rows"]}
    write(d / "linear_systems_2400.csv", ["family", "i", "helpful", "U_C", "p", "theta", "l0", "l1", "q_X", "q_sensor",
                                          "S_Z", "transfer_entropy_rate", "I_Xh"],
          [(r["fam"], r["i"], r["helpful"], r["U_C"], r["p_C"], r["theta_C"], r["l0"], r["l1"], r["q_X"],
            s[r["fam"], r["i"]]["q_s"], r["S_Z"], s[r["fam"], r["i"]]["Tdot"], s[r["fam"], r["i"]]["I_Xh"])
           for r in load(RES / "e33_j1_used_flow_tolfix.json")["rows"]])
    write(d / "homeostat_controls_800.csv", ["i", "version", "U_C", "p", "theta", "l0", "l1", "q_X"],
          [(r["i"], r["version"], r["U"], r["p"], r["theta"], r["l0"], r["l1"], r["q_X"])
           for r in load(RES / "e34_j2_semcontrols.json")["homeostats"]])
    base = ROOT / "cluster_out_j"
    ev = ["lineage", "lambda", "tau_E", "F_start", "F_final", "U_C_final", "l0_final", "l1_final", "I_Xh_final",
          "q_X_final", "mean_gain_new_environments", "voi_sim_final", "se_voi_final"]
    with ProcessPoolExecutor(3) as ex:
        write(d / "evolution_linear_20000.csv", ev[:11],
              (r[:11] for b in ex.map(_lin, sorted((base / "j4").glob("*.json")), chunksize=50) for r in b))
        write(d / "evolution_chemical_10000.csv", ev,
              (r for b in ex.map(_lin, sorted((base / "j4c").glob("*.json")), chunksize=50) for r in b))
        sim = {r[0]: r for b in ex.map(_sim, sorted((base / "j3s").glob("*.json")), chunksize=200) for r in b}
        agg, rows = defaultdict(lambda: [0] * 4), []
        for b in ex.map(_net, sorted((base / "j3n_tolfix").glob("*.json")), chunksize=10):
            for r in b:
                if not r["ok"]:
                    continue
                a = agg[r["n"], r["m"]]
                a[0] += 1
                a[1] += r["path"]
                a[2] += r["helpful"]
                a[3] += r["U"] > 1e-9
                z = sim.get(r["k"])
                if z:
                    rows.append((r["k"], r["n"], r["m"], r["push"], r["Omega"], r["tau_E"], r["eps"], r["path"],
                                 r["helpful"], r["U"], r["p"], r["theta"], r["l0"], r["l1"], r["I_Xh"], r["q_X"],
                                 r["sigma_chem"], "" if z[1] is None else z[1], "" if z[2] is None else z[2]))
    write(d / "networks_counts_by_n_m.csv", ["n_species", "m_reactions", "networks", "with_path", "sensor_helps",
                                             "U_C_above_1e-9"], [(*k, *v) for k, v in sorted(agg.items())])
    head = ["k", "n_species", "m_reactions", "push", "Omega", "tau_E", "eps", "path", "sensor_helps", "U_C", "p", "theta",
            "l0", "l1", "I_Xh", "q_X", "sigma_chem", "voi_sim", "se_voi"]
    random.seed(20261223)
    write(d / "networks_sample_100000.csv", head, sorted(random.sample(rows, 100000)))
    write(OUT / "extra" / "paper_J_networks_all_500000.csv", head, rows)
    copy_json(["e31b_h3_search.json", "e62_j7.json", "e35_j3_crn.json", "e35_j3_crn_tolfix.json", "e38_j_posthoc.json",
               "e38b_j_referee.json", "e36_j4_evolve.json", "e37_j4c_chem.json", "e73_j8_cond.json",
               "e74_j13_chem.json", "e56_t4.json"], d / "json")
    shutil.copy(ROOT / "paper_j" / "proofs" / "PROOFS.md", d / "PROOFS.md")


def build_k(d):
    sys.path.insert(0, str(ROOT / "experiments"))
    import e84_sg_posthoc as ph
    one, two = [], []
    for f in sorted((ROOT / "cluster_out_k" / "k1n").glob("k1n_BIOMD*.json")):
        r = load(f)["result"]
        if r.get("status") != "ok":
            continue
        F = r.get("famI")
        if F:
            one += [(r["id"], *x) for x in zip(F["out"], F["inp"], F["calm_old"], F["calm_10"], F["noise_10"])]
        F = r.get("famII")
        if F:
            c = list(zip(F["calm_10"], F["noise_10"]))
            two.append((r["id"], len(c), sum(1 - n for _, n in c), sum(a * (1 - n) for a, n in c)))
    write(d / "family_I_pathways.csv", ["model", "output", "input", "calm_B_no_noise_floor", "calm_B_noise_floor_10",
                                        "unresolved_noise_floor_10"], one)
    write(d / "family_II_by_model.csv", ["model", "pathways", "resolved", "calm_B"], two)
    write(d / "diagram_check_9730.csv", ["model", "family", "output", "input", "class_from_signs", "calm_B_no_noise_floor"],
          [(m, fam, r["out"], r["inp"], r["cls"], r["calm_B"]) for m, fam, r in ph.rows()])
    pe = load(RES / "e85_pe_results.json")["models"]
    write(d / "petab_models.csv", ["problem", "status", "simulator_check", "valid_samples", "pathways", "calm_B_best_fit",
                                   "robust_B", "robust_A_from_A", "robust_clear_B"],
          [(m["model"], m["status"], m["ref_status"], m.get("n_valid", ""), m.get("n_path", ""), m.get("n_B0", ""),
            (m.get("classes") or {}).get("B0", {}).get("robust_B", ""), (m.get("classes") or {}).get("A0", {}).get("robust_A", ""),
            m.get("n_robust_clear_B", "")) for m in pe])
    import re
    names = set()
    for n in DOCS["k"]:
        for x in re.findall(r"results/(e\d+[0-9a-zA-Z_]*\.json)", (ROOT / "docs" / f"{n}.md").read_text(encoding="utf-8")):
            p = RES / x
            if p.exists() and p.stat().st_size < 400_000:
                names.add(x)
    copy_json(sorted(names), d / "json")
    shutil.copy(ROOT / "docs" / "proofs_k" / "PROOFS.md", d / "PROOFS.md")


def main():
    for p in [a for a in sys.argv[1:] if not a.startswith("--")]:
        base = OUT / f"paper_{p.upper()}"
        print(base.name, flush=True)
        (base / "rules").mkdir(parents=True, exist_ok=True)
        if "--text-only" not in sys.argv:
            globals()[f"build_{p}"](base / "data")
        shutil.copy(ROOT / f"paper_{p}" / "main.pdf", base / f"paper_{p.upper()}.pdf")
        for n in DOCS[p]:
            shutil.copy(ROOT / "docs" / f"{n}.md", base / "rules" / f"{n}.md")
        for x in (f"README_{p.upper()}.md", f"check_{p}.py"):
            if (TEXT / x).exists():
                shutil.copy(TEXT / x, base / ("README.md" if x.startswith("README") else "check_numbers.py"))


def zips():
    big = OUT / "extra" / "paper_J_networks_all_500000.csv"
    if big.exists():
        with open(big, "rb") as a, gzip.open(f"{big}.gz", "wb") as b:
            shutil.copyfileobj(a, b)
        big.unlink()
    shutil.copy(TEXT / "PROMPT.md", OUT / "PROMPT.md")
    for base in sorted(OUT.glob("paper_?")):
        z = OUT / f"{base.name}_review.zip"
        with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as f:
            for x in sorted(base.rglob("*")):
                if x.is_file():
                    f.write(x, x.relative_to(OUT))
        print(z.name, round(z.stat().st_size / 1e6, 2), "MB")


def rule_dates():
    rows = []
    for p, names in DOCS.items():
        for n in names:
            log = subprocess.run(["git", "log", "--reverse", "--format=%h\t%ad\t%s", "--date=iso", "--", f"docs/{n}.md"],
                                 cwd=ROOT, capture_output=True, text=True, encoding="utf-8", check=True).stdout
            rows += [(p.upper(), f"{n}.md", *x.split("\t", 2)) for x in log.splitlines()]
    return rows


def md_table(head, rows):
    r4 = lambda x: f"{x:.4g}" if isinstance(x, float) else str(x)
    return "\n".join(["| " + " | ".join(map(str, head)) + " |", "|" + "---|" * len(head),
                      *("| " + " | ".join(r4(x) for x in r) + " |" for r in rows)])


def csv_rows(path):
    num = lambda x: float(x) if "." in x or "e-" in x else x
    with open(path, encoding="utf-8") as f:
        r = list(csv.reader(f))
    return r[0], [[num(x) if x.replace(".", "").replace("e-", "").replace("-", "").isdigit() else x for x in y] for y in r[1:]]


def small_tables(p, d):
    """The small tables that a reader can check by hand: (title, head, rows)."""
    if p == "d":
        yield ("Forager: one row for each set (`forager_sets.csv`)", *csv_rows(d / "forager_sets.csv"))
        h, r = csv_rows(d / "forager_curves.csv")
        yield ("Forager: every fifth noise level at v = 20, R = 4, up to eta = 0.2", h[2:],
               [x[2:] for x in r if float(x[0]) == 20 and float(x[1]) == 4 and float(x[2]) < 0.2][::5])
        h, r = csv_rows(d / "kuramoto_means.csv")
        m = {(x[0], x[1], float(x[2]), float(x[3])): float(x[4]) for x in r}
        rows = []
        for gr in ("fc", "poisson", "sf"):
            none = {k[2]: v for k, v in m.items() if k[0] == gr and k[1] == "no_agent"}
            rows += [(gr, k, none[k], m[gr, "agent", k, 0.0], m[gr, "agent", k, 1.0]) for k in sorted(none)]
        yield ("Kuramoto: mean r for each coupling", ["graph", "coupling", "no agent", "agent, eta = 0", "agent, eta = 1"], rows)
    if p == "e":
        yield ("Parameters (`table_s1.csv`)", *csv_rows(d / "table_s1.csv"))
        yield ("Prices (`price_ratios.csv`)", *csv_rows(d / "price_ratios.csv"))
        yield ("Receptor check (`receptor_check.csv`)", *csv_rows(d / "receptor_check.csv"))
    if p == "f":
        c = load(RES / "e28_f_cld_map.json")["choices"]
        yield ("The 240 choices: stratified AUC with its 95 % interval, and the verdict", ["choice", "AUC", "low", "high", "verdict"],
               [(k.replace("|", "_"), v["auc"], v["lo"], v["hi"], v["verdict"]) for k, v in choice_items(c)])
        h, r = csv_rows(d / "filled_cells_840.csv")
        rows = []
        for s in sorted({x[0] for x in r}):
            for kind in ("rock", "oscillator"):
                q = [x for x in r if x[0] == s and x[2] == kind]
                med = lambda i: float(sorted(float(x[i]) for x in q)[len(q) // 2])
                rows.append((s, kind, len(q), med(4), med(5)))
        yield ("Filled cells and bias by draw (upper median)", ["draw", "kind", "units", "filled cells", "bias (bits)"], rows)
    if p == "j":
        yield ("Networks by size (`networks_counts_by_n_m.csv`)", *csv_rows(d / "networks_counts_by_n_m.csv"))
    if p == "k":
        h, r = csv_rows(d / "family_I_pathways.csv")
        a = defaultdict(lambda: [0, 0, 0])
        for x in r:
            res = x[5] == "0"
            a[x[0]][0] += 1
            a[x[0]][1] += res
            a[x[0]][2] += res and x[4] == "1"
        yield ("Family I by model: the sums of the columns give the headline", ["model", "pathways", "resolved", "calm B"],
               [(k, *v) for k, v in sorted(a.items())])
        yield ("PEtab problems (`petab_models.csv`)", *csv_rows(d / "petab_models.csv"))


def choice_items(c):
    return sorted(c.items()) if isinstance(c, dict) else [(x["choice"], x) for x in c]


def verdicts(o, path=""):
    """All entries named verdict or verdicts, with their place in the file."""
    if isinstance(o, dict):
        for k, v in o.items():
            if k.startswith("verdict") and not (isinstance(v, dict) and len(v) > 40):
                yield path + k, v
            else:
                yield from verdicts(v, f"{path}{k}.")


def build_chat():
    """Two files for each paper: the PDF and one text file. For a reviewer in a chat with no code and no repository."""
    dst = OUT / "chat"
    dst.mkdir(exist_ok=True)
    dates = rule_dates()
    for p in "defjk":
        P, base = p.upper(), OUT / f"paper_{p.upper()}"
        run = subprocess.run([sys.executable, "-I", "check_numbers.py"], cwd=base, capture_output=True, text=True, check=True)
        t = [(TEXT / "CONTEXT_HEAD.md").read_text(encoding="utf-8").replace("PAPER_X", f"Paper {P}").replace("paper_X", f"paper_{P}")]
        t.append("# Part 1. Small data tables\n")
        for title, head, rows in small_tables(p, base / "data"):
            t.append(f"**{title}**\n\n{md_table(head, rows)}\n")
        t.append("# Part 2. Main numbers from the full data\n\nThe author ran this script on the full tables"
                 + (" (for the networks: a random sample of 100 000)" if p == "j" else "")
                 + f". The output comes first, then the code.\n\n```\n{run.stdout.strip()}\n```\n")
        t.append("```python\n" + (base / "check_numbers.py").read_text(encoding="utf-8").strip() + "\n```\n")
        t.append("# Part 3. Stored verdicts of the rules\n")
        for f in sorted((base / "data" / "json").glob("*.json")):
            v = list(verdicts(load(f)))
            if v:
                t.append(f"- `{f.name}`: " + "; ".join(f"{a} = `{json.dumps(b, ensure_ascii=False)}`" for a, b in v))
        t.append("\n# Part 4. Dates of the rule files\n")
        t.append(md_table(["file", "commit", "date", "subject"], [x[1:] for x in dates if x[0] == P]) + "\n")
        t.append("# Part 5. The rule files\n")
        for n in DOCS[p]:
            t.append(f"---\n\n**Start of the file `{n}.md`**\n\n" + (base / "rules" / f"{n}.md").read_text(encoding="utf-8")
                     + f"\n\n**End of the file `{n}.md`**\n")
        if (base / "data" / "PROOFS.md").exists():
            t.append("# Part 6. The proofs, long form\n\n" + (base / "data" / "PROOFS.md").read_text(encoding="utf-8"))
        (dst / f"paper_{P}_context.md").write_text("\n".join(t), encoding="utf-8", newline="\n")
        shutil.copy(base / f"paper_{P}.pdf", dst / f"paper_{P}.pdf")
        print(f"  chat/paper_{P}_context.md {(dst / f'paper_{P}_context.md').stat().st_size / 1000:.0f} kB", flush=True)
    shutil.copy(TEXT / "PROMPT_ALL.md", dst / "PROMPT.md")


def pack_all():
    """One zip. For paper J the full table of the networks replaces the sample."""
    top, z = "beiro_review_pack", OUT / "beiro_review_pack.zip"
    dates = OUT / "extra" / "RULE_DATES.csv"
    write(dates, ["paper", "rule_file", "commit", "date", "subject"], rule_dates())
    full = OUT / "extra" / "networks_all_500000.csv"
    if not full.exists():
        with gzip.open(OUT / "extra" / "paper_J_networks_all_500000.csv.gz", "rt", newline="") as a, \
                open(full, "w", newline="") as b:
            r, w = csv.reader(a), csv.writer(b)
            w.writerow(next(r))
            for x in r:
                w.writerow([*x[:4], *(f"{float(c):.5g}" if c else "" for c in x[4:])])
    j = (TEXT / "README_J.md").read_text(encoding="utf-8")
    for a, b in ((J_ROW, J_ROW_ALL), (J_END, J_END_ALL)):
        assert j.count(a) == 1, a
        j = j.replace(a, b)
    with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as f:
        f.write(TEXT / "README_ALL.md", f"{top}/README.md")
        f.write(TEXT / "PROMPT_ALL.md", f"{top}/PROMPT.md")
        f.write(dates, f"{top}/full_data/RULE_DATES.csv")
        for x in sorted((OUT / "chat").glob("paper_*")):
            f.write(x, f"{top}/chat/{x.name}")
        for base in sorted(OUT.glob("paper_?")):
            for x in sorted(base.rglob("*")):
                name = f"{top}/full_data/{x.relative_to(OUT).as_posix()}"
                if x.name == "networks_sample_100000.csv":
                    f.write(full, name.replace(x.name, full.name))
                elif x == OUT / "paper_J" / "README.md":
                    f.writestr(name, j)
                elif x.is_file():
                    f.write(x, name)
    print(z.name, round(z.stat().st_size / 1e6, 2), "MB")


J_ROW = "| `data/networks_sample_100000.csv` | one chemical network, a random sample of the 500 000 networks of the simulation job |"
J_ROW_ALL = "| `data/networks_all_500000.csv` | one chemical network of the simulation job (499 999 with a steady state) |"
J_END = """The sample gives values close to those of the
paper, not the same values. The full table of 500 000 networks is a separate file (`paper_J_networks_all_500000.csv.gz`)."""
J_END_ALL = "The numbers in the table have five significant\ndigits."


if __name__ == "__main__":
    if sys.argv[1:] == ["zip"]:
        zips()
    elif sys.argv[1:] == ["chat"]:
        build_chat()
    elif sys.argv[1:] == ["all"]:
        pack_all()
    else:
        main()
