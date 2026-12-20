"""Build the zip for the cluster machines: python cluster/make_bundle.py (from the repository root).

The zip holds the runner, the jobs of niche K (K1, K5), the scripts of niche J that K5 needs, the package semcontrols
(used_flow) and the library vlife. The BioModels data is not in the zip: cluster/fetch_biomodels.py downloads it and
checks its SHA-256."""
import hashlib, pathlib, time, zipfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
_rel = lambda p: str(p.relative_to(ROOT)).replace("\\", "/")
FILES = (["cluster/run_cluster.py", "cluster/requirements.txt", "cluster/run_linux.sh", "cluster/pbs_job.sh",
          "cluster/run_windows.bat", "cluster/LEGGIMI.md", "cluster/README.md", "cluster/fetch_biomodels.py",
          "cluster/make_biomodels_manifest.py", "cluster/data/biomodels_curated_manifest.tsv",
          "cluster/data/biomodels_curated_manifest_excluded.tsv",
          "experiments/e41_k5_criterion.py", "experiments/e42_k1_biomodels.py", "experiments/e43_k1_noise_floor.py",
          "experiments/e31_h_energy.py", "experiments/e35_j3_crn.py", "experiments/common.py",
          "docs/K.md", "docs/ROADMAP_K.md", "docs/E2.md", "docs/J.md"]
         + sorted(_rel(p) for p in (ROOT / "src" / "vlife").glob("*.py"))
         + sorted(_rel(p) for p in (ROOT / "semcontrols" / "src" / "semcontrols").rglob("*")
                  if p.is_file() and p.suffix in (".py", ".json")))


# J8 and J13 (docs/J8.md, docs/J13.md): python cluster/make_bundle.py --j
FILES_J = (["cluster/run_cluster.py", "cluster/requirements.txt", "cluster/run_linux_j.sh", "cluster/pbs_job_j.sh",
            "cluster/LEGGIMI_J.md", "cluster/data/j4c_genomes.json", "cluster/data/j4c_genomes.sha256",
            "experiments/e35_j3_crn.py", "experiments/e36_j4_evolve.py", "experiments/e37_j4c_chem.py",
            "experiments/e38_j_posthoc.py", "experiments/e73_j8_cond.py", "experiments/e74_j13_chem.py",
            "experiments/common.py", "docs/J.md", "docs/J8.md", "docs/J13.md"]
           + sorted(_rel(p) for p in (ROOT / "src" / "vlife").glob("*.py"))
           + sorted(_rel(p) for p in (ROOT / "semcontrols" / "src" / "semcontrols").rglob("*")
                    if p.is_file() and p.suffix in (".py", ".json")))


# SG stage 2 (docs/SG.md): python cluster/make_bundle.py --sg   (after: experiments/e84_sg_wiring.py --make-stage2)
def files_sg():
    import json
    tasks = json.loads((ROOT / "cluster/data/sg_stage2_tasks.json").read_text())
    mats = [f"cluster_out_k/sg/mats/{m}.npz" for m in sorted({t["id"] for t in tasks})]
    data = ["cluster/data/sg_stage2_tasks.json"] + mats
    sums = [f"{hashlib.sha256((ROOT / f).read_bytes()).hexdigest()}  {f}" for f in data]
    (ROOT / "cluster/data/sg_stage2.sha256").write_text("\n".join(sums) + "\n", newline="\n")
    return (["cluster/run_cluster.py", "cluster/requirements_sg.txt", "cluster/run_linux_sg.sh", "cluster/pbs_job_sg.sh",
             "cluster/LEGGIMI_SG.md", "cluster/data/sg_stage2.sha256", "experiments/e84_sg_wiring.py", "docs/SG.md"]
            + data)


def main():
    import sys
    j = "--j" in sys.argv
    sg = "--sg" in sys.argv
    files = files_sg() if sg else FILES_J if j else FILES
    name = f"cluster_bundle_{'sg_' if sg else 'j_' if j else ''}{time.strftime('%Y%m%d')}"
    z = ROOT / f"{name}.zip"
    sums = []
    with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in files:
            data = (ROOT / f).read_bytes()
            if f.endswith(".sh"):
                data = data.replace(b"\r\n", b"\n")          # bash needs LF line ends
            sums.append(f"{hashlib.sha256(data).hexdigest()}  {f}")
            info = zipfile.ZipInfo(f"{name}/{f}", date_time=time.localtime()[:6])
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = (0o755 if f.endswith(".sh") else 0o644) << 16
            zf.writestr(info, data)
        zf.writestr(f"{name}/SHA256SUMS.txt", "\n".join(sums) + "\n")
    h = hashlib.sha256(z.read_bytes()).hexdigest()
    print(f"wrote {z} ({z.stat().st_size / 1e6:.2f} MB), {len(files)} files, sha256 {h}")


if __name__ == "__main__":
    main()
