"""Build the zip for the cluster machines: python cluster/make_bundle.py (from the repository root).

The zip holds the runner, the jobs of niche J (J3, J4, J4c) and of niches D, F, G, the package semcontrols (used_flow) and
the library vlife."""
import hashlib, pathlib, time, zipfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
_rel = lambda p: str(p.relative_to(ROOT)).replace("\\", "/")
FILES = (["cluster/run_cluster.py", "cluster/requirements.txt", "cluster/run_linux.sh", "cluster/pbs_job.sh",
          "cluster/run_windows.bat", "cluster/LEGGIMI.md", "cluster/README.md", "cluster/data/f_units.json",
          "experiments/e27_d_rochester.py", "experiments/e28_f_cld_map.py", "experiments/e29_g_te_dt.py",
          "experiments/e35_j3_crn.py", "experiments/e36_j4_evolve.py", "experiments/e37_j4c_chem.py",
          "experiments/common.py",
          "docs/D.md", "docs/F.md", "docs/G.md", "docs/ROADMAP_DI.md", "docs/J.md", "docs/ROADMAP_J.md"]
         + sorted(_rel(p) for p in (ROOT / "src" / "vlife").glob("*.py"))
         + sorted(_rel(p) for p in (ROOT / "semcontrols" / "src" / "semcontrols").rglob("*")
                  if p.is_file() and p.suffix in (".py", ".json")))


def main():
    name = f"cluster_bundle_{time.strftime('%Y%m%d')}"
    z = ROOT / f"{name}.zip"
    sums = []
    with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in FILES:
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
    print(f"wrote {z} ({z.stat().st_size / 1e6:.2f} MB), {len(FILES)} files, sha256 {h}")


if __name__ == "__main__":
    main()
