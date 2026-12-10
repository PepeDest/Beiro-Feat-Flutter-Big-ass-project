"""Download the data of step K1 (docs/K.md) and check it. Stops with an error if the size or the SHA-256 differ.

    python cluster/fetch_biomodels.py                 # download from EBI (184 MB), check, extract
    python cluster/fetch_biomodels.py --file PATH     # use a copy that you already have, check, extract

The models go to cluster/data/biomodels_r31/curated/ (640 files BIOMD*.xml). Only these files are extracted, each
with its base name, so no file can land outside that folder.
"""
import argparse, hashlib, pathlib, re, sys, tarfile, urllib.request

URL = ("https://ftp.ebi.ac.uk/pub/databases/biomodels/releases/2017-06-26/"
       "BioModels_Database-r31_pub-sbml_files.tar.bz2")
SIZE = 192_581_610
SHA256 = "b6fba03e9441157196cf566b493b64f3e2d08a07294786c672c9518a4c110532"
N_CURATED = 640
HERE = pathlib.Path(__file__).resolve().parent
DEST = HERE / "data" / "biomodels_r31"
PATTERN = re.compile(r"^BioModels_Database-r31_pub-sbml_files/curated/(BIOMD\d{10}\.xml)$")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", help="a copy of the archive that you already have")
    a = ap.parse_args()
    DEST.mkdir(parents=True, exist_ok=True)
    arc = pathlib.Path(a.file) if a.file else DEST / pathlib.Path(URL).name
    if not arc.exists():
        print(f"download {URL}")
        urllib.request.urlretrieve(URL, arc)
    size, digest = arc.stat().st_size, sha256(arc)
    print(f"size {size} (expected {SIZE}), sha256 {digest}")
    if size != SIZE or digest != SHA256:
        sys.exit(f"ERROR: the file {arc} is not the expected file. Expected sha256 {SHA256}. Delete it and try again.")
    print("checksum OK")
    out = DEST / "curated"
    out.mkdir(exist_ok=True)
    n = 0
    with tarfile.open(arc, "r:bz2") as t:
        for m in t:
            g = PATTERN.match(m.name)
            if g and m.isfile():
                (out / g.group(1)).write_bytes(t.extractfile(m).read())
                n += 1
    if n != N_CURATED:
        sys.exit(f"ERROR: {n} curated models extracted, expected {N_CURATED}")
    sums = sorted(f"{sha256(p)}  {p.name}" for p in out.glob("BIOMD*.xml"))
    (DEST / "curated_SHA256SUMS.txt").write_text("\n".join(sums) + "\n")
    print(f"extracted {n} models to {out}")


if __name__ == "__main__":
    main()
