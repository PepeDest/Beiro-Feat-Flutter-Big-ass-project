"""Download the data of step K1 (docs/K.md) and check it. Stops with an error if a check fails.

    python cluster/fetch_biomodels.py

1. It checks the SHA-256 of the list cluster/data/biomodels_curated_manifest.tsv (the value is in docs/K.md too).
2. For each line of the list, it downloads one fixed version of one model from biomodels.org:
   https://biomodels.org/model/download/<id>.<version>?filename=<file>
3. It checks the size and the SHA-256 of each file against the list. The SHA-256 values of the list come from
   BioModels (the field sha256sum of the API).

The models go to cluster/data/biomodels_curated/<id>.xml. A file that is already there with the right SHA-256 is not
downloaded again, so you can start the script again after a stop.
"""
import hashlib, pathlib, sys, time, urllib.parse, urllib.request

API = "https://biomodels.org"
HERE = pathlib.Path(__file__).resolve().parent
MANIFEST = HERE / "data" / "biomodels_curated_manifest.tsv"
MANIFEST_SHA256 = "46b52036c6b8765abfbca6c2fe1c0f68cc28c1fcc9c1dfbada6097959d102a22"
DEST = HERE / "data" / "biomodels_curated"
PAUSE = 0.2


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def download(url, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "variational-life-k1/1.0"})
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(5 * (k + 1))


def main():
    raw = MANIFEST.read_bytes()
    h = sha256_bytes(raw)
    if h != MANIFEST_SHA256:
        sys.exit(f"ERROR: the list {MANIFEST.name} has sha256 {h}, expected {MANIFEST_SHA256}. Use the list of the zip.")
    print(f"list OK ({MANIFEST.name}, sha256 {h})")
    rows = [line.split("\t") for line in raw.decode("utf-8").splitlines()[1:] if line.strip()]
    DEST.mkdir(parents=True, exist_ok=True)
    bad, n_new = [], 0
    for j, (mid, ver, fname, size, sha) in enumerate(rows):
        out = DEST / f"{mid}.xml"
        if out.exists() and sha256_bytes(out.read_bytes()) == sha:
            continue
        url = f"{API}/model/download/{mid}.{ver}?filename={urllib.parse.quote(fname)}"
        try:
            data = download(url)
        except Exception as e:
            bad.append(f"{mid}: download failed ({e})")
            continue
        if len(data) != int(size) or sha256_bytes(data) != sha:
            bad.append(f"{mid}: size {len(data)} (expected {size}), sha256 {sha256_bytes(data)} (expected {sha})")
            continue
        tmp = out.with_suffix(".tmp")
        tmp.write_bytes(data)
        tmp.replace(out)
        n_new += 1
        if n_new % 100 == 0:
            print(f"{j + 1}/{len(rows)} checked", flush=True)
        time.sleep(PAUSE)
    if bad:
        print("\n".join(bad))
        sys.exit(f"ERROR: {len(bad)} of {len(rows)} models failed the check. Start the script again. "
                 "If the same models fail again, send this message.")
    print(f"checksum OK for all {len(rows)} models in {DEST}")


if __name__ == "__main__":
    main()
