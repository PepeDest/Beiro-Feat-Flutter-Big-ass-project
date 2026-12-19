"""S4: download the session files of DANDI 000563 (Allen OpenScope "Barcoding").

Each session has one "_ogen.nwb" file with the units (spike times) and the stimulus
tables, plus one "_probe-N_ecephys.nwb" file per probe with the LFP. S4 needs only
spike times and stimulus times, so this script downloads only the 14 "_ogen.nwb"
files (about 38 GiB of the 186 GiB). It checks the SHA-256 of each file against the
DANDI metadata and writes data_s4/SHA256SUMS.txt.

Run with the standard library only:  python -I experiments/e82_s4_download.py DATA_DIR
"""
import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

API = "https://api.dandiarchive.org/api"
DANDISET = "000563"
VERSION = "0.250311.2145"
CHUNK = 8 * 2**20


def get_json(url):
    with urllib.request.urlopen(url, timeout=60) as r:
        return json.load(r)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(CHUNK)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def download(url, dest, size):
    """Download with resume: a partial file continues with an HTTP Range request."""
    part = dest.with_suffix(dest.suffix + ".part")
    have = part.stat().st_size if part.exists() else 0
    tries = 0
    while have < size:
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"})
        try:
            with urllib.request.urlopen(req, timeout=120) as r, open(part, "ab") as f:
                t0, got = time.time(), 0
                while True:
                    b = r.read(CHUNK)
                    if not b:
                        break
                    f.write(b)
                    got += len(b)
                    if got % (512 * 2**20) < CHUNK:
                        mb_s = got / 2**20 / max(time.time() - t0, 1e-6)
                        print(f"  {dest.name}: {(have + got) / 2**30:.2f}/{size / 2**30:.2f} GiB, "
                              f"{mb_s:.1f} MiB/s", flush=True)
        except Exception as e:  # network error: wait and resume
            tries += 1
            print(f"  error ({e}), retry {tries}", flush=True)
            if tries > 20:
                raise
            time.sleep(min(60, 5 * tries))
        have = part.stat().st_size if part.exists() else 0
    part.replace(dest)


def main(data_dir):
    raw = Path(data_dir) / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    assets = get_json(f"{API}/dandisets/{DANDISET}/versions/{VERSION}/assets/?page_size=200")["results"]
    ogen = sorted((a for a in assets if a["path"].endswith("_ogen.nwb")), key=lambda a: a["size"])
    print(f"{len(ogen)} session files, {sum(a['size'] for a in ogen) / 2**30:.1f} GiB", flush=True)
    sums = Path(data_dir) / "SHA256SUMS.txt"
    done = {}
    if sums.exists():
        for line in sums.read_text().splitlines():
            h, p = line.split(None, 1)
            done[p.strip()] = h
    for a in ogen:
        meta = get_json(f"{API}/dandisets/{DANDISET}/versions/{VERSION}/assets/{a['asset_id']}/")
        want = meta["digest"]["dandi:sha2-256"]
        dest = raw / Path(a["path"]).name
        rel = f"raw/{dest.name}"
        if done.get(rel) == want and dest.exists() and dest.stat().st_size == a["size"]:
            print(f"skip {dest.name} (checked before)", flush=True)
            continue
        if not dest.exists():
            print(f"get {a['path']} ({a['size'] / 2**30:.2f} GiB)", flush=True)
            download(f"{API}/assets/{a['asset_id']}/download/", dest, a["size"])
        got = sha256(dest)
        if got != want:
            print(f"SHA-256 MISMATCH {dest.name}: {got} != {want}", flush=True)
            dest.rename(dest.with_suffix(".bad"))
            continue
        done[rel] = want
        sums.write_text("".join(f"{h}  {p}\n" for p, h in sorted(done.items())))
        print(f"ok {dest.name} sha256 {want[:12]}", flush=True)
    print(f"finished: {len(done)}/{len(ogen)} files checked", flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data_s4")
