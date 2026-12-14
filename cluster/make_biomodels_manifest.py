"""Build the fixed list of the data of step K1 (docs/K.md): python cluster/make_biomodels_manifest.py

For each manually curated model of BioModels (biomodels.org), the list holds the model id, the newest version number,
the name of the main SBML file, its size and the SHA-256 that BioModels gives for it. A version of a BioModels entry
does not change, so the list fixes the data. cluster/fetch_biomodels.py downloads the files of the list and checks
each SHA-256.

This script runs once, before the rules are committed. It asks the API one model at a time, with a short pause.
With --set noncurated it writes the list of the non-curated models for step K1-x (docs/K1x.md).
"""
import json, pathlib, sys, time, urllib.parse, urllib.request

API = "https://biomodels.org"
QUERY = '*:* AND curationstatus:"Manually curated"'
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "data" / "biomodels_curated_manifest.tsv"
LOG = HERE / "data" / "biomodels_curated_manifest_excluded.tsv"
PAUSE = 0.2


def get_json(url, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "variational-life-k1/1.0",
                                                       "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(5 * (k + 1))


SETS = {"curated": ('*:* AND curationstatus:"Manually curated"', "biomodels_curated"),
        "noncurated": ('*:* AND curationstatus:"Non-curated"', "biomodels_noncurated")}


def curated_ids(query=QUERY):
    ids, off = [], 0
    while True:
        q = urllib.parse.quote(query)
        d = get_json(f"{API}/search?query={q}&numResults=100&offset={off}&format=json")
        ids += [m["id"] for m in d["models"]]
        off += 100
        if off >= d["matches"]:
            return sorted(set(ids)), d["matches"]


def main():
    global OUT, LOG
    which = sys.argv[sys.argv.index("--set") + 1] if "--set" in sys.argv else "curated"
    query, stem = SETS[which]
    OUT = HERE / "data" / f"{stem}_manifest.tsv"
    LOG = HERE / "data" / f"{stem}_manifest_excluded.tsv"
    ids, n = curated_ids(query)
    print(f"{len(ids)} {which} ids (the API says {n})")
    rows, excl = [], []
    for j, mid in enumerate(ids):
        d = get_json(f"{API}/{mid}?format=json")
        revs = d.get("history", {}).get("revisions", [])
        ver = max(int(r["version"]) for r in revs) if revs else None
        main_files = [f for f in d.get("files", {}).get("main", []) if f["name"].lower().endswith(".xml")]
        fmt = (d.get("format") or {}).get("name", "")
        if ver is None or len(main_files) != 1 or "SBML" not in fmt.upper():
            excl.append(f"{mid}\tversion={ver}\tmain_xml_files={len(main_files)}\tformat={fmt}")
        else:
            f = main_files[0]
            rows.append(f"{mid}\t{ver}\t{f['name']}\t{f['fileSize']}\t{f['sha256sum']}")
        if (j + 1) % 100 == 0:
            print(f"{j + 1}/{len(ids)}", flush=True)
        time.sleep(PAUSE)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("id\tversion\tfile\tsize\tsha256\n" + "\n".join(rows) + "\n", encoding="utf-8", newline="\n")
    LOG.write_text("\n".join(excl) + ("\n" if excl else ""), encoding="utf-8", newline="\n")
    print(f"wrote {OUT} with {len(rows)} models, {len(excl)} excluded (see {LOG.name})")


if __name__ == "__main__":
    sys.exit(main())
