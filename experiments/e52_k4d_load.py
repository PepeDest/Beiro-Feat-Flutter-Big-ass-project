"""K4d (docs/K4d.md): read the MATLAB table of Exp_data_Ade.mat (Dryad doi:10.5061/dryad.8cz8w9h3d, CC0) without
MATLAB, and write the columns that K4d needs to data_open/k4d/k4d_table.npz (not in git).

The file holds one MATLAB `table` object (9180 rows, 80 variables). scipy reads it only as an opaque object. The data
are in the "function workspace" of the file: a second MAT stream with the object metadata. This script reads that
stream with the scipy MAT 5 reader, then takes the variable names (cell 29), the variable data (cell 24) and the
categorical codes and category names (cells 2 to 23). The layout of the cells was found by inspection of this file.

    python -I experiments/e52_k4d_load.py
"""
import hashlib, io, json, pathlib
import numpy as np
import scipy.io as sio
from scipy.io.matlab._mio5 import MatFile5Reader

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC = ROOT / "data_open" / "k4d" / "raw" / "Exp_data_Ade.mat"
OUT = ROOT / "data_open" / "k4d" / "k4d_table.npz"
SHA = "69bf49aafa8b77c6785cfd3d2350cbc3cf4ec895536d910fd66c76540287c75d"
# categorical variables: (name, cell with the category names, cell with the codes)
CATS = [("ExptName", 2, 3), ("DoseUnit", 4, 5), ("Dose", 6, 7), ("Ligand", 10, 11), ("Adaptor", 12, 13),
        ("Source", 14, 15), ("Type", 16, 17), ("Compartment", 18, 19), ("OscCat", 20, 21), ("osc_cat", 22, 23)]
KEEP = ["ExptID", "ID", "time_series", "XYPos", "CellID", "FrameIn", "FrameOut", "Parent", "Edge", "max_amplitude"]


def read_table(path):
    d = sio.loadmat(str(path))
    b = d["__function_workspace__"].tobytes()
    hdr = b"MATLAB 5.0 MAT-file".ljust(116, b" ") + b"\x00" * 8 + b"\x00\x01IM"
    r = MatFile5Reader(io.BytesIO(hdr + b[8:]), squeeze_me=False, struct_as_record=True, chars_as_strings=True)
    r.mat_stream.seek(128)
    r.initialize_read()
    h, _ = r.read_var_header()
    x = r.read_var_array(h, process=False)
    cells = x[0, 0]["MCOS"][0]["_ObjectMetadata"].ravel()
    names = [str(n.ravel()[0]) for n in cells[29].ravel()]
    data = dict(zip(names, cells[24].ravel()))
    out = {k: np.asarray(data[k], float) for k in KEEP}
    for name, ci, cc in CATS:
        cats = [str(e.ravel()[0]) for e in cells[ci].ravel()]
        codes = np.asarray(cells[cc], int).ravel()
        if len(codes) != out["ID"].shape[0]:
            raise SystemExit(f"{name}: {len(codes)} codes")
        out[name] = np.array([cats[c - 1] if c > 0 else "" for c in codes])
    return out


def main():
    h = hashlib.sha256(SRC.read_bytes()).hexdigest()
    if h != SHA:
        raise SystemExit(f"checksum: {h}")
    t = read_table(SRC)
    np.savez_compressed(OUT, **t)
    combos = {}
    for e, l, dz in zip(t["ExptName"], t["Ligand"], t["Dose"]):
        combos[f"{e} | {l} | {dz}"] = combos.get(f"{e} | {l} | {dz}", 0) + 1
    print(json.dumps(dict(rows=int(t["ID"].shape[0]), ts_shape=list(t["time_series"].shape), groups=combos), indent=1))


if __name__ == "__main__":
    main()
