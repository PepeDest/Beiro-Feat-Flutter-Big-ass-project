"""K1-p: run eQuilibrator with its data in data_open/equilibrator/ (not in git), not in the user cache folder.

Import this module before equilibrator_api. It runs only in the separate environment .venv_eq (Python 3.12).
"""
import pathlib

import pooch

DATA = pathlib.Path(__file__).resolve().parents[1] / "data_open" / "equilibrator"
DATA.mkdir(parents=True, exist_ok=True)
pooch.os_cache = lambda name: DATA
