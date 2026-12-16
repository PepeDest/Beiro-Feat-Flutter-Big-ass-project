#!/usr/bin/env bash
# J13 on a Linux machine (J8 ran on the home PC). Usage, from the folder of the zip:
#   bash cluster/run_linux_j.sh --setup          (on the login node of a PBS cluster: Python and a short test)
#   nohup bash cluster/run_linux_j.sh > run.log 2>&1 &     (on one Linux PC: everything)
set -e
cd "$(dirname "$0")/.."
if [ ! -d .venv ]; then
  python3 -m venv .venv
fi
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r cluster/requirements.txt
sha256sum -c cluster/data/j4c_genomes.sha256
if [ "$1" = "--setup" ]; then
  python cluster/run_cluster.py --jobs j13a,j13b --out cluster_out_j13 --smoke --workers 2
  exit 0
fi
python cluster/run_cluster.py --jobs j13a,j13b --out cluster_out_j13 --smoke
python cluster/run_cluster.py --jobs j13a,j13b --out cluster_out_j13 "$@"
python cluster/run_cluster.py --out cluster_out_j13 --pack
