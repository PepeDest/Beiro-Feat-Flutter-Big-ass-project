#!/usr/bin/env bash
# Start the long jobs of niche K on a Linux machine. Usage, from the folder of the zip:
#   nohup bash cluster/run_linux.sh > run.log 2>&1 &
# For two machines: bash cluster/run_linux.sh --part 1/2 on the first, --part 2/2 on the second.
# On a PBS cluster: bash cluster/run_linux.sh --setup on the login node, then qsub (see cluster/pbs_job.sh).
set -e
cd "$(dirname "$0")/.."
if [ ! -d .venv ]; then
  python3 -m venv .venv
fi
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r cluster/requirements.txt
python cluster/fetch_biomodels.py                        # niche K: the data, with the SHA-256 check
if [ "$1" = "--setup" ]; then
  python cluster/run_cluster.py --smoke --workers 2       # a short test with 2 cores only: a login node is shared
  exit 0
fi
python cluster/run_cluster.py --smoke
python cluster/run_cluster.py "$@"
python cluster/run_cluster.py --pack
