#!/usr/bin/env bash
# SG stage 2 on a Linux machine (docs/SG.md, "Change of the run plan"). Usage, from the folder of the zip:
#   bash cluster/run_linux_sg.sh --setup          (on the login node of a PBS cluster: Python, checksums, a short test)
#   nohup bash cluster/run_linux_sg.sh > run.log 2>&1 &     (on one Linux PC: everything)
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   # one thread for each worker process
cd "$(dirname "$0")/.."
if [ ! -d .venv ]; then
  python3 -m venv .venv
fi
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r cluster/requirements_sg.txt
sha256sum -c cluster/data/sg_stage2.sha256
if [ "$1" = "--setup" ]; then
  python -c "
import sys, json; sys.path.insert(0, 'experiments'); import e84_sg_wiring as m
t = json.loads(m.TASKS2.read_text())[0]
m.SG2DIR = m.ROOT / 'cluster_out_k' / 'sg2_smoke'
r = m.model_task((t['id'], t['fam'], [tuple(p) for p in t['pairs'][:1]], 1.0, 'smoke'))
print('smoke test:', r['status'], r.get('rows'))"
  exit 0
fi
python experiments/e84_sg_wiring.py --stage2 --part 1/1 --workers "$(nproc)"
python cluster/run_cluster.py --out cluster_out_k/sg2 --pack
