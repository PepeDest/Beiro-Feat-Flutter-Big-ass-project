#!/bin/bash
# The PBS job for J13 (docs/J13.md). J8 ran on the home PC. One job uses one full node of 72 cores.
#
# 1. Once, on the login node, in the folder of the zip:   bash cluster/run_linux_j.sh --setup
# 2. From the same folder, one job for each slice:        for k in 1 2 3 4 5 6 7 8; do qsub -v PART=$k/8 cluster/pbs_job_j.sh; done
# 3. When all jobs are finished (qstat shows none):       .venv/bin/python cluster/run_cluster.py --pack --out cluster_out_j13
#
# If a job stops (for example at the walltime), send the same qsub line again. The runner skips the finished tasks.
# With Torque in place of PBS Pro, change the select line to:   -l nodes=1:ppn=72
#PBS -N niche_j13
#PBS -l select=1:ncpus=72
#PBS -l walltime=04:00:00
#PBS -j oe

set -e
: "${PART:?give the slice, for example: qsub -v PART=1/8 cluster/pbs_job_j.sh}"
cd "$PBS_O_WORKDIR"
# module load python
. .venv/bin/activate
python cluster/run_cluster.py --jobs j13a,j13b --out cluster_out_j13 --part "$PART" --workers "${NCPUS:-${PBS_NUM_PPN:-72}}"
