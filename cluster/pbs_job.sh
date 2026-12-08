#!/bin/bash
# The simplest PBS job for the jobs of niche J. One job uses one full node of 72 cores.
#
# 1. Once, on the login node, in the folder of the zip:   bash cluster/run_linux.sh --setup
# 2. From the same folder, send 8 jobs, one for each slice. Each job takes one full node:
#      qsub -v PART=1/8 cluster/pbs_job.sh
#      qsub -v PART=2/8 cluster/pbs_job.sh
#      qsub -v PART=3/8 cluster/pbs_job.sh
#      qsub -v PART=4/8 cluster/pbs_job.sh
#      qsub -v PART=5/8 cluster/pbs_job.sh
#      qsub -v PART=6/8 cluster/pbs_job.sh
#      qsub -v PART=7/8 cluster/pbs_job.sh
#      qsub -v PART=8/8 cluster/pbs_job.sh
#    If fewer than 8 nodes are free, PBS starts the other jobs when a node becomes free.
# 3. When all 8 jobs are finished (qstat shows none), on the login node:   .venv/bin/python cluster/run_cluster.py --pack
#
# If a job stops (for example at the walltime), send the same qsub line again. The runner skips the finished tasks.
# With Torque in place of PBS Pro, change the select line to:   -l nodes=1:ppn=72
#PBS -N niche_j
#PBS -l select=1:ncpus=72
#PBS -l walltime=24:00:00
#PBS -j oe

set -e
: "${PART:?give the slice, for example: qsub -v PART=1/8 cluster/pbs_job.sh}"
cd "$PBS_O_WORKDIR"
# If the cluster gives Python as a module, load the same module here as on the login node, for example:
# module load python
. .venv/bin/activate
python cluster/run_cluster.py --part "$PART" --workers "${NCPUS:-${PBS_NUM_PPN:-72}}"
