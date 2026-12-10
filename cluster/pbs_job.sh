#!/bin/bash
# The simplest PBS job for the jobs of niche K (docs/K.md). One job uses one full node of 72 cores.
#
# 1. Once, on the login node, in the folder of the zip:   bash cluster/run_linux.sh --setup
#    (it installs Python packages, downloads the BioModels data, checks its SHA-256 and runs a short test)
# 2. From the same folder:   qsub -v PART=1/1 cluster/pbs_job.sh
# 3. When the job is finished (qstat shows none), on the login node:   .venv/bin/python cluster/run_cluster.py --pack
#
# If a job stops (for example at the walltime), send the same qsub line again. The runner skips the finished tasks.
# With Torque in place of PBS Pro, change the select line to:   -l nodes=1:ppn=72
#PBS -N niche_k
#PBS -l select=1:ncpus=72
#PBS -l walltime=04:00:00
#PBS -j oe

set -e
: "${PART:?give the slice, for example: qsub -v PART=1/1 cluster/pbs_job.sh}"
cd "$PBS_O_WORKDIR"
# If the cluster gives Python as a module, load the same module here as on the login node, for example:
# module load python
. .venv/bin/activate
python cluster/run_cluster.py --part "$PART" --workers "${NCPUS:-${PBS_NUM_PPN:-72}}"
