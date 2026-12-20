#!/bin/bash
# The PBS job for SG stage 2 (docs/SG.md). One job uses one full node of 72 cores.
#
# 1. Once, on the login node, in the folder of the zip:   bash cluster/run_linux_sg.sh --setup
# 2. From the same folder, one job for each slice:        for k in 1 2; do qsub -v PART=$k/2 cluster/pbs_job_sg.sh; done
# 3. When all jobs are finished (qstat shows none):       .venv/bin/python cluster/run_cluster.py --out cluster_out_k/sg2 --pack
#
# If a job stops (for example at the walltime), send the same qsub line again. The program skips the finished tasks.
# With Torque in place of PBS Pro, change the select line to:   -l nodes=1:ppn=72
#PBS -N sg_stage2
#PBS -l select=1:ncpus=72
#PBS -l walltime=04:00:00
#PBS -j oe

set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   # one thread for each worker process
: "${PART:?give the slice, for example: qsub -v PART=1/2 cluster/pbs_job_sg.sh}"
cd "$PBS_O_WORKDIR"
# module load python
. .venv/bin/activate
python experiments/e84_sg_wiring.py --stage2 --part "$PART" --workers "${NCPUS:-${PBS_NUM_PPN:-72}}"
