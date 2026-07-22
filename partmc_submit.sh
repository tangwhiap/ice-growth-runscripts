#!/bin/bash
#SBATCH --job-name=Ice-droplet-competition
#SBATCH -n 15
#SBATCH --time=72:00:00
#SBATCH --mem-per-cpu=16g
#SBATCH --mail-type=FAIL
#SBATCH --mail-type=END
#SBATCH --mail-user=wenhant2@illinois.edu

./loop_drop_ice_run.sh "${SLURM_NTASKS:-1}"
