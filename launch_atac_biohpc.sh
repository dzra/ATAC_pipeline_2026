#!/bin/bash
#SBATCH --job-name=atac
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=1-00:00:00
#SBATCH --output=atac.%j.out
#SBATCH --error=atac.%j.err

# Submit from the pipeline directory, or export ATAC_DIR before submission.
pipeline=${ATAC_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}
bash "$pipeline/atac_seq.sh" "$@"
