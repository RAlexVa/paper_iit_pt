#!/bin/bash
#SBATCH --job-name=lowdim
#SBATCH --output=output_%a_%A.log
#SBATCH --error=error_%a_%A.log
#SBATCH --time=3:00:00
#SBATCH --mem=6GB
#SBATCH --cpus-per-task=1
#SBATCH --mail-user=alexander.valencia@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL

#SBATCH --array=1-100

module load r/4.5.0

FIXED_INPUT=705

Rscript --vanilla codes/lowd_seeded.R $FIXED_INPUT $SLURM_ARRAY_TASK_ID

