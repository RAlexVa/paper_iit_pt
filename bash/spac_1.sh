#!/bin/bash
#SBATCH --job-name=spaced_500
#SBATCH --output=output_%a_%A.log
#SBATCH --error=error_%a_%A.log
#SBATCH --time=100:00:00
#SBATCH --mem=5GB
#SBATCH --cpus-per-task=40
#SBATCH --mail-user=alexander.valencia@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL

#SBATCH --array=51-70

module load r/4.5.0

FIXED_INPUT=1066

Rscript --vanilla codes/highd_seeded.R $FIXED_INPUT $SLURM_ARRAY_TASK_ID

