#!/bin/bash
#SBATCH --job-name=default
#SBATCH --output=output_%a_%A.log
#SBATCH --error=error_%a_%A.log
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=10
#SBATCH --cpus-per-task=19
#SBATCH --array=1-10
#SBATCH --mail-user=alexander.valencia@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL

module load r/4.5.0

export FIXED_INPUT=1211
export TOTAL_SEEDS=100

# Avoid nested parallelism
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Run simulations concurrently
srun --cpu-bind=cores --kill-on-bad-exit=0 bash -c '

    SEED=$(( (SLURM_ARRAY_TASK_ID - 1) * SLURM_NTASKS + SLURM_PROCID + 1 ))

    if (( SEED <= TOTAL_SEEDS )); then

        Rscript --vanilla codes/highd_seeded.R.R "$FIXED_INPUT" "$SEED" \
            > "output_${SEED}_${SLURM_ARRAY_JOB_ID}.log" \
            2> "error_${SEED}_${SLURM_ARRAY_JOB_ID}.log"

    fi
'


