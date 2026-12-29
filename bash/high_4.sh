#!/bin/bash
#SBATCH --job-name=default
#SBATCH --output=output_%j.log
#SBATCH --error=error_%j.log
#SBATCH --time=15:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=10
#SBATCH --cpus-per-task=19
#SBATCH --mail-user=alexander.valencia@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL

module load r/4.5.0

export FIXED_INPUT=1219
export FIRST_SEED=1

# Avoid nested parallelism
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Run 10 simulations concurrently
srun --ntasks=10 --cpus-per-task=19 --cpu-bind=cores --kill-on-bad-exit=0 bash -c '

    SEED=$(( FIRST_SEED + SLURM_PROCID ))

    Rscript --vanilla codes/cw.R "$FIXED_INPUT" "$SEED" \
        > "output_${SEED}_${SLURM_JOB_ID}.log" \
        2> "error_${SEED}_${SLURM_JOB_ID}.log"
'


