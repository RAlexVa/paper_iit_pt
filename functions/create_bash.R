create_sh_files <- function(numbers,
                            prefix = "high",
                            hours=48,
                            cpus=20,
                            sim_ini=1,
                            sim_fin=100,
                            memory_gb=16,
                            output_dir = ".",
                            name_file="default",
                            name_code="highd_seeded.R") {
  # Ensure output directory exists
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  for (i in seq_along(numbers)) {
    filename <- file.path(output_dir, paste0(prefix, "_", i, ".sh"))
    
    content <- '#!/bin/bash
#SBATCH --job-name=NAMEFILE
#SBATCH --output=output_%a_%A.log
#SBATCH --error=error_%a_%A.log
#SBATCH --time=HOURS:00:00
#SBATCH --mem=MEMORYGB
#SBATCH --cpus-per-task=CPUS
#SBATCH --mail-user=alexander.valencia@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL

#SBATCH --array=SIMINI-SIMFIN

module load r/4.5.0

FIXED_INPUT=PLACEHOLDER

Rscript --vanilla codes/CODE_NAME $FIXED_INPUT $SLURM_ARRAY_TASK_ID
'
    # Replace the placeholder with the actual number
    content <- gsub("PLACEHOLDER", numbers[i], content)
    content <- gsub("HOURS", hours, content)
    content <- gsub("CPUS", cpus, content)
    content <- gsub("SIMINI", sim_ini, content)
    content <- gsub("SIMFIN", sim_fin, content)
    content <- gsub("NAMEFILE", name_file, content)
    content <- gsub("MEMORY", memory_gb, content)
    content <- gsub("CODE_NAME", name_code, content)
    # # Write the file with UNIX line endings
    # writeLines(content, filename, sep = "\n")
    # # Make the file executable (Unix/Linux systems)
    # Sys.chmod(filename, mode = "755")
    
    conx = file(filename, open="wb")
    write(content, conx)
    close(conx)
    
    
    cat("Created:", filename, "\n")
  }
}


create_sh_trillium_10nodes <- function(numbers,
                            prefix = "high",
                            hours=12,
                            output_dir = "bash",
                            name_file="default",
                            name_code="highd_seeded") {
  # Ensure output directory exists
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  for (i in seq_along(numbers)) {
    filename <- file.path(output_dir, paste0(prefix, "_", i, ".sh"))
    
    content <- r"(#!/bin/bash
#SBATCH --job-name=NAMEFILE
#SBATCH --output=output_%a_%A.log
#SBATCH --error=error_%a_%A.log
#SBATCH --time=HOURS:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=10
#SBATCH --cpus-per-task=19
#SBATCH --array=1-10
#SBATCH --mail-user=alexander.valencia@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL

module load r/4.5.0

export FIXED_INPUT=PLACEHOLDER
export TOTAL_SEEDS=100

# Avoid nested parallelism
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Run simulations concurrently
srun --cpu-bind=cores --kill-on-bad-exit=0 bash -c '

    SEED=$(( (SLURM_ARRAY_TASK_ID - 1) * SLURM_NTASKS + SLURM_PROCID + 1 ))

    if (( SEED <= TOTAL_SEEDS )); then

        Rscript --vanilla codes/CODE_NAME.R "$FIXED_INPUT" "$SEED" \
            > "output_${SEED}_${SLURM_ARRAY_JOB_ID}.log" \
            2> "error_${SEED}_${SLURM_ARRAY_JOB_ID}.log"

    fi
'

)"
    # Replace the placeholder with the actual number
    content <- gsub("PLACEHOLDER", numbers[i], content)
    content <- gsub("HOURS", hours, content)
    content <- gsub("NAMEFILE", name_file, content)
    content <- gsub("CODE_NAME", name_code, content)
    
    conx = file(filename, open="wb")
    write(content, conx)
    close(conx)
    
    
    cat("Created:", filename, "\n")
  }
}

create_sh_trillium_single_node <- function(numbers,
                               file_id=F,
                               prefix = "cw",
                               hours = 15,
                               minutes=30,
                               number_tasks=10,
                               number_cpus=19,
                               output_dir = "bash",
                               name_file = "default",
                               name_code = "cw",
                               first_seed = 1) {
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  id_files <- c()
  if(file_id){
    id_files <- numbers
  }else{
    id_files <- seq_along(numbers)
  }
  
  for (i in seq_along(numbers)) {
    
    filename <- file.path(output_dir, paste0(prefix, "_", id_files[i], ".sh"))
    
    content <- r"(#!/bin/bash
#SBATCH --job-name=NAMEFILE
#SBATCH --output=output_%j.log
#SBATCH --error=error_%j.log
#SBATCH --time=HOURS:MINUTES:00
#SBATCH --nodes=1
#SBATCH --ntasks=NUMBERTASKS
#SBATCH --cpus-per-task=NUMBERCPUS
#SBATCH --mail-user=alexander.valencia@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL

module load r/4.5.0

export FIXED_INPUT=PLACEHOLDER
export FIRST_SEED=SEEDPLACE

# Avoid nested parallelism
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Run NUMBERTASKS simulations concurrently
srun --ntasks=NUMBERTASKS --cpus-per-task=NUMBERCPUS --cpu-bind=cores --kill-on-bad-exit=0 bash -c '

    SEED=$(( FIRST_SEED + SLURM_PROCID ))

    Rscript --vanilla codes/CODE_NAME.R "$FIXED_INPUT" "$SEED" \
        > "output_${SEED}_${SLURM_JOB_ID}.log" \
        2> "error_${SEED}_${SLURM_JOB_ID}.log"
'

)"
    
    content <- gsub("PLACEHOLDER", numbers[i], content)
    content <- gsub("HOURS", hours, content)
    content <- gsub("NAMEFILE", name_file, content)
    content <- gsub("CODE_NAME", name_code, content)
    content <- gsub("SEEDPLACE", first_seed, content)
    content <- gsub("NUMBERTASKS", number_tasks, content)
    content <- gsub("NUMBERCPUS", number_cpus, content)
    content <- gsub("MINUTES", minutes, content)
    
    conx <- file(filename, open = "wb")
    write(content, conx)
    close(conx)
    
    cat("Created:", filename, "\n")
  }
}


numbers <- c(1216:1231)
create_sh_trillium_single_node(numbers,
                               file_id=F,
                               hours=7,
                               minutes=30,
                               number_tasks=12,
                               number_cpus=16)

numbers <- c(1235:1250)
create_sh_trillium_single_node(numbers, file_id=T,hours=12)

numbers <- c(1200:1216)
create_sh_trillium(numbers)




# Usage with your example vector
numbers <- c(700:703)
create_sh_files(numbers,
                prefix = "lowd",
                hours=3,
                cpus=1,
                sim_ini=1,
                sim_fin=100,
                memory_gb=6,
                output_dir = "bash",
                name_file="lowdim",
                name_code="lowd_seeded.R")

numbers <- c(1100:1103)
create_sh_files(numbers,
                prefix = "highd1",
                hours=10,
                cpus=20,
                sim_ini=1,
                sim_fin=100,
                memory_gb=6,
                output_dir = "bash",
                name_file="highdim_1k",
                name_code="highd_seeded.R")

numbers <- c(1104:1115)
create_sh_files(numbers,
                prefix = "highd",
                hours=8,
                cpus=20,
                sim_ini=1,
                sim_fin=100,
                memory_gb=6,
                output_dir = "bash",
                name_file="highdim",
                name_code="highd_seeded.R")


numbers <- c(704:705)
create_sh_files(numbers,
                prefix = "lowd2",
                hours=3,
                cpus=1,
                sim_ini=1,
                sim_fin=100,
                memory_gb=6,
                output_dir = "bash",
                name_file="lowdim",
                name_code="lowd_seeded.R")
