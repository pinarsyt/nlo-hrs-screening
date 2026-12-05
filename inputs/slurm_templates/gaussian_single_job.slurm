#!/bin/bash
#SBATCH --job-name=nlo_g16
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=%x-%j.out

set -euo pipefail

# Adapt this line to the local cluster environment.
module load gaussian/g16

INPUT=${1:?Usage: sbatch gaussian_single_job.slurm path/to/input.gjf}
BASENAME=$(basename "$INPUT" .gjf)
g16 < "$INPUT" > "${BASENAME}.log"
