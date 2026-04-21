#!/bin/bash
#SBATCH --partition=research
#SBATCH --time=4:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --chdir=/nfs/research/saezrodriguez/jlinares/tests/lemur_ccc/
#SBATCH --job-name=build_sif
#SBATCH --output=logs/build_%j.out

set -euo pipefail

module load singularityce || module load singularity

mkdir -p containers logs

# LEMUR (R) container
singularity build --fakeroot --force \
    containers/lemur.sif \
    containers/lemur.def

# CCC (Python) container
singularity build --fakeroot --force \
    containers/ccc.sif \
    containers/ccc.def

echo "Images built:"
ls -lh containers/*.sif
