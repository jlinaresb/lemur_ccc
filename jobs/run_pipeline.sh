#!/bin/bash
#SBATCH --partition=research
#SBATCH --time=24:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --chdir=/nfs/research/saezrodriguez/jlinares/tests/lemur_ccc/
#SBATCH --job-name=nf_lemur_ccc
#SBATCH --output=logs/nf_%j.out

set -euo pipefail

module load nextflow
module load singularityce || module load singularity

mkdir -p logs

H5AD="${1:-/nfs/research/saezrodriguez/jlinares/metaLupus/data/pp/natimm_pp.h5ad}"
OUTDIR="${2:-results}"

nextflow run main.nf \
    -profile slurm \
    --h5ad "${H5AD}" \
    --outdir "${OUTDIR}" \
    -resume
