#!/bin/bash

#SBATCH	-p research
#SBATCH --time=10:00:00
#SBATCH --mem=240G
#SBATCH --chdir=/nfs/research/saezrodriguez/jlinares/tests/lemur_ccc/

module load r/4.4.0
Rscript src/lemur.R