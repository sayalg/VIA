#!/usr/bin/bash
#PBS -l select=1:ncpus=1:mem=16gb
#PBS -J 1-1100%200

# move to working directory
cd /your/directory/here

# conda hook and activate, your conda is likely called something else!
eval "$(conda shell.bash hook)"
conda activate mac_call
set -euo pipefail

# set the input file
IN=treemix_in_somalia.gz
M=${M:?"set M when submitting, e.g. qsub -v M=2 TreeMix_bs.sh"}
B=${PBS_ARRAY_INDEX:-1}

mkdir -p boot_m$M
[[ -s boot_m$M/b$B.treeout.gz ]] && exit 0
treemix -i $IN -o boot_m$M/b$B -root MAC -bootstrap -k 100 -m $M -seed $B > boot_m$M/b$B.log 2>&1
