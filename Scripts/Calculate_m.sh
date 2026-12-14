#!/usr/bin/bash
#PBS -l select=1:ncpus=1:mem=16gb
#PBS -J 1-100%100

# move to your working directory
cd /your/directory/here

# conda hook and activate, your conda is likely named something else!
eval "$(conda shell.bash hook)"
conda activate mac_call
set -euo pipefail

# set your input file name
IN=treemix_in.gz
[[ -s $IN ]] || { echo "missing $IN"; exit 1; }

# Array index 1-100 -> m = 1-10, 10 replicates each, unique seed per job
TASK=${PBS_ARRAY_INDEX:-1}
M=$(( (TASK - 1) / 10 + 1 ))
S=$TASK

mkdir -p runs
O=runs/m${M}_r${S}
[[ -s $O.llik ]] && { echo "m=$M seed=$S already done"; exit 0; }

echo "m=$M seed=$S start $(date)"
treemix -i $IN -o $O -root MAC -k 100 -m $M -seed $S > $O.log 2>&1
tail -n 2 $O.llik
echo "done $(date)"
