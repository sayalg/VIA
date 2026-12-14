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
IN=treemix_in.gz
[[ -s $IN ]] || { echo "missing $IN"; exit 1; }

TASK=${PBS_ARRAY_INDEX:-1}
mkdir -p boot runs

if (( TASK <= 1000 )); then
  ############################
  # Bootstrap replicates (tasks 1-1000), m = 1
  ############################
  M=1
  B=$TASK
  [[ -s boot/b$B.treeout.gz ]] && { echo "bootstrap $B already done"; exit 0; }
  treemix -i $IN -o boot/b$B -root MAC -bootstrap -k 100 -m $M -seed $B > boot/b$B.log 2>&1
else
  ############################
  # Migration-edge runs (tasks 1001-1100) -> m = 1-10, 10 replicates each
  ############################
  T=$(( TASK - 1000 ))            # 1-100, same seeds as the original script
  M=$(( (T - 1) / 10 + 1 ))
  S=$T
  O=runs/m${M}_r${S}
  [[ -s $O.llik ]] && { echo "m=$M seed=$S already done"; exit 0; }

  echo "m=$M seed=$S start $(date)"
  treemix -i $IN -o $O -root MAC -k 100 -m $M -seed $S > $O.log 2>&1
  tail -n 2 $O.llik
  echo "done $(date)"
fi
