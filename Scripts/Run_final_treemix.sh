#!/usr/bin/bash
#PBS -l select=1:ncpus=4:mem=16gb:host=n036
#
# Consensus tree from the bootstrap runs, then the final TreeMix run guided by it (-tf).
#
# Submit AFTER the array job and after you know the optimal m from OptM:
#   qsub -v M=1 -W depend=afterany:<array_job_id>[] final_tf.sh
# (keep the [] after the array job id; use afterok instead of afterany if you only want
#  it to run when every array task exited cleanly)

# move to working directory
cd /your/path/here

# hook and activate conda, your conda environment likely has another name!
eval "$(conda shell.bash hook)"
conda activate mac_call
export PATH="$PHYLIP_BIN:$PATH"
set -euo pipefail

# set input file name
IN=treemix.gz
M=${M:?set the optimal m, e.g. qsub -v M=1 final_tf.sh}
OUTDIR=consensus

[[ -s $IN ]] || { echo "missing $IN"; exit 1; }
ls boot/b*.treeout.gz > /dev/null 2>&1 || { echo "no boot/b*.treeout.gz files found"; exit 1; }

# PHYLIP consense program (bioconda: conda install -c bioconda phylip)
if command -v consense > /dev/null 2>&1; then
  CONSENSE=consense
elif command -v phylip > /dev/null 2>&1; then
  CONSENSE="phylip consense"
else
  echo "consense (PHYLIP) not found; check the phylip conda env"
  exit 1
fi

mkdir -p $OUTDIR
cd $OUTDIR
rm -f intree outfile outtree consense.screen pops.map bootstrap_trees.nwk consensus.tre consensus_clean.tre

# 1. Collect the bootstrap trees (line 1 of each treeout.gz) and shorten population names.
#    PHYLIP truncates names to 10 characters, which would break Afghanistan and SaudiArabia,
#    so names are swapped for short codes (P01, P02, ...) and restored after consense.
python3 - "../$IN" << 'EOF'
import glob, gzip, re, sys

with gzip.open(sys.argv[1], "rt") as f:
    pops = f.readline().split()
code = {p: f"P{i+1:02d}" for i, p in enumerate(pops)}
with open("pops.map", "w") as o:
    for p in pops:
        o.write(f"{code[p]}\t{p}\n")

pat = re.compile(r"(?<=[(,])(" + "|".join(re.escape(p) for p in sorted(pops, key=len, reverse=True)) + r")(?=:)")
n = 0
with open("intree", "w") as o:
    for fn in sorted(glob.glob("../boot/b*.treeout.gz")):
        with gzip.open(fn, "rt") as f:
            tree = f.readline().strip()
        if not tree.endswith(";"):
            tree += ";"
        o.write(pat.sub(lambda m: code[m.group(1)], tree) + "\n")
        n += 1
print(f"bootstrap trees collected: {n}")
EOF

# 2. Consensus tree (extended majority rule; R = treat trees as rooted, Y = accept)
printf 'R\nY\n' | $CONSENSE > consense.screen
[[ -s outtree ]] || { echo "consense did not write outtree, see consensus/consense.screen"; exit 1; }

# 3. Restore population names. In the consense output the bootstrap counts are written as
#    branch lengths, so they are turned into percent labels after the closing parenthesis
#    (consensus.tre, for plotting) and the guide tree for -tf has no labels and no lengths
#    (consensus_clean.tre), the same two formats as the earlier analysis.
python3 - << 'EOF'
import re
code = dict(line.rstrip("\n").split("\t") for line in open("pops.map"))
n = sum(1 for _ in open("intree"))
tree = "".join(open("outtree").read().split())
tree = re.sub(r"(?<=[(,])(P\d\d)(?=:)", lambda m: code[m.group(1)], tree)
lab = re.sub(r"\):([0-9.]+)", lambda m: ")" + str(round(100 * float(m.group(1)) / n)), tree)
lab = re.sub(r":[0-9.eE+-]+", "", lab)
open("consensus.tre", "w").write(lab + "\n")
clean = re.sub(r"\)[0-9]+", ")", lab)
open("consensus_clean.tre", "w").write(clean + "\n")
print(lab)
print(clean)
EOF

cd ..

# 4. Guide tree with REAL branch lengths: the first line of the best-likelihood unguided run
#    at this m (runs/m${M}_r*). No made-up values are used anywhere.
BEST=$(for f in runs/m${M}_r*.llik; do echo "$(tail -n 1 $f | awk '{print $NF}') ${f%.llik}"; done \
       | sort -g -r | head -n 1 | awk '{print $2}')
echo "best unguided run for m=$M: $BEST"
zcat ${BEST}.treeout.gz | sed -n '1p' > $OUTDIR/guide_tree.tre

# 5. Make sure the guide tree has the same branching pattern as the bootstrap consensus
python3 - $OUTDIR/consensus_clean.tre $OUTDIR/guide_tree.tre << 'EOF'
import re, sys

def clades(path):
    s = "".join(open(path).read().split()).rstrip(";")
    s = re.sub(r":[0-9.eE+-]+", "", s)
    stack, out = [[]], set()
    for t in re.findall(r"[(),]|[^(),]+", s):
        if t == "(":
            stack.append([])
        elif t == ")":
            tips = frozenset().union(*stack.pop())
            out.add(tips)
            stack[-1].append(tips)
        elif t != ",":
            stack[-1].append(frozenset([t]))
    return out

a, b = clades(sys.argv[1]), clades(sys.argv[2])
if a == b:
    print("topology check: guide tree matches the consensus tree")
else:
    print("topology check FAILED: guide tree differs from the consensus tree")
    for c in sorted(a - b, key=len): print("  only in consensus:", sorted(c))
    for c in sorted(b - a, key=len): print("  only in guide tree:", sorted(c))
    sys.exit(1)
EOF

# 6. Final TreeMix run guided by the tree, all data, optimal m
echo "final run m=$M start $(date)"
treemix -i $IN -o final_m${M} -root MAC -k 100 -m $M \
        -tf $OUTDIR/guide_tree.tre > final_m${M}.log 2>&1
tail -n 2 final_m${M}.llik
echo "done $(date)"
