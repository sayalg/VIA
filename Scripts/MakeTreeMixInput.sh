#!/usr/bin/bash
#PBS -l select=1:ncpus=4:mem=32gb

# move to your working directory
cd /your/directory/here

# conda hook and activate, your conda is likely called something else
eval "$(conda shell.bash hook)"
conda activate mac_call
set -euo pipefail

CHR=NC_050202.1     # chromosome 2 contig, might vary based on how you created your vcf

# double check that things are ready! 
[[ -s with_mac.vcf.gz ]] || { echo "with_mac.vcf.gz missing"; exit 1; }
mkdir -p treemix
cd treemix
[[ -s pops.clust ]] || { echo "pops.clust missing in treemix/"; exit 1; }

# remove stale outputs from earlier runs (pops.clust is kept)
rm -f chr2_q.vcf.gz* mac_sites.tsv chr2_filt.vcf.gz* prune.* pruned*

# plink -> treemix converter
cat > plink2treemix.py << 'EOF'
#!/usr/bin/env python3
import sys, gzip
from collections import OrderedDict
inp, out = sys.argv[1], sys.argv[2]
opener = gzip.open if inp.endswith(".gz") else open
pops = OrderedDict()
snps = OrderedDict()
with opener(inp, "rt") as f:
    header = f.readline().split()
    ci = {h: i for i, h in enumerate(header)}
    for line in f:
        x = line.split()
        if not x:
            continue
        pop, snp = x[ci["CLST"]], x[ci["SNP"]]
        mac, n = int(x[ci["MAC"]]), int(x[ci["NCHROBS"]])
        pops.setdefault(pop, len(pops))
        snps.setdefault(snp, {})[pop] = f"{mac},{n - mac}"
with gzip.open(out, "wt") as o:
    o.write(" ".join(pops) + "\n")
    for snp, d in snps.items():
        o.write(" ".join(d.get(p, "0,0") for p in pops) + "\n")
EOF

# biallelic SNPs on chr2, mask GQ<30 as missing (MAC has no GQ, so it is untouched),
# keep sites with <5% missing
bcftools view -r $CHR -m2 -M2 -v snps ../with_mac.vcf.gz \
  | bcftools filter -S . -e 'FMT/GQ<30' -Ou \
  | bcftools view -i 'F_MISSING<0.05' -Oz -o chr2_q.vcf.gz
bcftools index -f chr2_q.vcf.gz
echo "after quality/missing filters: $(bcftools view -H chr2_q.vcf.gz | wc -l)"

# keep only sites where MAC has a genotype
bcftools query -s MAC -f '%CHROM\t%POS\t[%GT]\n' chr2_q.vcf.gz \
  | awk '$3!="./." && $3!=".|." && $3!="."' | cut -f1,2 > mac_sites.tsv
echo "after MAC filter: $(wc -l < mac_sites.tsv)"
bcftools view -T mac_sites.tsv chr2_q.vcf.gz -Oz -o chr2_filt.vcf.gz

# LD prune, MAF filter, then per-population frequencies
plink --vcf chr2_filt.vcf.gz --allow-extra-chr --double-id \
      --set-missing-var-ids @:# --indep-pairwise 500 250 0.4 --out prune
plink --vcf chr2_filt.vcf.gz --allow-extra-chr --double-id \
      --set-missing-var-ids @:# --extract prune.prune.in --maf 0.005 \
      --make-bed --out pruned_maf
plink --bfile pruned_maf --allow-extra-chr \
      --freq gz --within pops.clust --out pruned

python3 plink2treemix.py pruned.frq.strat.gz treemix_in.gz
zcat treemix_in.gz | head -n 1 || true                     # population names, should include MAC
echo "final SNPs: $(zcat treemix_in.gz | tail -n +2 | wc -l)"   # Dennis paper had 190,838
