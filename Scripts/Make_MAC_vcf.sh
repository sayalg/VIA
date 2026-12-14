#!/usr/bin/bash
#PBS -l select=1:ncpus=16:mem=64gb

cd /your/directory/here

# conda hook and activate, your conda likely has a different name!
eval "$(conda shell.bash hook)"
conda activate mac_call
set -euo pipefail

# ---- edit these ----
STEPH_REF=/your/path/here/ANSTEPv1.fna    # the fasta your VCF was called against
ASM_NAME=ASM209183v1                         # maculatus assembly name
VCF=sample.vcf.gz
THREADS=16
# --------------------

mkdir -p mac
cd mac

# 1. download the maculatus assembly from NCBI (looks up accession by name)
if [[ ! -s MAC_asm.fna ]]; then
  ACC=$(datasets summary genome taxon "Anopheles maculatus" --as-json-lines \
    | dataformat tsv genome --fields accession,assminfo-name --elide-header \
    | awk -F'\t' -v n="$ASM_NAME" '$2==n && !s {print $1; s=1}')
  [[ -n $ACC ]] || { echo "could not find $ASM_NAME on NCBI"; exit 1; }
  echo "Accession: $ACC"
  datasets download genome accession "$ACC" --include genome --filename mac_asm.zip
  unzip -o mac_asm.zip -d mac_asm_dl
  cat mac_asm_dl/ncbi_dataset/data/"$ACC"/*.fna > MAC_asm.fna
fi
grep -c '>' MAC_asm.fna    # number of scaffolds, for your records

[[ -s $STEPH_REF.fai ]] || samtools faidx $STEPH_REF

# 2. align maculatus assembly to stephensi reference
minimap2 -ax asm20 -t $THREADS --secondary=no $STEPH_REF MAC_asm.fna \
  | samtools sort -@ 4 -o MAC1.bam
samtools index MAC1.bam
samtools flagstat MAC1.bam > MAC1.flagstat.txt

# 3. sites file from your VCF (CHROM POS REF,ALT)
bcftools query -f '%CHROM\t%POS\t%REF,%ALT\n' ../$VCF | bgzip > sites.tsv.gz
tabix -s1 -b2 -e2 sites.tsv.gz

# 4. genotype MAC at those sites (haploid assembly), then make it diploid
bcftools mpileup -f $STEPH_REF -T sites.tsv.gz -Q 0 -q 20 -B -a FORMAT/DP -Ou MAC1.bam \
  | bcftools call -C alleles -T sites.tsv.gz -m --ploidy 1 -Ou \
  | bcftools +setGT -Ou -- -t q -n . -i 'FMT/DP!=1' \
  | bcftools +fixploidy -Oz -o MAC1.vcf.gz -- -f 2
bcftools index MAC1.vcf.gz

# 5. rename sample and merge with your VCF
echo "MAC" > rename.txt
bcftools reheader -s rename.txt MAC1.vcf.gz -o MAC.vcf.gz
bcftools index MAC.vcf.gz
bcftools merge ../$VCF MAC.vcf.gz -Oz -o ../with_mac.vcf.gz
bcftools index ../with_mac.vcf.gz

echo "MAC called at $(bcftools view -H -s MAC -i 'GT!="mis"' ../with_mac.vcf.gz | wc -l) sites"
