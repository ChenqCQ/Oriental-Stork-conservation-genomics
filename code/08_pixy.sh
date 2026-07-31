#!/bin/bash
#SBATCH -p mars
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --output=slurm-pixy-%j.out
#SBATCH --error=slurm-pixy-%j.err
echo ==========pixy starts at `date`==========

###load software
module load vcftools
module load bcftools

###used sentieon (--emit_mode CONFIDENT) generated vcf file includig invariant sites and variant sites, and then filter the vcf file to get invariant sites and variant sites separately, and then combine them to get a new vcf file including both invariant sites and variant sites.
##input pathway
inputpathway=/XYFS01/chenq/OS_analysis/vcf/results
outdir=/XYFS01/chenq/OS_analysis/pixy/input
###bgzip vcf
bgzip ${inputpathway}/allind.nonva_va.raw.vcf
tabix -p vcf ${inputpathway}/allind.nonva_va.raw.vcf.gz
# create a filtered VCF containing only invariant sites
vcftools --gzvcf ${inputpathway}/allind.nonva_va.raw.vcf.gz \
--max-maf 0 \
--minDP 4 \
--maxDP 200 \
--hwe 0.05 \
--minQ 20 \
--recode --recode-INFO-all --stdout | bgzip -c > ${outdir}/allind.invariant.filtering.vcf.gz

# create a filtered VCF containing only variant sites
vcftools --gzvcf ${inputpathway}/allind.nonva_va.raw.vcf.gz --mac 1 --maf 0.05 --minDP 4 --maxDP 200 --hwe 0.05 --minQ 20 --max-missing 0.90 --recode --recode-INFO-all --stdout | bgzip -c > ${outdir}/allind.variant.filtering.vcf.gz

# index both vcfs using tabix
tabix -p vcf ${outdir}/allind.invariant.filtering.vcf.gz
tabix -p vcf ${outdir}/allind.variant.filtering.vcf.gz
##biallelic SNP
bcftools view -m2 -M2 -v snps ${outdir}/allind.variant.filtering.vcf.gz -Oz -o ${outdir}/allind.variant.filtering.biallelicSNP.vcf.gz --threads 20
# index 
tabix -p vcf ${outdir}/allind.variant.filtering.biallelicSNP.vcf.gz


# combine the two VCFs using bcftools concat
bcftools concat --allow-overlaps ${outdir}/allind.variant.filtering.biallelicSNP.vcf.gz ${outdir}/allind.invariant.filtering.vcf.gz -O z -o ${outdir}/allind.invariant_SNP.filtered.vcf.gz

# index 
tabix -p vcf ${outdir}/allind.invariant_SNP.filtered.vcf.gz

##calculate pi, fst and dxy using pixy
pixy --stats pi fst dxy --vcf ${outdir}/allind.invariant_SNP.filtered.vcf.gz --populations ${inputpathway}/population.txt --window_size 10000 --n_cores 20 --output_folder ${outdir}/res --output_prefix os

echo ==========pixy end at `date`==========