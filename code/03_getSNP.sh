#!/bin/bash
#SBATCH -p mars
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --output=slurm-snpfiltervcftools-%j.out
#SBATCH --error=slurm-snpfiltervcftools-%j.err
echo ==========selectSNP starts at `date`==========

###load modules
module load GATK/4.5.0.0-gcc-11.4.0
module load vcftools/0.1.16-gcc-11.4.0
module load bcftools/1.21-gcc-11.4.0

###file pathway
outdir=/XYFS01/chenq/OS_analysis/vcf/results
refinput=/XYFS01/chenq/oriental_stork_seq/ref

##select variants
gatk SelectVariants \
     -R ${refinput}/OrientalstorkGCA_034638445.1_ASM3463844v1_genomic.fna \
     -V ${outdir}/allsample.OS.raw.vcf \
     --select-type-to-include SNP \
     -O ${outdir}/allsample.OS.rawSNP.vcf

##filter variants
gatk VariantFiltration -V ${outdir}/allsample.OS.rawSNP.vcf --filter-expression 'QD < 2.0 || QUAL <30.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0 || SOR > 3.0' --filter-name lowqualfilter -O ${outdir}/allsample.OS.rawSNP.lowQ.vcf

##grep filteredpass
grep -E '#|PASS'  ${outdir}/allsample.OS.rawSNP.lowQ.vcf > ${outdir}/allsample.OS.GATK.PASSSNP.vcf

##for generating the final SNP file for downstream analysis, we need to filter the SNPs with maf < 0.05 --min-meanDP 4 --max-meanDP 200 --max-missing 0.90 --hwe 0.05 --minQ 20
vcftools --vcf ${outdir}/allsample.OS.GATK.PASSSNP.vcf --maf 0.05 --minDP 4 --maxDP 200 --max-missing 0.90 --hwe 0.05 --minQ 20  --recode --recode-INFO-all --out ${outdir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.vcf

##for generating the SNP file for mutation analysis, we need to keep the SNPs with MAF < 0.05
vcftools --vcf ${outdir}/allsample.OS.GATK.PASSSNP.vcf --minDP 4 --maxDP 200 --max-missing 0.90 --hwe 0.05 --minQ 20  --recode --recode-INFO-all --out ${outdir}/allsample.OS.GATK.vcftoolsfilter.snp.vcf

##statics
bcftools stats ${outdir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.vcf > ${outdir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.bcf.stat
bcftools stats ${outdir}/allsample.OS.GATK.vcftoolsfilter.snp.vcf > ${outdir}/allsample.OS.GATK.vcftoolsfilter.snp.bcf.stat

##remove sex chromosome
grep -v "CM067913.1" "${outdir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.vcf" > "${outdir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf"
echo ==========selectSNP ends at `date`==========