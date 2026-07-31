#!/bin/bash
#SBATCH -p mars
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --output=slurm-diversity-%j.out
#SBATCH --error=slurm-diversity-%j.err

echo ==========selectSNP starts at `date`==========

##load software
module load vcftools

##file pathway
inpudir=/XYFS01/chenq/OS_analysis/vcf/results
keepind=/XYFS01/sysu_chenq_1/chenqing/OS_analysis/geneticparameter
##heterozygote 
vcftools --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf --keep ${keepind}/HHname.txt --het --out ${keepind}/HH 
vcftools --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf --keep ${keepind}/SJname.txt --het --out ${keepind}/SJ 
vcftools --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf --keep ${keepind}/SNname.txt --het --out ${keepind}/SN
##pi 
vcftools --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf --keep ${keepind}/HHname.txt --window-pi 50000 --window-pi-step 20000 --out ${keepind}/HH
vcftools --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf --keep ${keepind}/SJname.txt --window-pi 50000 --window-pi-step 20000 --out ${keepind}/SJ 
vcftools --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf --keep ${keepind}/SNname.txt --window-pi 50000 --window-pi-step 20000 --out ${keepind}/SN
##fst
vcftools --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf --weir-fst-pop ${keepind}/HHname.txt --weir-fst-pop ${keepind}/SJname.txt --fst-window-size 50000 --fst-window-step 20000 --out ${keepind}/HH_SJ 
vcftools --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf --weir-fst-pop ${keepind}/HHname.txt --weir-fst-pop ${keepind}/SNname.txt --fst-window-size 50000 --fst-window-step 20000 --out ${keepind}/HH_SN 
vcftools --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf --weir-fst-pop ${keepind}/SJname.txt --weir-fst-pop ${keepind}/SNname.txt --fst-window-size 50000 --fst-window-step 20000 --out ${keepind}/SJ_SN 

##ROH
plink --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf --recode --out ${keepind}/OS.aut --const-fid --allow-extra-chr

##getped
plink --allow-extra-chr --file ${keepind}/OS.aut --noweb --make-bed --out ${keepind}/OS.ped.aut

##getroh
plink --bfile ${keepind}/OS.ped.aut  --homozyg --homozyg-window-snp 80 --homozyg-snp 150 --homozyg-window-missing 1 --homozyg-kb 100 --allow-no-sex --allow-extra-chr

echo ==========selectSNP starts at `date`==========