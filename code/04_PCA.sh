#!/bin/bash
#SBATCH -p mars
#SBATCH -j plink
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --output=slurm-pca-%j.out
#SBATCH --error=slurm-pca-%j.err

echo ==========selectSNP starts at `date`==========

##load modules
module load plink
module load admixture
module load bcftools
##file pathway
outdir=/XYFS01/chenq/OS_analysis/kinship
outdir2=/XYFS01/chenq/OS_analysis/pca
inpudir=/XYFS01/chenq/OS_analysis/vcf/results
##add SNPID
bcftools annotate --set-id +'%CHROM\_%POS' ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.vcf.recode.vcf -o ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.recodeID.vcf
###calculating kinship coefficient
plink --vcf ${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.autsom.vcf --recode --out ${outdir}/OS.aut.kp.plink --const-fid --allow-extra-chr
plink --allow-extra-chr --file ${outdir}/OS.aut.kp.plink --noweb --make-bed --out ${outdir}/OS.aut.kp.plinkbed

sed 's/^[^\t]*/1\t/' ${outdir}/OS.aut.kp.plinkbed.bim > ${outdir}/OS.aut.kp.plinkbed.new.bim
mv ${outdir}/OS.aut.kp.plinkbed.bim ${outdir}/or_OS.aut.kp.plinkbed.bim && mv ${outdir}/OS.aut.kp.plinkbed.new.bim ${outdir}/OS.aut.kp.plinkbed.bim

/XYFS01/software/king -b ${outdir}/OS.aut.kp.plinkbed.bed --kinship

##filter individual
##individuals with kinship coefficient > 0.0884 are considered as related individuals, and we need to remove one of them for downstream analysis.
plink --allow-extra-chr --file ${outdir}/OS.aut.kp.plinkbed --keep ${outdir}/keepindname.txt --noweb --make-bed --out ${outdir2}/OS.aut.reind.plinkbed
#LD filtering
plink --bfile ${outdir2}/OS.aut.reind.plinkbed --indep-pairwise 50kb 50 0.1 --out ${outdir2}/OS.aut.reind.plinkbed.ld
plink --bfile ${outdir2}/OS.aut.reind.plinkbed --extract ${outdir2}/OS.aut.reind.plinkbed.ld.prune.in --make-bed --out ${outdir2}/OS.aut.reind.plinkbed.ldpurne

#pca
plink --threads 20 -bfile ${outdir2}/OS.aut.reind.plinkbed.ldpurne --allow-extra-chr --pca 20 --chr-set 1075 --out ${outdir2}/OS.aut.reind.plinkbed.ldpurne

###admixture
for k in 1 2 3 4 5 6 7 8 9 10; 

do admixture -B --cv ${outdir2}/OS.aut.reind.plinkbed.ldpurne.bed $k | tee log${k}.out; 

done 
echo ==========selectSNP ends at `date`==========