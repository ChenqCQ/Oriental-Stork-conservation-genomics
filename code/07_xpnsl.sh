#!/bin/bash
#SBATCH -p mars
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --output=slurm-xpnsl-%j.out
#SBATCH --error=slurm-xpnsl-%j.err

selscan=/XYFS01/software/selscan-master/bin/linux/selscan-2.0.2
beagle=/XYFS01/software/beagle.29Oct24.c8e.jar
#module load samtools
module load vcftools
module load bcftools
##file pathway
inpudir=/XYFS01/chenq/OS_analysis/vcf/results
SAMPLEPATHWAY=/XYFS01/chenq/OS_analysis/xpnsl
VCF=${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf

##filter biallelic SNPs
bcftools view -m2 -M2 -v snps ${VCF} -Ov -o ${inpudir}/os.biallelicsnp.autsom.vcf
##filtering misssing sites
vcftools --vcf ${inpudir}/os.biallelicsnp.autsom.vcf --max-missing 1 --recode --recode-INFO-all --out ${inpudir}/os.biallelicsnp.autsom.nomissing
##splite SJ, SN and HH group
vcftools --vcf ${inpudir}/os.biallelicsnp.autsom.nomissing.recode.vcf --recode --recode-INFO-all --stdout --keep ${SAMPLEPATHWAY}/SN.ind.txt > ${inpudir}/OS.sn.vcf
vcftools --vcf ${inpudir}/os.biallelicsnp.autsom.nomissing.recode.vcf --recode --recode-INFO-all --stdout --keep ${SAMPLEPATHWAY}/HH.ind.txt > ${inpudir}/OS.hh.vcf
vcftools --vcf ${inpudir}/os.biallelicsnp.autsom.nomissing.recode.vcf --recode --recode-INFO-all --stdout --keep ${SAMPLEPATHWAY}/SJ.ind.txt > ${inpudir}/OS.sj.vcf
##sort
bcftools sort ${inpudir}/OS.sn.vcf -o ${inpudir}/OS.sn.sort.vcf
bcftools sort ${inpudir}/OS.hh.vcf -o ${inpudir}/OS.hh.sort.vcf
bcftools sort ${inpudir}/OS.sj.vcf -o ${inpudir}/OS.sj.sort.vcf

##divide chromosome calculating
for s in `cat SAMPLEPATHWAY/35chr.txt`
        do echo "Handling chromosome $s"
    
    #split chromosome
    vcftools --vcf ${inpudir}/OS.sn.sort.vcf --recode --recode-INFO-all --stdout --chr $s > ${SAMPLEPATHWAY}/$s.OS.sn.vcf
    vcftools --vcf ${inpudir}/OS.hh.sort.vcf --recode --recode-INFO-all --stdout --chr $s > ${SAMPLEPATHWAY}/$s.OS.hh.vcf
    vcftools --vcf ${inpudir}/OS.sj.sort.vcf --recode --recode-INFO-all --stdout --chr $s > ${SAMPLEPATHWAY}/$s.OS.sj.vcf

    ##phasing
   java -jar ${beagle} nthreads=4 gt=${inpudir}/$s.OS.sn.vcf out=${inpudir}/$s.OS.sn.phased
   java -jar ${beagle} nthreads=4 gt=${inpudir}/$s.OS.hh.vcf out=${inpudir}/$s.OS.hh.phased
   java -jar ${beagle} nthreads=4 gt=${inpudir}/$s.OS.sj.vcf out=${inpudir}/$s.OS.sj.phased
    
    ###calculate
    ${selscan} --xpnsl --vcf ${inpudir}/$s.OS.sn.phased.vcf --vcf-ref ${inpudir}/$s.OS.hh.phased.vcf --out ${SAMPLEPATHWAY}/$s.os.snhh.xpnsl.res
    ${selscan} --xpnsl --vcf ${inpudir}/$s.OS.sj.phased.vcf --vcf-ref ${inpudir}/$s.OS.hh.phased.vcf --out ${SAMPLEPATHWAY}/$s.os.sjhh.xpnsl.res
    
     done
 echo "All chromosomes processed."

#normalize
for s in `cat ${SAMPLEPATHWAY}/35chr.txt`
        do echo "Handling chromosome $s"
        ${selscan} --xpnsl --files ${SAMPLEPATHWAY}/$s.os.snhh.xpnsl.res.xpnsl.out --bp-win --min-snps 20 --winsize 50000
        done
echo "All chromosomes processed."
#normalize
for s in `cat ${SAMPLEPATHWAY}/35chr.txt`
        do echo "Handling chromosome $s"
        ${selscan} --xpnsl --files ${SAMPLEPATHWAY}/$s.os.sjhh.xpnsl.res.xpnsl.out --bp-win --min-snps 20 --winsize 50000
        done
echo "All chromosomes processed."
