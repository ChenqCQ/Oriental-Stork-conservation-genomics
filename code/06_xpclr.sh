#!/bin/bash
#SBATCH -p mars
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --output=slurm-xpclr-%j.out
#SBATCH --error=slurm-xpclr-%j.err

###load modules
conda activate xpclr
##file pathway
inpudir=/XYFS01/chenq/OS_analysis/vcf/results
SAMPLEPATHWAY=/XYFS01/chenq/OS_analysis/xpclr
VCF=${inpudir}/allsample.OS.GATK.vcftoolsfiltermaf.snp.aut.vcf


##calculating XP-CLR 35chr.txt indicates the chromosome names, and the output files will be saved in the corresponding directories for each comparison (SN-HH, SJ-HH, HH-SN, HH-SJ). The --maxsnps parameter specifies the maximum number of SNPs to include in each window, --size specifies the size of the window in base pairs, and --ld specifies the LD threshold for pruning SNPs.
for s in `cat ${SAMPLEPATHWAY}/35chr.txt`
       do echo "Handling chromosome $s"
     ##SN-HH
     xpclr --out ${SAMPLEPATHWAY}/${s}.sn.hh.xpclr.res --samplesA ${SAMPLEPATHWAY}/SN.ind.txt --samplesB ${SAMPLEPATHWAY}/HH.ind.txt --input $VCF --chr $s --maxsnps 10000  --size 10000 --ld 0.95
       done
echo "All chromosomes processed."



for s in `cat ${SAMPLEPATHWAY}/35chr.txt`
        do echo "Handling chromosome $s"
###SJ-HH
        xpclr --out ${SAMPLEPATHWAY}/${s}.sj.hh.xpclr.res --samplesA ${SAMPLEPATHWAY}/SJ.ind.txt --samplesB ${SAMPLEPATHWAY}/HH.ind.txt --input $VCF --chr $s --maxsnps 10000  --size 10000 --ld 0.95
        done
echo "All chromosomes processed."

for s in `cat ${SAMPLEPATHWAY}/35chr.txt`
       do echo "Handling chromosome $s"
     ##HH-SN
     xpclr --out ${SAMPLEPATHWAY}/${s}.hh.sn.xpclr.res --samplesA ${SAMPLEPATHWAY}/HH.ind.txt --samplesB ${SAMPLEPATHWAY}/SN.ind.txt --input $VCF --chr $s --maxsnps 10000  --size 10000 --ld 0.95
       done
echo "All chromosomes processed."



for s in `cat ${SAMPLEPATHWAY}/35chr.txt`
        do echo "Handling chromosome $s"
##HH-SJ
        xpclr --out ${SAMPLEPATHWAY}/${s}.hh.sj.xpclr.res --samplesA ${SAMPLEPATHWAY}/HH.ind.txt --samplesB ${SAMPLEPATHWAY}/SJ.ind.txt --input $VCF --chr $s --maxsnps 10000  --size 10000 --ld 0.95
        done
echo "All chromosomes processed."