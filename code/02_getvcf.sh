#!/bin/sh
nt=24	
if [ -z "$SENTIEON_INSTALL_DIR" ]; then
	echo "Need to set SENTIEON_INSTALL_DIR environment variable."
	exit 1
fi

pl="ILLUMINA"
$SENTIEON_INSTALL_DIR/bin/sentieon driver -r /XYFS01/chenq/oriental_stork_seq/ref/OrientalstorkGCA_034638445.1_ASM3463844v1_genomic.fna   --algo GVCFtyper  /XYFS01/chenq/OS_analysis/vcf/results/allsample.OS.raw.vcf /XYFS01/chenq/OS_analysis/gvcf/*.g.vcf 