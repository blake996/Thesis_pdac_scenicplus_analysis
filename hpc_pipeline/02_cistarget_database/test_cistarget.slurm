#!/bin/bash

#! This file represents a very simple header header that you can use as the
#! basis for your own jobs. Copy this file and amend it.

#!#############################################################
#!#### Modify the options in this section as appropriate ######
#!#############################################################

#! Give your job a name
#SBATCH -J cistarget_test
#! How many cores per task?
#SBATCH --cpus-per-task=2
#! How much memory do you need?
#SBATCH --mem=16G
#! How much wallclock time will be required?
#SBATCH --time=1:00:00
#! What types of email messages do you wish to receive?
#SBATCH --mail-type=FAIL
#! Specify your email address here otherwise you won't recieve emails!
#SBATCH --mail-user=YOUR.EMAIL@cruk.cam.ac.uk
#! Uncomment this to prevent the job from being requeued (e.g. if
#! interrupted by node failure or system downtime):
##SBATCH --no-requeue
#! General partition
#SBATCH -p epyc 
#SBATCH -o/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/out/cistarget_test.out
#SBATCH -e /scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/error/cistarget_test.error
# Define paths
REGION_BED="/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/suit2_1_untrimmed/outs/outs/consensus_peak_calling/consensus_regions.bed"
GENOME_FASTA="/scratchc/fmlab/blake01/reference_genomes/hg38/hg38.fa"
CHROMSIZES="/scratchc/fmlab/blake01/reference_genomes/hg38/hg38.chrom.sizes"
SCRIPT_DIR="/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/create_cisTarget_databases"

# Run
${SCRIPT_DIR}/create_fasta_with_padded_bg_from_bed.sh \
    ${GENOME_FASTA} \
    ${CHROMSIZES} \
    ${REGION_BED} \
    hg38.suit2_1_untrimmed.with_1kb_bg_padding.fa \
    1000 \
    yes
