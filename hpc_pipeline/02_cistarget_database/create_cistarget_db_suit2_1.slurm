#!/bin/bash

#! This file represents a very simple header header that you can use as the
#! basis for your own jobs. Copy this file and amend it.

#!#############################################################
#!#### Modify the options in this section as appropriate ######
#!#############################################################

#! Give your job a name
#SBATCH -J cistarget_database_creation_suit_2_1_untrimmed
#! How many cores per task?
#SBATCH --cpus-per-task=20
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
#SBATCH -o/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/out/cistarget_database_creation_suit2_1.out
#SBATCH -e /scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/error/cistarget_database_creation_suit2_1.error
OUT_DIR=""${PWD}""
CBDIR="/Users/blake01/miniconda3/envs/create_cistarget_databases/bin/aertslab_motif_colleciton/v10nr_clust_public/singletons"
FASTA_FILE="${OUT_DIR}/hg38.suit2_1_untrimmed.with_1kb_bg_padding.fa"
MOTIF_LIST="${OUT_DIR}/motifs.txt" 
SCRIPT_DIR="/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/create_cisTarget_databases"
DATABASE_PREFIX="suit2_1_untrimmed"

"${SCRIPT_DIR}/create_cistarget_motif_databases.py" \
    -f ${FASTA_FILE} \
    -M ${CBDIR} \
    -m ${MOTIF_LIST} \
    -o ${OUT_DIR}/${DATABASE_PREFIX} \
    --bgpadding 1000 \
    -t 20
