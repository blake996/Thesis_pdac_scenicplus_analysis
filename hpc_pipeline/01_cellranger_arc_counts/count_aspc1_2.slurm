#!/bin/bash

#! This file represents a very simple header header that you can use as the
#! basis for your own jobs. Copy this file and amend it.

#!#############################################################
#!#### Modify the options in this section as appropriate ######
#!#############################################################

#! Give your job a name
#SBATCH -J cellranger_arc_count_ASPC1_2_untrimmed
#! How many cores per task?
#SBATCH --cpus-per-task=16
#! How much memory do you need?
#SBATCH --mem=64G
#! How much wallclock time will be required?
#SBATCH --time=96:00:00
#! What types of email messages do you wish to receive?
#SBATCH --mail-type=FAIL
#! Specify your email address here otherwise you won't recieve emails!
#SBATCH --mail-user=YOUR.EMAIL@cruk.cam.ac.uk
#! Uncomment this to prevent the job from being requeued (e.g. if
#! interrupted by node failure or system downtime):
##SBATCH --no-requeue
#! General partition
#SBATCH -p general
#SBATCH -o out/arc_count_aspc1_2_untrimmed.out
#SBATCH -e error/arc_count_aspc1_2_untrimmed.error
 cellranger-arc count 	--id=aspc1_2_untrimmed \
			--reference=/scratcha/fmlab/blake01/yard/cellranger_arc/refdata-cellranger-arc-GRCh38-2024-A \
                       	--libraries=/scratcha/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/aspc1_2.csv \
                       	--localcores=16 \
                       	--localmem=64
