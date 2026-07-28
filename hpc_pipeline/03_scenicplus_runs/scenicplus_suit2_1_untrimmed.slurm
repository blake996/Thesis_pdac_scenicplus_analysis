#!/bin/bash

#! This file represents a very simple header header that you can use as the
#! basis for your own jobs. Copy this file and amend it.

#!#############################################################
#!#### Modify the options in this section as appropriate ######
#!#############################################################

#! Give your job a name
#SBATCH -J scenic_plus_SUIT2_1_untrimmed
#! How many cores per task?
#SBATCH --cpus-per-task=20
#! How much memory do you need?
#SBATCH --mem=120G
#! How much wallclock time will be required?
#SBATCH --time=18:00:00
#! What types of email messages do you wish to receive?
#SBATCH --mail-type=FAIL
#! Specify your email address here otherwise you won't recieve emails!
#SBATCH --mail-user=YOUR.EMAIL@cruk.cam.ac.uk
#! Uncomment this to prevent the job from being requeued (e.g. if
#! interrupted by node failure or system downtime):
##SBATCH --no-requeue
#! General partition
#SBATCH -p epyc 
#SBATCH -o/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/out/scenicplus_combined.out
#SBATCH -e /scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/error/scenicplus_combined.error
source ~/miniconda3/etc/profile.d/conda.sh
conda activate scenicplus

snakemake \
  --snakefile /Users/blake01/miniconda3/envs/scenicplus/bin/scplus_pipeline/Snakemake/workflow/Snakefile \
  --configfile /Users/blake01/miniconda3/envs/scenicplus/bin/scplus_pipeline/Snakemake/config/config.yaml \
  --cores 20 \
  --ri 
