#!/bin/bash

#! This file represents a very simple header header that you can use as the
#! basis for your own jobs. Copy this file and amend it.

#!#############################################################
#!#### Modify the options in this section as appropriate ######
#!#############################################################

#! Give your job a name
#SBATCH -J cistarget_db_combined_ASPC1_SUIT2
#! How many cores per task?
#SBATCH --cpus-per-task=26
#! How much memory do you need?
#SBATCH --mem=128G
#! How much wallclock time will be required?
#SBATCH --time=24:00:00
#! What types of email messages do you wish to receive?
#SBATCH --mail-type=FAIL
#! Specify your email address here otherwise you won't recieve emails!
#SBATCH --mail-user=YOUR.EMAIL@cruk.cam.ac.uk
#! Uncomment this to prevent the job from being requeued (e.g. if
#! interrupted by node failure or system downtime):
##SBATCH --no-requeue
#! General partition
#SBATCH -p epyc 
#SBATCH -o/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/out/cistarget_db_combined.out
#SBATCH -e /scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/error/cistarget_db_combined.error
set -euo pipefail

# ----------------- Paths you have -----------------
BASE="/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/combined_aspc1_1_suit2_1"
SCRIPT_DIR="/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/create_cisTarget_databases"

# padded FASTA you just created
FASTA_FILE="$BASE/hg38.combined_ASPC1_SUIT2.with_1kb_bg_padding.fa"

# motif list you used before (adjust if you prefer motifs_filtered.txt)
MOTIF_LIST="/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/motifs.txt"

# Aertslab v10nr_clust public singletons (same as your previous job)
CBDIR="/Users/blake01/miniconda3/envs/create_cistarget_databases/bin/aertslab_motif_colleciton/v10nr_clust_public/singletons"

# output prefix (directory will be created if missing)
OUT_DIR="$BASE"
DATABASE_PREFIX="combined_ASPC1_SUIT2"

# ----------------- Environment -----------------
# If you normally activate a conda env for this script, do it here:
# source ~/.bashrc
# conda activate create_cistarget_databases

# Quick sanity checks
[[ -s "$FASTA_FILE"  ]] || { echo "Missing FASTA_FILE: $FASTA_FILE" >&2; exit 1; }
[[ -d "$CBDIR"       ]] || { echo "Missing CBDIR: $CBDIR" >&2; exit 1; }
[[ -s "$MOTIF_LIST"  ]] || { echo "Missing MOTIF_LIST: $MOTIF_LIST" >&2; exit 1; }
[[ -x "$SCRIPT_DIR/create_cistarget_motif_databases.py" ]] || {
  echo "Missing script: $SCRIPT_DIR/create_cistarget_motif_databases.py" >&2; exit 1; }

echo "Starting cisTarget DB build @ $(date)"
echo "FASTA:   $FASTA_FILE"
echo "CBDIR:   $CBDIR"
echo "MOTIFS:  $MOTIF_LIST"
echo "OUT:     $OUT_DIR/$DATABASE_PREFIX"
echo "CPUs:    $SLURM_CPUS_PER_TASK"

# ----------------- Run build -----------------
python "$SCRIPT_DIR/create_cistarget_motif_databases.py" \
  -f "$FASTA_FILE" \
  -M "$CBDIR" \
  -m "$MOTIF_LIST" \
  -o "$OUT_DIR/$DATABASE_PREFIX" \
  --bgpadding 1000 \
  -t "$SLURM_CPUS_PER_TASK"

echo "Finished @ $(date)"
