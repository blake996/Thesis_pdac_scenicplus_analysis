#!/bin/bash
#SBATCH -J scenic_plus_organoid
#SBATCH --cpus-per-task=40
#SBATCH --mem=300G
#SBATCH --time=18:00:00
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=YOUR.EMAIL@cruk.cam.ac.uk
#SBATCH -p h200
#SBATCH --qos=h200_preempt
#SBATCH -o /scratche/slow/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/out/scenicplus_org_combined.out
#SBATCH -e /scratche/slow/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/error/scenicplus_org_combined.error

set -eo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate scenicplus

BASE="/scratche/slow/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/organoid_combined"
SPC="$BASE/scenicplus_ORGANOID_C25_06A/scenicplus_outputs"
CONFIG="/Users/blake01/miniconda3/envs/scenicplus/bin/scplus_pipeline/Snakemake/config/config.yaml"

mkdir -p "$SPC"

rm -f "$SPC/tf_to_gene_adj.tsv" "$SPC/cistromes_extended.h5ad" \
      "$SPC/eRegulon_direct.tsv" "$SPC/eRegulons_extended.tsv" \
      "$SPC/AUCell_direct.h5mu" "$SPC/AUCell_extended.h5mu"

snakemake -p --cores 40 \
  --snakefile /Users/blake01/miniconda3/envs/scenicplus/bin/scplus_pipeline/Snakemake/workflow/Snakefile \
  --configfile "$CONFIG" \
  --directory "$BASE" \
  --rerun-incomplete --latency-wait 60 \
  "$SPC/tf_to_gene_adj.tsv" \
  "$SPC/cistromes_extended.h5ad" \
  "$SPC/eRegulon_direct.tsv" \
  "$SPC/eRegulons_extended.tsv" \
  "$SPC/AUCell_direct.h5mu" \
  "$SPC/AUCell_extended.h5mu"
