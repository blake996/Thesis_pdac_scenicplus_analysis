#!/bin/bash
#SBATCH -J scenic_plus_combined_resume
#SBATCH --cpus-per-task=20
#SBATCH --mem=120G
#SBATCH --time=18:00:00
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=YOUR.EMAIL@cruk.cam.ac.uk
#SBATCH -p epyc
#SBATCH -o /scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/out/scenicplus_combined.out
#SBATCH -e /scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/error/scenicplus_combined.error

source ~/miniconda3/etc/profile.d/conda.sh
conda activate scenicplus

BASE="/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/combined_aspc1_1_suit2_1"
SPC="$BASE/scenicplus_ASPC1_SUIT2/scenicplus_outputs"

# ONLY do these two lines once if previous runs were interrupted:
snakemake --unlock \
  --snakefile /Users/blake01/miniconda3/envs/scenicplus/bin/scplus_pipeline/Snakemake/workflow/Snakefile \
  --configfile "$BASE/config_backup/config.yaml" \
  --directory "$BASE"
rm -rf "$BASE/.snakemake"

# ensure rebuild of the remaining targets
rm -f "$SPC/tf_to_gene_adj.tsv" "$SPC/cistromes_extended.h5ad" \
      "$SPC/eRegulon_direct.tsv" "$SPC/eRegulons_extended.tsv" \
      "$SPC/AUCell_direct.h5mu" "$SPC/AUCell_extended.h5mu"

snakemake -p --cores 20 \
  --snakefile /Users/blake01/miniconda3/envs/scenicplus/bin/scplus_pipeline/Snakemake/workflow/Snakefile \
  --configfile "$BASE/config_backup/config.yaml" \
  --directory "$BASE" \
  --rerun-incomplete --latency-wait 60 \
  -- \
  "$SPC/tf_to_gene_adj.tsv" \
  "$SPC/cistromes_extended.h5ad" \
  "$SPC/eRegulon_direct.tsv" \
  "$SPC/eRegulons_extended.tsv" \
  "$SPC/AUCell_direct.h5mu" \
  "$SPC/AUCell_extended.h5mu"
