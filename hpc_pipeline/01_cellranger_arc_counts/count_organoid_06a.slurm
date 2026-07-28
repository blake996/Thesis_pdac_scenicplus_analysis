#!/bin/bash

#SBATCH -J cellranger_arc_count_organoid_06a
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=47:00:00
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=YOUR.EMAIL@cruk.cam.ac.uk
#SBATCH -p epyc
#SBATCH -o out/arc_count_organoid_06a.out
#SBATCH -e error/arc_count_organoid_06a.error

CELLRANGER=/scratchc/fmlab/blake01/yard/cellranger_arc/cellranger-arc-2.0.2/bin/cellranger-arc

"$CELLRANGER" --version

"$CELLRANGER" count \
  --id=organoid_06a \
  --reference=/scratchc/fmlab/blake01/yard/cellranger_arc/refdata-cellranger-arc-GRCh38-2024-A \
  --libraries=/scratchc/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/organoids_06A.csv \
  --localcores=16 \
  --localmem=64
