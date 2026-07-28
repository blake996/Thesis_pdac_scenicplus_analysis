# HPC pipeline (SLURM scripts)

Run on the CRUK CI cluster (`fmlab` group). Run roughly in the order below. All scripts
use `#SBATCH --mail-user=YOUR.EMAIL@cruk.cam.ac.uk` as a placeholder — replace with your
own address before submitting (`sbatch <script>`).

## 01_cellranger_arc_counts/

Runs `cellranger-arc count` on raw 10x multiome libraries to produce per-cell RNA +
ATAC matrices.

| File | Sample | Notes |
|---|---|---|
| `count_aspc1_2.slurm` | AsPC-1, replicate/run 2 | |
| `count_suit2_2.slurm` | SUIT-2, replicate/run 2 | |
| `count_organoid_06a.slurm` | Organoid 06A | |
| `count_organoid_c25.slurm` | Organoid C25 | |

**Note:** the combined downstream analysis (notebooks and cisTarget scripts) is built on
`aspc1_1` / `suit2_1`, not the `_2` samples counted here. See the top-level README's
"known gaps" section — the `_1` count scripts don't appear to be among the files pulled
from the cluster.

## 02_cistarget_database/

Builds the cisTarget motif ranking database needed by SCENIC+, from the consensus peak
set (padded FASTA) of a given sample or combined sample set.

| File | Scope |
|---|---|
| `test_cistarget.slurm` | Test run building the padded background FASTA for suit2_1 |
| `create_cistarget_db_suit2_1.slurm` | cisTarget DB for suit2_1 alone |
| `create_cistarget_db_combined.slurm` | cisTarget DB for the combined AsPC-1/SUIT-2 peak set — the one actually used downstream |

## 03_scenicplus_runs/

Runs the SCENIC+ Snakemake pipeline (TF–region–gene inference, eRegulon construction,
AUCell scoring).

| File | Scope |
|---|---|
| `scenicplus_suit2_1_untrimmed.slurm` | SUIT-2 alone, initial/untrimmed run |
| `scenicplus_combined.slurm` | Combined AsPC-1/SUIT-2 — the run whose output (`scenicplus_ASPC1_SUIT2/scenicplus_outputs`) feeds essentially all of `notebooks/working/` |
| `scenicplus_organoid_combined.slurm` | Combined organoid (C25/06A) run, used for the cross-model comparison in Figure 13 |
