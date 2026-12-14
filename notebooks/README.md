# Notebooks

Three folders:

- `working/` — the notebooks that actually produced the analysis and figures currently
  in the thesis SCENIC+ chapter. Numbered in pipeline/analysis order.
- `exploratory_supplementary/` — legitimate, working analysis that isn't (yet) reflected
  in the current thesis chapter figures, but isn't a dead end either.
- `legacy/` — earlier drafts, superseded methodology, or duplicates. Kept for provenance
  (some are referenced by working notebooks as "the earlier version"), not for reuse.

## working/

| File | Was called | What it does |
|---|---|---|
| `01_combine_aspc1_suit2_samples.ipynb` | `Combining_aspc1_1_suit2_1.ipynb` | Loads RNA + ATAC for AsPC-1_1 and SUIT-2_1, builds a union ATAC peak set, merges into one MuData object for joint SCENIC+ processing. |
| `02_pycistopic_LDA_topic_allocation.ipynb` | `LDA_Allocation.ipynb` | Reloads cisTopic output, cleans cell barcodes to match RNA, LDA topic allocation. |
| `03_topic_binarisation_and_DAR_qc.ipynb` | `Topic_binarisation_DAR.ipynb` | Topic binarisation and QC on the combined AsPC-1/SUIT-2 cisTopic object; differential accessibility regions. |
| `04_balance_clusters_chromatin_support.ipynb` | `Balancing_clusters_adding_chromatin_support.ipynb` | Rebalances shared clusters so each contains a minimum number of cells from both samples; adds chromatin-based support. Feeds the "matched group" selection behind thesis Figure 4. |
| `05_adata_object_creation_for_candidates.ipynb` | `adata_object_creation.ipynb` | Builds the adata object needed for the ranked-candidate step: attaches AUCell/regulon activity from SCENIC+ h5mu output, creates clusters/cell_type labels. |
| `06_matched_cluster_stability_provenance_audit.ipynb` | `Investigations.ipynb` | Read-only audit: reproduces the seeded Harmony/Leiden shared-cluster analysis, checks stability across seeds/resolutions, and traces historical shared-cluster population counts (231/185, 434/55, 79/130) across notebooks. Underpins the "matched-state core" / stability-audit language used in the chapter. No markdown cells in the original file, so this description is based on code comments only. |
| `07_scenicplus_downstream_eRegulon_analysis.ipynb` | `007_Downsteam_analysis_combined.ipynb` | Core downstream processing of SCENIC+ mudata output for the combined sample: eRegulon dimensionality reduction, specificity scores, UMAP plotting of eRegulon enrichment, heatmap dotplots, conversion to old-style SCENIC+ object. |
| `08_candidate_resistance_score_validated_method.ipynb` | `011_candidate_resistance_re_analysis.ipynb` | Re-runs the candidate resistance analysis with a clearer score definition; builds the shared matched states, differential regulon activity, pseudobulk expression contrast, and the revised `CandidateResistanceScore`. Explicitly named as the "validated" methodology referenced by notebook 10. |
| `09_eRegulon_variant_methodology_and_v1_sensitivity.ipynb` | `Untitled1.ipynb` | Establishes the curated eRegulon-variant TF→gene edge/activity table methodology (later cited as validated in notebooks 08 and 10), and runs an early (gene-level only, "v1") rank-stability sensitivity pass. Its own plot output was superseded by notebook 13, but the underlying methodology is still the one in use — kept in `working/`, not `legacy/`, for that reason. No markdown cells in the original; description from code comments. |
| `10_global_whole_cell_line_resistance_scores.ipynb` | `013_global_whole_cell_line_scores.ipynb` | Global (whole-cell-line, not just matched-cluster) AsPC-1 vs SUIT-2 score in both directions, explicitly using "the validated 011/Untitled1 curated-eRegulon-variant methodology" per its own markdown cell. |
| `11_corrected_downstream_reanalysis_matched_core.ipynb` | `014_aspc1_vs_suit2_corrected_downsteam_analysis.ipynb` | Full corrected downstream reanalysis on the frozen matched-state core, without re-running Cell Ranger/pycisTopic/SCENIC+. Includes the 28-specification gene-level and TF-variant robustness sweeps described in the thesis sensitivity-analysis methods section. Two other files (`ASPC1_SUIT2_final_corrected_downstream_reanalysis.ipynb` and an exact duplicate) contain an earlier, shorter version of this same notebook — see `legacy/`. |
| `12_final_candidate_integration_and_organoid_crossmodel.ipynb` | `015_final_candidate_integration_and_figures.ipynb.ipynb` (double extension in original filename) | Builds the "definitive master candidate table" merging corrected outputs per gene, does GTF-based gene annotation, loads organoid evidence tables and integrates cell-line + organoid results. This is the source for thesis Figures 12 and 13. |
| `13_candidate_and_TF_sensitivity_analysis_FINAL.ipynb` | `candidateresistance_sensitivity_analysis.ipynb` | The 28-specification gene-level and 42-specification TF-programme-level sensitivity/robustness sweeps. Confirmed as the actual source of the two rank-stability figures embedded in the chapter (`image13.png`, `image14.png`) by matching exact plot titles. A very similarly-named notebook (`candidateresistancescore_sensitivity_analysis.ipynb`) is an earlier/alternate draft — see `legacy/`. |
| `14_thesis_figures_main_panels.ipynb` | `making thesis plots.ipynb` | Generates most of the main chapter figure panels — cluster composition (Fig 4), marker gene dot plot (Fig 5), TF expression vs regulon activity concordance (Fig 8), region-to-gene support bars (Fig 9), candidate ranking panels (Fig 11), cross-model summary (Fig 13). Plot titles match the thesis figure captions almost verbatim. |
| `15_thesis_figure7_volcano_plot.ipynb` | `012_volcano_replots.ipynb` | Generates the Figure 7 volcano plot (differential regulon activity, SUIT-2 vs AsPC-1, matched cluster 4) via a dedicated `plot_tf_volcano` function. An earlier attempt without that function is kept as legacy. |
| `16_thesis_text_stats_reporting.ipynb` | `getting stats for thesis.ipynb` | Pulls specific numbers cited in the chapter text (e.g. mean regulon AUC by cluster) from the SCENIC+ output tables, for citing in the write-up. |

## exploratory_supplementary/

| File | Was called | What it does |
|---|---|---|
| `perturbation_simulation_scenicplus.ipynb` | `Perturbation_simulation_combined.ipynb` | Uses `scenicplus.simulation` to run in-silico TF perturbation, using SCENIC+ TF→gene regressors as a feature-selection/prediction step. Real, working analysis, but not currently reflected in the chapter's figures — fits the "future functional perturbation experiments" direction mentioned in the introduction. Worth deciding whether this belongs in the current chapter, a later chapter, or supplementary material. |

## legacy/

| File | Was called | Why it's here |
|---|---|---|
| `LEGACY_target_gene_scoring_early_method.ipynb` | `006_target_genes.ipynb` | Earlier per-cell-type region-based AUCell / TF-leaderboard scoring approach. Notebook 10 explicitly describes the later approach as using "the validated 011/Untitled1 curated-eRegulon-variant methodology (not 006's form...)", i.e. this was superseded. |
| `LEGACY_early_network_figure_draft.ipynb` | `008_plotting_figures.ipynb` | Early gene co-expression network / TF→target interaction map draft; superseded by the network panel in the later figure notebooks. |
| `LEGACY_early_exploratory_figure_drafts.ipynb` | `009_figure_plots.ipynb` | Early, informally-titled exploratory figure drafts (markdown includes joke commentary, e.g. "if I HAD A CLUE"), superseded by `14_thesis_figures_main_panels.ipynb`. |
| `LEGACY_volcano_plot_first_draft.ipynb` | `010_volcano_plots.ipynb` | First attempt at the Figure 7 volcano plot, no reusable plotting function; superseded by `15_thesis_figure7_volcano_plot.ipynb` ("replots"). |
| `LEGACY_alternate_figure_draft_CandidateAssociationScore.ipynb` | `016_figure_plotting_post_crissi.ipynb` | Uses its own figure numbering and a differently-named score (`CandidateAssociationScore` rather than `CandidateResistanceScore`), and a "209-cell matched core" rather than the current cluster-4-based matched group. Looks like an earlier chapter-structure iteration (filename suggests post-feedback-from-"Crissi") rather than a pure dead end — **worth a second look** in case any panel (particularly its eRegulon network figure) is preferred over the current one. |
| `LEGACY_duplicate_corrected_downstream_reanalysis_draft.ipynb` | `ASPC1_SUIT2_final_corrected_downstream_reanalysis.ipynb` | Shorter, earlier version of what became `11_corrected_downstream_reanalysis_matched_core.ipynb`. An exact byte-for-byte duplicate of this file (`... (1).ipynb`) was not carried over. |
| `LEGACY_alternate_sensitivity_analysis_draft.ipynb` | `candidateresistancescore_sensitivity_analysis.ipynb` | Earlier/alternate version of the sensitivity analysis (gene-level only, different framing: "rank stability of consensus-leading candidates"). Does not match the plot titles of the figures actually embedded in the thesis chapter — `13_candidate_and_TF_sensitivity_analysis_FINAL.ipynb` does. |
| `LEGACY_figure_plotting_draft_predecessor.ipynb` | `Untitled3.ipynb` | Near-duplicate precursor to `14_thesis_figures_main_panels.ipynb` — same figure titles, earlier/rougher implementation. |
| `LEGACY_figure5_marker_gene_diagnostic.ipynb` | `Untitled4.ipynb` | Standalone diagnostic auditing whether marker genes named in the chapter text actually exist in `adata.var_names`/`.raw.var_names`, used to fix the Figure 5 marker dot plot. Kept for provenance of that fix rather than as a source of any current figure. |

## Status note (December 2026)

`working/` was assembled in July 2026. The Chapter 3 analysis was then corrected (HVG feature set, August 2026), which replaced the original matched population with the corrected 363-cell population. Final Chapter 3 tiers, tables and figures come from `chapter3_final/`; `working/` 11–15 are kept as the pre-correction record.

## chapter3_final/

| File | What it does |
|---|---|
| `019_corrected_HVG_reanalysis_and_candidate_rescoring.ipynb` | Corrected-HVG rerun: fixed-membership rescore, then reclustering/Harmony, identifying the corrected 363-cell population and its 40-run stability audit. |
| `020_corrected_HVG_final_candidate_integration_and_figures.ipynb` | Final candidate integration on the corrected population: 28-specification gene sweep, tier evidence matrix, global–aligned rank summary. Source of the final Chapter 3 tiers. |
| `021_ASPC1_CDKN2A_CDKN2B_locus_check.ipynb` | CDKN2A/CDKN2B/MTAP locus check from CCLE expression and the study's own RNA and ATAC data. |
| `022_technical_replicate_holdout.ipynb` | Applies the fixed library-1 model to the library-2 (`_2`) technical replicates. |
| `ccle_candidate_direction_check.py`, `ccle_candidate_direction_check_run.ipynb` | Precommitted check that DepMap/CCLE AsPC-1 and SUIT-2 reproduce the candidate directions (script and executed run). |
| `GDSC_external_support.ipynb` | Candidate expression vs gemcitabine response in GDSC1/GDSC2 (release 8.4) and CTRPv2. |
| `oflanagan_signatures_cell_lines.ipynb` | Dissociation-stress sensitivity check (O'Flanagan signature) on the full-gene object. |
| `TF_expression_concordance_fullgene_fix.ipynb` | TF expression vs eRegulon activity rebuilt on the full 38,606-gene object; superseded for the thesis by `Section9_rebuild_corrected363.ipynb`. |
| `Section9_rebuild_corrected363.ipynb` | TF expression/activity concordance on the corrected 363-cell population. |
| `Figure3_7_TF_concordance_corrected363.ipynb`, `Figure3_7_TF_concordance_printsize.ipynb` | Figure 3.7, with a 48/50 consistency gate; the print-size version is the one in the thesis. |
| `023_chapter3_final_figures.ipynb`, `023b_chapter3_figures_printsize.ipynb` | Figures 3.3, 3.4, 3.8, 3.9A and 3.9B from saved outputs, with gates on tiers, frequencies and population counts; 023b is the print-size version used in the thesis. |
| `Figure3_2_landscape_run.ipynb` | Executed run of `figures/Figure3_2_landscape.py` (Figure 3.2). |

## organoid/

| File | What it does |
|---|---|
| `combining_primary_metastasis.ipynb` | Combines C25 and 06A: union of the two libraries' Cell Ranger ARC peaks (106,359 regions; 104,941 after blacklist removal), RNA and ATAC processing, Figure 4.1 embeddings. |
| `LDA_Allocation_organoid_combined.ipynb` | pycisTopic topic-model sweeps; the retained model comes from the [2, 4, 10, 16, 32, 48] sweep. |
| `saving_LDA_allocation_object.ipynb` | Evaluates the models on four metrics and retains the 32-topic model. |
| `Topic_binarisation_DAR_and_motif_enrichment.ipynb` | Otsu and top-3,000 topic binarisation, per-organoid DARs, region sets for SCENIC+. |
| `01_scenicplus_regulon_activity_primary_vs_metastasis.ipynb` | eRegulon activity, primary (C25) vs metastasis (06A). |
| `02_scenicplus_metastasis_region_annotation.ipynb` | Annotation of metastasis-associated regions. |
| `03_organoid_sensitivity_analysis.ipynb` | Confound and sensitivity analyses. |
| `04_rebuilding_downstream_candidate_tables_robust_set.ipynb` | Rebuilds the downstream candidate tables on the depth-robust set. |
| `organoid_tables_and_figure_inputs.ipynb` | Produces Table 4.2 and the Figure 4.3/4.4 input tables; `make_organoid_tables.py` is the later scripted version. |
| `make_organoid_tables.py` | Writes the thesis tables and tidy TSVs from the sensitivity and depth-robust outputs. |
| `Figures_4_3and_4_4_and_4_5_and_4_6.ipynb` | Figures 4.3–4.6. |
| `figures_4_4_and_4_6_printsize_run.ipynb` | Print-size Figures 4.4 and 4.6 (the versions in the thesis). |
| `figure_plotting_organoids_thesis.ipynb` | Remaining Chapter 4 figure panels. |
| `supplementary_unintegrated_umap_run.ipynb` | Supplementary organoid UMAP. |

## legacy/ (additions)

| File | Why it's here |
|---|---|
| `017_figure_plotting_volcano_and_re_creation_of_old_order.ipynb`, `018_final_candidate_figures.ipynb` | Chapter 3 figure notebooks from before the HVG correction; superseded by `chapter3_final/020` and `023`/`023b`. |
