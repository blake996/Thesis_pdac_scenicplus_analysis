# Chapter 5: audit of the recovered GEO analysis

**Source.** The Claude Science export `69c4f3de_2026-10-08T12-11-41.json`, session "Map Recent Pancreatic Cancer Literature" (agent OPERON).
- It started on 10 Sep. The GEO work ran on 10–11 Sep, and the write-up was finished on 18 Sep.
- Everything ran in the Claude Science sandbox (environment `geo-validation`), not on the cluster. That is why the cluster search found nothing.
- The export holds every executed code cell and its printed output. It does not hold the artifact files themselves; those are still downloadable from the Claude Science project.

Cell numbers `[n]` below refer to `GEO_full_tool_log_cells_53-281.txt`, which is in this folder.

**Recovered code (in this folder).**
- `GEO_validation_final_pipeline_RECOVERED.py`: the final rebuild, verbatim, in execution order (cells [213]–[277], 51 cells). Each cell carries the output it printed at the time. It parses as Python; it has not been re-run.
- `GEO_full_tool_log_cells_53-281.txt`: the full GEO-phase log, covering all tools and all versions, including superseded ones.

**The numbers reproduce.**
- RNA side: "FINAL, internally-consistent (single null definition, all 120 TFs): 20/120 survive FDR<0.05" [257].
- ATAC side: "73/120 TFs survive FDR<0.05" [275].
- Overlap: 20/20, hypergeometric p = 1.46e-05 [276]–[277].

---

## Q1. Which eRegulon tables? The cell-line ones. Resolved.

You uploaded all four tables as attachments: `eRegulon_direct_cell_lines.tsv`, `eRegulons_extended_cell_lines.tsv` and the two organoid tables. The genome-wide analysis loads only the cell-line pair [215]:

```python
"cellline_direct": host.artifact_path("5dd5c7d9-…"),   # eRegulon_direct_cell_lines.tsv
"cellline_extended": host.artifact_path("b132c596-…"), # eRegulons_extended_cell_lines.tsv
cl_all = pd.concat([cl["cellline_direct"], cl["cellline_extended"]], ignore_index=True)
```

Two cross-checks confirm these are the Chapter 3 outputs:
- The extended table contains `KLF12_extended_-/+_(20g)` with PDZK1IP1 among its 20 genes [71]–[72].
- Every one of its rows has `regulation = -1` [72].

The organoid tables appear only in the early candidate-gene triplet check [77]–[88]. They were not used in the 120-TF result.

## Q2. How were TF target sets built? Pooled per TF. Resolved.

[217]–[218]:
- Direct and extended tables are concatenated.
- Rows are collapsed to unique TF–gene pairs with `groupby(["TF","Gene"])`, taking `regulation=("regulation","first")`.
- Only `regulation == 1` pairs are kept: **43,695 positive TF–gene pairs across 120 TFs.**

So each TF's RNA-side target set is the union of all its positive-regulation variants, direct and extended. No variant-level analysis was attempted, and no reason for pooling is recorded.

For the thesis, say plainly that the unit is the TF, that positive TF→gene links were pooled across variants, and that this departs from the exact-variant convention used everywhere else.

`regulation` is the SCENIC+ TF-to-gene sign: 106,280 edges are +1 and 228 are −1 [132]. The 131 negative TF–gene pairs belong to just four TFs: KLF2 (69), HNF1B (22), KLF12 (22) and KLF4 (18) [146]. None of them were matched-null tested.

## Q3. KLF12. Resolved, and one of my earlier points needs correcting.

**Which variants were tested.** The cell-line tables contain four KLF12 variants: `KLF12_direct_+/+`, `KLF12_direct_-/+`, `KLF12_extended_+/+` and `KLF12_extended_-/+` [70].
- The matched-null KLF12 result covers **329 positive TF–gene pairs** (RNA: Δ −4.68 pp, q = 1.0) and **341 region–gene pairs** (ATAC: Δ +13.98 pp, q = 0.0003) [291]. These come from the two `+/+` variants.
- The candidate-anchoring `KLF12_extended_-/+_(20g)` variant is among the 22 negative KLF12 pairs that were **never matched-null tested**.

My reconciliation list (A5) was right on this point.

**Correction to my A5.** I said §3.5's "direction-reversal" reading was backwards. It wasn't. Earlier in the session the four candidate edges were tested directly, once the KLF12→KCNE3 mapping bug had been fixed [114].
- Predicted TF–gene ρ in the cell lines: −0.21 to −0.25 (repressive).
- In the 35 tumours, the KLF12 transcript correlated **weakly positively** with its targets:

| Target | ρ in tumours | p |
|---|---|---|
| PRSS21 | 0.19 | 0.26 |
| PDZK1IP1 | 0.26 | 0.14 |
| KLK11 | 0.08 | 0.65 |
| PTGIS | 0.18 | 0.29 |

So the sign is opposite to the prediction and none of the four is significant. That is a reversal, though an unadjusted four-gene check and not a matched-null result. The real problem with §3.5 is that it puts this reversal in the same sentence as a matched-null statistic that comes from different variants.

The region→gene correlations for these candidate edges were mostly in the predicted (positive) direction. Several were nominally significant: the PDZK1IP1 region ρ = 0.46 (p = 0.005), and two KLK11 regions ρ = 0.38 and 0.41 (p = 0.02 and 0.01) [88]. These are uncorrected.

**What §3.5 can say.** The candidate-linked `-/+` variant was not part of the matched-null test. In an unadjusted check of the four candidate edges, the KLF12 transcript showed weak, non-significant positive correlations with PDZK1IP1, PRSS21, KLK11 and PTGIS, opposite in sign to the repressive prediction. KLF12's positive-regulation programmes are reported separately at TF level. Then drop KLF12 as a featured result, as agreed.

## Q4. Regulator list and null construction

**The 120 "TFs".** These are every TF present in the cell-line SCENIC+ tables that mapped to an Ensembl ID and had at least one region matched to a GSE124229 peak. That gives 106,508 triplets and 120 TFs [217].

UBE2K, RAD21, SMARCC1, CHD1 and BRCA1 are already in the SCENIC+ output; the GEO analysis didn't add them. UBE2K is the second-largest positive programme, with 2,505 pairs [146]. So the question of how they entered belongs to the SCENIC+ motif annotation. Chapter 5 should say so in one sentence. Chapter 3 may need the same caveat if any of them feature there.

**RNA-side null: sound as built** [220], [254]–[257].
- Each TF's own target set is used; there is no deduplication across TFs.
- Null genes are drawn genome-wide, matched on expression decile × detection quintile × variance quintile (49 occupied bins).
- The TF's whole target set is excluded from its own null pool.
- p = (k+1)/(B+1), with B = 2,000, and 8,000 near the threshold. One BH correction is applied across all 120 TFs.
- Concordance is ρ > 0 for links predicted positive, which matches the prediction.

**The 20/120 result stands** as a TF-level result for positive TF→gene links.

## The ATAC side does not stand as built

This goes beyond the null asymmetry I raised as B1. The code shows three separate problems in the final ATAC test [263]–[275].

**1. It ignores the predicted region→gene sign.**
- Most SCENIC+ region→gene links in the cell-line network are *negative*: at the unique-pair level, 12,461 are positive and 28,149 negative [148]; at the edge level, 24,309 positive and 82,199 negative [132].
- The final ATAC test takes `regulation == 1` (the TF→gene sign) as "positive-predicted" and scores concordance as `rho_obs > 0`. The `rho_R2G` sign is never used [263], [269]–[270].
- So for roughly 69% of tested pairs, a positive correlation in tumours counts as support when SCENIC+ predicted a negative relationship.
- The chapter's "40,584 unique positive-predicted and 147 negative-predicted region–gene pairs" mislabels the TF→gene sign as a region→gene prediction.
- An earlier sign-aware version of the same session showed the opposite picture: negatively predicted region→gene pairs were significantly *discordant* in tumours (−28.5 pp; 95% CI −56.4 to −13.1) [173]. That version used the unrestricted background later judged confounded on the RNA side, so it isn't a final result either.

**2. The null is not matched on distance to the target (confirms B1).**
- Each real link lies within 150 kb of its gene.
- Null peaks are drawn genome-wide, matched only on each peak's own nearest-TSS distance decile, mean and variance, then correlated with the real target gene [268]–[270].
- Nearby region–gene pairs have an advantage that has nothing to do with the TF.

**3. Region–gene pairs are assigned to TFs arbitrarily.**
- `pos_rg` is deduplicated with `drop_duplicates(subset=["Gene","Region"])` [263], which keeps only the first TF in table order.
- Each of the 40,584 pairs therefore counts for exactly one TF: the per-TF sizes sum to 40,584 (mean 338.2 × 120) [270].
- A TF's ATAC set is a slice of a partition, not its regulon. Hence sets as small as 6 pairs (ETS1, STAT1) [275].

**Consequence.**
- 73/120 is not evidence that SCENIC+'s region→gene links, or any TF's chromatin programme, hold in tumours.
- The 20/20 "dual-layer" overlap and its hypergeometric p rest on that test.
- The two layers also share target-gene expression vectors, so they aren't independent anyway.

Under the no-new-analysis rule, simplify the claim; don't repair the test.
- **Lead and stand on the RNA side** (20/120).
- **Remove the ATAC layer and the dual-layer overlap as evidence.** Report them only as a limitation that names the three problems above. A sign-aware, cis-matched, non-partitioned ATAC test is future work.

This also changes the thesis-level framing agreed on 24 Sep, which called the 20 TFs "RNA- and ATAC-supported" and the strongest cross-chapter result. They are RNA-supported at TF level only.

---

## What this does to the Chapter 5 edit spec (`Chapter5_reconciliation_list_2026-10-07.md`)

| Item | Status after audit |
|---|---|
| A5 KLF12 | Confirmed: wrong variant. The "reversal" wording was accurate (unadjusted, n.s.). Drop KLF12 as a featured result; use the wording in Q3. |
| A6 KLF12 in dual set | Confirmed wrong. Moot once the dual layer is removed. |
| A8 TF-level pooling | Confirmed: pooled across all positive-regulation variants, direct + extended. State it; no reason was recorded. |
| B1 ATAC null | Confirmed, and two further faults found (sign, partition). The ATAC layer is withdrawn as evidence, not just caveated. |
| B3 non-TFs | Resolved: they come from the SCENIC+ output itself. |
| B5 provenance | Resolved: cell-line tables. |
| §3.3, §3.4, Figures 2–3, the "dual-layer" title | Rewrite. §3.4 and the dual-layer figure leave the results. |
| Headline | "20 of 120 TF-level programmes show above-matched-null TF→target concordance in 35 untreated primary tumours." |

## Addendum (8 Oct): checked against the downloaded result files

Ryan downloaded the result files, now in `claude_science_artifacts/`. They confirm the audit:

- **RNA-side result reproduces.** `final_TF_shortlist_v9_single_consistent_null.csv` has 120 rows, with 20 at FDR < 0.05. They are the same 20 TFs with the same effect sizes; HMBOX1 is +17.77 pp across 60 targets. The check that larger regulons don't produce larger effects (regulon size vs effect size, ρ = 0.13, p ≈ 0.16) also reproduces.
- **KLF12 confirmed.** In the RNA table it has 329 pairs, Δ −4.68 pp, q = 1.0. In the ATAC table it has 341 pairs, Δ +13.98 pp.
- **The ATAC fault is confirmed with the actual data.** Rebuilding the final ATAC test's pair set from `genome_wide_validation_full_results.csv` gives exactly 40,584 pairs. Of these, **28,143 (69.3%) have a negative predicted region→gene sign.** In the tumours, 75.1% of those negatively predicted pairs correlate positively, against 67.0% of the positively predicted ones. So the test's "concordance" comes mostly from links SCENIC+ predicted the *opposite* way.
- **The ATAC split across TFs is confirmed.** Per-TF `n_pairs` in `atac_region_gene_matched_null_v1.csv` sum to exactly 40,584. Twenty-one TFs have 10 or fewer pairs, and one has a single pair.
- **One number in the current chapter is out of date.** §3.2 gives "SP3, Δ = 1.3 pp across 2,271 target genes", but the final v9 value is **1.63 pp**; 1.3 comes from an earlier version.
- **Figure.** The Overleaf `RNA-side result.png` is the v9 figure. It has no "tier" wording, but its title is a working title ("Final: 20/120 TFs… adaptive 2000–8000 iter"), and the colour bands have no legend. It can be re-plotted from the v9 CSV with no title and a band legend. That is re-plotting, not new analysis.

**Still worth downloading from Claude Science** (artifacts, for archiving with the thesis):
- `final_TF_shortlist_v9_single_consistent_null.csv`
- `genome_wide_validation_report_v9_FINAL.md`
- `atac_region_gene_matched_null_v1.csv`
- `GEO_validation_chapter_full_writeup.md`
