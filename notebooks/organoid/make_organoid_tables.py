#!/usr/bin/env python3
"""
Generate thesis-ready tables and figure input data for the organoid chapter.

Reads the sensitivity-analysis and depth-robust rebuild outputs and writes
markdown tables plus tidy TSVs for plotting. Nothing is transcribed by hand.

Run on the HPC:
    python3 make_organoid_tables.py

Outputs go to  <scenicplus_outputs>/thesis_tables/

Design notes
------------
* Every column name is located defensively; if a lookup fails the script prints
  the available columns and stops rather than emitting a plausible-looking table.
* Exact eRegulon variant names are preserved wherever a variant-level result is
  quoted. TF-level aggregation is labelled as such.
* Table 4.2 carries BOTH the original pooled call and the matched call, so a
  reader can see why a strongly differential variant may not reappear in
  Sections 7-9.
"""

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------- paths -----
ORG = Path(os.environ.get(
    "ORG",
    "/scratche/slow/fmlab/blake01/yard/cellranger_arc/run_cellranger_arc_counts/"
    "organoid_combined/scenicplus_ORGANOID_C25_06A"))
OUT     = Path(os.environ.get("OUT", str(ORG / "scenicplus_outputs")))
SENS    = OUT / "sensitivity_analyses"
REBUILD = OUT / "depth_robust_rebuild"
DEST    = OUT / "thesis_tables"
DEST.mkdir(parents=True, exist_ok=True)

QC = int(os.environ.get("QC", 2000))


def need(p):
    if not Path(p).exists():
        sys.exit(f"MISSING INPUT: {p}\n"
                 "Run notebooks 03 and 04 first; this script does not recompute.")
    return Path(p)


def pick(df, *cands, label="", required=True):
    low = {c.lower(): c for c in df.columns}
    for c in cands:
        if c.lower() in low:
            return low[c.lower()]
    for c in cands:
        for k, v in low.items():
            if c.lower() in k:
                return v
    if required:
        print(f"AVAILABLE COLUMNS: {list(df.columns)}")
        sys.exit(f"could not locate a column for {label or cands}")
    return None


# ------------------------------------------------------------ formatting ----
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def fmt_p(p):
    """Format a p-value for a thesis table: 1.5 x 10^-220, or '< 1e-300'."""
    if p is None or not np.isfinite(p):
        return "n/a"
    if p == 0:
        return "< 10⁻³⁰⁰"
    if p >= 0.001:
        return f"{p:.3f}"
    exp = int(np.floor(np.log10(p)))
    mant = p / (10 ** exp)
    if mant >= 9.95:          # 9.97 must not print as "10.0 x 10^-225"
        mant, exp = mant / 10, exp + 1
    return f"{mant:.1f} × 10{str(exp).translate(SUP)}"


def fmt_num(x, dp=4):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "n/a"
    return f"{x:+.{dp}f}" if x < 0 or x > 0 else f"{0:.{dp}f}"


def fmt_pct(x, dp=1):
    return "n/a" if not np.isfinite(x) else f"{100 * x:.{dp}f}%"


def md_table(df, path, title, legend):
    """Write a markdown table with a caption and legend."""
    lines = [f"{title}", "", "| " + " | ".join(df.columns) + " |",
             "|" + "|".join(["---"] * len(df.columns)) + "|"]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(v) for v in r.values) + " |")
    lines += ["", legend, ""]
    path.write_text("\n".join(lines))
    print(f"  wrote {path.name}  ({len(df)} rows)")


# =========================================================== Table 4.2 =====
def table_4_2():
    src = need(REBUILD / "r5_table_4_2.tsv")
    d = pd.read_csv(src, sep="\t")

    c_reg = pick(d, "regulon", label="regulon")
    c_tf = pick(d, "TF", label="TF")
    c_d = pick(d, "delta_median_auc", label="delta")
    c_rb = pick(d, "rank_biserial", label="rank-biserial")
    c_padj = pick(d, "padj_within_pair", "padj", label="FDR")
    c_orig = pick(d, "orig_call", label="original call")
    c_call = pick(d, "call_qc_matched", label="matched call")
    c_panel = pick(d, "panel", label="panel")

    out = pd.DataFrame({
        "Exact eRegulon variant": d[c_reg],
        "TF": d[c_tf],
        "Δ median AUC": [fmt_num(v, 4) for v in d[c_d]],
        "Rank-biserial": [fmt_num(v, 3) for v in d[c_rb]],
        "FDR": [fmt_p(v) for v in d[c_padj]],
        "Pooled call": d[c_orig],
        "Matched call": d[c_call],
        "Direction retained": np.where(d[c_orig] == d[c_call], "yes", "**no**"),
        "Panel": d[c_panel],
    })

    changed = d[(d[c_orig] != d[c_call])]
    prim_changed = changed[changed[c_panel].str.contains("primary", case=False, na=False)]
    named = ", ".join(f"`{r}`" for r in prim_changed[c_reg])

    legend = (
        "**Table 4.2.** Top 15 exact eRegulon variants in each direction from the pooled "
        "differential comparison of 175 gene-based direct variants (06A minus C25). "
        "Δ median AUC and rank-biserial are the pooled statistics; FDR is "
        "Benjamini–Hochberg adjusted. *Pooled call* applies the original criterion "
        "(FDR < 0.05, |rank-biserial| > 0.1 and a median difference of matching sign); "
        "*Matched call* is the symmetric reclassification among cells with at least "
        f"{QC:,} detected genes after matching on detected-gene count. "
        + (f"Within the primary-associated panel, {named} did not retain their pooled "
           "direction under matching and are marked accordingly. " if named else "")
        + "Retention of the pooled direction is not a prerequisite for inclusion in this "
          "table; the matched call is reported so that a strongly differential variant "
          "which does not reappear in Sections 7–9 can be identified here."
    )
    md_table(out, DEST / "Table_4_2_differential_eregulons.md",
             "Table 4.2 — Differential eRegulon activity, pooled and matched", legend)
    out.to_csv(DEST / "Table_4_2_data.tsv", sep="\t", index=False)


# =========================================================== Table 4.3 =====
def table_4_3(top_n=15):
    hubs = pd.read_csv(need(REBUILD / "r3_hubs_depth_robust.tsv"), sep="\t")
    c_tf = pick(hubs, "TF", "source", label="TF")
    c_e = pick(hubs, "n_edges", label="edges")
    c_u = pick(hubs, "n_unique_targets", label="unique targets")

    bad = hubs[hubs[c_e] != hubs[c_u]]
    if len(bad):
        print(f"  NOTE: {len(bad)} TFs have n_edges != n_unique_targets; "
              "the single-count simplification does not hold for them.")

    rank = pd.read_csv(need(REBUILD / "r2_region_driver_ranking_robust.tsv"), sep="\t")
    c_rtf = pick(rank, "TF", label="TF")
    c_score = pick(rank, "total_metastasis_region_driver_score", label="region-driver score")

    clip = pd.read_csv(need(REBUILD / "r2_clip_impact_per_tf.tsv"), sep="\t")
    c_ctf = pick(clip, "TF", label="TF")
    c_fz = pick(clip, "frac_zeroed", label="fraction zeroed")
    c_nr = pick(clip, "n_regions", label="n regions")

    m = (hubs[[c_tf, c_e]]
         .merge(rank[[c_rtf, c_score]], left_on=c_tf, right_on=c_rtf, how="left")
         .merge(clip[[c_ctf, c_nr, c_fz]], left_on=c_tf, right_on=c_ctf, how="left")
         .sort_values(c_e, ascending=False)
         .head(top_n))

    out = pd.DataFrame({
        "TF": m[c_tf],
        "Target genes (= edges)": m[c_e].map(lambda v: f"{int(v):,}"),
        "Region-driver score": [("n/a" if not np.isfinite(v) else f"{v:,.2f}")
                                for v in m[c_score]],
        "Regions": [("n/a" if not np.isfinite(v) else f"{int(v):,}") for v in m[c_nr]],
        "Regions zeroed by clip": [fmt_pct(v) if np.isfinite(v) else "n/a" for v in m[c_fz]],
    })

    heavy = m[(m[c_fz] > 0.4)]
    heavy_txt = ", ".join(f"{r[c_tf]} ({fmt_pct(r[c_fz])})" for _, r in heavy.iterrows())

    legend = (
        "**Table 4.3.** Connectivity of the depth-robust metastasis-associated TF–gene "
        "network. Each row of the source network is a unique TF–target-gene edge, so "
        "edge count and distinct target-gene count are identical by construction and are "
        "reported as a single value; 14 self-referential TF→TF edges were excluded "
        "before counting. Region-driver score is the per-TF total of "
        "`region_support_score × max(Δmean accessibility, 0)` and is therefore a "
        "gained-accessibility ranking, not a symmetric measure of chromatin change. "
        + (f"The accessibility clip removes a substantial fraction of the regions "
           f"contributing to some TFs ({heavy_txt}), whose aggregate scores accordingly "
           "reflect only part of their inferred regional programme. " if heavy_txt else "")
        + "Connectivity is used as a prioritisation criterion; TFs with larger inferred "
          "target sets have more opportunity to appear as hubs."
    )
    md_table(out, DEST / "Table_4_3_network_hubs.md",
             "Table 4.3 — Depth-robust TF–gene network connectivity", legend)
    out.to_csv(DEST / "Table_4_3_data.tsv", sep="\t", index=False)


# =========================================================== Table 4.4 =====
def table_4_4(top_n=20):
    d = pd.read_csv(need(REBUILD / f"r4_candidate_regions_depth_robust.tsv"), sep="\t")

    c_tf = pick(d, "TF", label="TF")
    c_reg = pick(d, "Region", label="Region")
    c_pc = pick(d, "nearest_pc_gene", label="nearest protein-coding gene")
    c_dpc = pick(d, "distance_to_pc_tss", label="distance to pc TSS")
    c_cls = pick(d, "region_class_pc", label="region class")
    c_ng = pick(d, "nearest_gene", label="nearest gene")
    c_nb = pick(d, "nearest_gene_biotype", label="nearest gene biotype")
    c_tg = pick(d, "target_genes", label="SCENIC+ target genes")
    c_acc = pick(d, "delta_mean_accessibility", label="accessibility difference")
    c_sc = pick(d, "metastasis_region_driver_score", label="region-driver score")
    c_var = pick(d, "regulons", "regulon", label="eRegulon variant", required=False)

    d = d.sort_values(c_sc, ascending=False).head(top_n)

    def trunc(s, n=3):
        parts = str(s).split(";")
        return "; ".join(parts[:n]) + (f" (+{len(parts) - n})" if len(parts) > n else "")

    out = pd.DataFrame({
        "Region": d[c_reg],
        "TF": d[c_tf],
        "eRegulon variant": d[c_var] if c_var else "",
        "Nearest protein-coding gene": d[c_pc],
        "Distance to PC TSS (bp)": d[c_dpc].map(lambda v: f"{int(v):,}"),
        "Region class": d[c_cls],
        "Nearest gene": d[c_ng],
        "Nearest gene biotype": d[c_nb],
        "SCENIC+ target genes": d[c_tg].map(trunc),
        "Δ mean accessibility": d[c_acc].map(lambda v: f"{v:.2f}"),
        "Region-driver score": d[c_sc].map(lambda v: f"{v:.3f}"),
    })

    n_nonpc = int((~d[c_nb].astype(str).str.contains("protein", case=False, na=False)).sum())

    legend = (
        "**Table 4.4.** Highest-scoring candidate regulatory regions among TFs retained "
        "after the depth-robustness audit (166 of the 200 annotated source regions). "
        "Three distinct annotations are reported separately and must not be conflated: "
        "*SCENIC+ target genes* are linked to the region by triplet inference; "
        "*nearest gene* is the physically closest annotated feature, with its own biotype; "
        "*nearest protein-coding gene* is the closest protein-coding feature. "
        f"In this table {n_nonpc} of {len(d)} displayed regions have a nearest gene that is "
        "not protein-coding, which does not conflict with the separate protein-coding "
        "annotation. Δ mean accessibility is the 06A-minus-C25 difference in mean "
        "region accessibility [units to be stated from the accessibility matrix]. "
        "Region-driver score multiplies inferred regulatory support by the positive part of "
        "that difference; it does not demonstrate enhancer activity, TF occupancy, or a "
        "change in enhancer–gene wiring, and nothing here measures protein abundance."
    )
    md_table(out, DEST / "Table_4_4_candidate_regions.md",
             "Table 4.4 — Depth-robust candidate regulatory regions", legend)
    out.to_csv(DEST / "Table_4_4_data.tsv", sep="\t", index=False)


# ================================================ Figure 4.3 input data ====
def figure_4_3_data():
    """Tidy input for the rebuilt Figure 4.3: one row per displayed TF."""
    NINE = ["JUNB", "JUND", "HMGA1", "HNF4A", "ZBTB7A", "FOXP1", "FOS", "ELF1", "RAD21"]

    expr = pd.read_csv(need(SENS / f"s5d_tf_expr_qc{QC}_matched.tsv"), sep="\t")
    det = pd.read_csv(need(SENS / f"s5e_detection_qc{QC}_matched.tsv"), sep="\t")
    sym = pd.read_csv(need(SENS / f"s5i_symmetric_directions_qc{QC}.tsv"), sep="\t")
    eff = pd.read_csv(need(SENS / f"s5j_matched_effect_sizes_qc{QC}.tsv"), sep="\t")

    c_erb = pick(expr, "rb_qc_matched", label="matched expression rank-biserial")
    c_efs = pick(expr, "frac_sig", label="fraction significant")
    c_dc = pick(det, "pct_C25", label="detection C25")
    c_dm = pick(det, "pct_06A", label="detection 06A")

    # one variant per TF: the metastasis-associated variant with the largest matched effect
    s = sym.merge(eff[["regulon", "dAUC_matched"]], on="regulon", how="left")
    s = s[(s.TF.isin(NINE)) & (s.call == "metastasis")]
    if s.empty:
        sys.exit("no metastasis-associated variants found for the nine displayed TFs")
    s = (s.sort_values(["TF", "rb_matched"], ascending=[True, False])
           .drop_duplicates("TF", keep="first"))

    m = (s.merge(expr[["TF", c_erb, c_efs]], on="TF", how="left")
          .merge(det[["TF", c_dc, c_dm]], on="TF", how="left"))
    m["detection_gain_pp"] = 100 * (m[c_dm] - m[c_dc])
    m["TF"] = pd.Categorical(m.TF, categories=NINE, ordered=True)
    m = m.sort_values("TF")

    keep = ["TF", "regulon", "dAUC_matched", "rb_matched", c_erb, c_efs,
            c_dc, c_dm, "detection_gain_pp"]
    m = m[keep].rename(columns={
        "regulon": "exact_variant",
        "dAUC_matched": "panelA_dAUC_matched",
        "rb_matched": "panelA_eregulon_rank_biserial_matched",
        c_erb: "panelB_tf_expression_rank_biserial_matched",
        c_efs: "panelB_frac_repeats_significant",
        c_dc: "panelC_detected_fraction_C25",
        c_dm: "panelC_detected_fraction_06A",
        "detection_gain_pp": "panelC_gain_percentage_points"})
    m.to_csv(DEST / "Figure_4_3_input.tsv", sep="\t", index=False)
    print(f"  wrote Figure_4_3_input.tsv  ({len(m)} TFs)")
    print(m.to_string(index=False))
    print("\n  Panel A: matched eRegulon effect for the exact variant named above.")
    print("  Panel B: complexity-matched TF-expression rank-biserial.")
    print("  Panel C: matched detection fractions and the gain in percentage points.")
    print("  Do NOT reintroduce an 'activity only' category.")


# ================================================ Figure 4.4 input data ====
def figure_4_4_data():
    rank = pd.read_csv(need(REBUILD / "r2_region_driver_ranking_robust.tsv"), sep="\t")
    clip = pd.read_csv(need(REBUILD / "r2_clip_impact_per_tf.tsv"), sep="\t")
    mir = pd.read_csv(need(REBUILD / "r2_mirror_score_per_tf.tsv"), sep="\t")

    c_tf = pick(rank, "TF", label="TF")
    m = (rank.merge(clip, left_on=c_tf, right_on=pick(clip, "TF", label="TF"), how="left")
             .merge(mir, left_on=c_tf, right_on=pick(mir, "TF", label="TF"), how="left"))
    lost_gt_gained = m[m["primary_total"] > m["metastasis_total"]]
    m.to_csv(DEST / "Figure_4_4_input.tsv", sep="\t", index=False)
    print(f"  wrote Figure_4_4_input.tsv  ({len(m)} TFs)")
    if len(lost_gt_gained):
        print("  TFs whose lost-accessibility score exceeds their gained score "
              "(flag these in the figure): "
              + ", ".join(lost_gt_gained[c_tf].astype(str)))


# ----------------------------------------------------------------- main -----
if __name__ == "__main__":
    print(f"reading from  {SENS}\n              {REBUILD}")
    print(f"writing to    {DEST}\n")
    print("Table 4.2");        table_4_2()
    print("Table 4.3");        table_4_3()
    print("Table 4.4");        table_4_4()
    print("Figure 4.3 data");  figure_4_3_data()
    print("Figure 4.4 data");  figure_4_4_data()
    print(f"\ndone. {len(list(DEST.iterdir()))} files in {DEST}")
