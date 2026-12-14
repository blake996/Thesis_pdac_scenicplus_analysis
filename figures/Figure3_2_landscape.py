"""
Figure 3.2 -- RNA and ATAC landscape of AsPC-1 and SUIT-2, side by side at print width.

Run from the folder that contains scenicplus_ASPC1_SUIT2/ (the folder of
Combining_aspc1_1_suit2_1.ipynb), in the scenicplus conda environment:

    python Figure3_2_landscape.py

Writes Figure3_2_landscape.pdf (points rasterised at 300 dpi, text vector) and a
300-dpi PNG. Nothing in scenicplus_ASPC1_SUIT2/ is modified.
"""
from pathlib import Path

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUTDIR = Path("scenicplus_ASPC1_SUIT2")
RNA_H5AD = OUTDIR / "ASPC1_SUIT2_rna_harmony_umap.h5ad"   # written by cell 20, if its last lines ran
ATAC_H5AD = OUTDIR / "ASPC1_SUIT2_atac_lsi_umap.h5ad"     # written by cell 23
MUDATA = OUTDIR / "ASPC1_SUIT2.mudata.h5mu"
FIG_OUT = Path("Figure3_2_landscape")

LABELS = {"ASPC1": "AsPC-1", "SUIT2": "SUIT-2"}
COLOURS = {"ASPC1": "#1f77b4", "SUIT2": "#ff7f0e"}  # scanpy defaults, same as the original panels
TEXT_WIDTH_IN = 6.3                                  # thesis text block is 6.33 in


def rna_harmony_umap():
    """Return (umap_xy, sample) for the Harmony RNA embedding of Figure 3.2A."""
    import scanpy as sc
    if RNA_H5AD.exists():
        a = sc.read_h5ad(RNA_H5AD)
        print(f"RNA: loaded {RNA_H5AD}")
    else:
        # Cell 20's save step never ran (KeyError on 'n_genes_by_counts' just above it),
        # so recompute with exactly the same steps and parameters.
        import mudata as md
        import scanpy.external as sce
        import scipy.sparse as sp
        print(f"RNA: {RNA_H5AD} not found; recomputing as in notebook cell 20")
        a = md.read_h5mu(MUDATA).mod["rna"].copy()
        a.X = a.layers["counts"].copy()
        tot = np.asarray(a.X.sum(axis=1)).ravel()
        a = a[tot > 0].copy()
        sc.pp.highly_variable_genes(a, n_top_genes=4000, flavor="seurat_v3", batch_key="sample")
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
        if sp.issparse(a.X):
            a.X = a.X.astype(np.float32)
            a.X.data[~np.isfinite(a.X.data)] = 0.0
        sc.tl.pca(a, n_comps=50, use_highly_variable=True)
        sce.pp.harmony_integrate(a, key="sample")
        sc.pp.neighbors(a, use_rep="X_pca_harmony", n_neighbors=20, n_pcs=30)
        sc.tl.umap(a)
    return np.asarray(a.obsm["X_umap"]), np.asarray(a.obs["sample"].astype(str))


def atac_lsi_umap():
    """Return (umap_xy, sample) for the ATAC LSI embedding of Figure 3.2B."""
    import scanpy as sc
    a = sc.read_h5ad(ATAC_H5AD)
    print(f"ATAC: loaded {ATAC_H5AD}")
    return np.asarray(a.obsm["X_umap"]), np.asarray(a.obs["sample"].astype(str))


def plot(rna, atac, out=FIG_OUT, seed=0):
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.size": 8, "axes.titlesize": 9,
        "axes.labelsize": 8, "legend.fontsize": 8, "pdf.fonttype": 42,
    })
    rng = np.random.default_rng(seed)
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_WIDTH_IN, 3.1), constrained_layout=True)
    panels = [(axes[0], rna, "A", "RNA (Harmony-integrated on sample)"),
              (axes[1], atac, "B", "ATAC (latent semantic indexing)")]
    for ax, (xy, sample), letter, title in panels:
        unknown = set(sample) - set(COLOURS)
        assert not unknown, f"unexpected sample labels: {unknown}"
        order = rng.permutation(len(sample))   # random draw order: neither line hides the other
        ax.scatter(xy[order, 0], xy[order, 1], c=[COLOURS[s] for s in sample[order]],
                   s=1.2, linewidths=0, rasterized=True)
        ax.set_title(title)
        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        ax.set_xticks([]); ax.set_yticks([])
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.text(-0.06, 1.02, letter, transform=ax.transAxes, fontsize=11,
                fontweight="bold", ha="right", va="bottom")
        counts = {k: int((sample == k).sum()) for k in COLOURS}
        print(f"Panel {letter}: " + ", ".join(f"{LABELS[k]} {v:,}" for k, v in counts.items()))
    n_rna = {k: int((rna[1] == k).sum()) for k in COLOURS}
    handles = [Line2D([], [], marker="o", ls="", color=COLOURS[k], markersize=5,
                      label=f"{LABELS[k]} ({n_rna[k]:,} cells)") for k in COLOURS]
    fig.legend(handles=handles, loc="outside lower center", ncol=2, frameon=False)
    fig.savefig(Path(out).with_suffix(".pdf"), dpi=300)
    fig.savefig(Path(out).with_suffix(".png"), dpi=300)
    print(f"Saved {Path(out).with_suffix('.pdf')} and .png")


if __name__ == "__main__":
    plot(rna_harmony_umap(), atac_lsi_umap())
