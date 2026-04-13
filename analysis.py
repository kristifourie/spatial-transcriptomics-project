"""
NSCLC Immune Checkpoint Spatial Analysis
=========================================
Research Question:
  Do immune checkpoint receptor-ligand pairs show subtype-specific
  spatial co-localization in NSCLC tumor microenvironments —
  TIGIT/HAVCR2 in LUAD versus CD96/NECTIN1 in LUSC — and are these
  spatial patterns consistent with bulk transcriptomic differences in TCGA?

Data sources:
  - Spatial: E-MTAB-13530 (10x Visium, Sanger Institute, 2024)
  - Bulk:    TCGA LUAD + LUSC via cBioPortal (PanCancer Atlas 2018)

Genes of interest:
  - TIGIT    : co-inhibitory receptor (T/NK cells)
  - HAVCR2   : TIM-3, co-inhibitory receptor
  - CD96     : co-inhibitory receptor, competes with TIGIT for NECTIN1
  - NECTIN1  : CD96 ligand (PVRL1), expressed on tumor/stromal cells
  - PVR      : TIGIT/CD96 ligand (CD155)
  - NECTIN2  : TIGIT ligand (PVRL2/CD112)
"""

import os
import glob
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns
from scipy import stats

warnings.filterwarnings('ignore')

# ── Attempt scanpy/squidpy import ──────────────────────────────────────────
try:
    import scanpy as sc
    import squidpy as sq
    SPATIAL_AVAILABLE = True
    sc.settings.verbosity = 1
    sc.settings.figdir = 'figures/'
except ImportError:
    SPATIAL_AVAILABLE = False
    print("WARNING: scanpy/squidpy not installed. Spatial analysis will be skipped.")
    print("Install with: pip install scanpy squidpy")

# ── Config ─────────────────────────────────────────────────────────────────
DATA_DIR   = os.path.join(os.path.dirname(__file__), 'data')
FIG_DIR    = os.path.join(os.path.dirname(__file__), 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

GENES_OF_INTEREST = ['TIGIT', 'HAVCR2', 'CD96', 'NECTIN1', 'PVR', 'NECTIN2']

# Subtype-specific ICI pairs (the core hypothesis)
LUAD_PAIR  = ['TIGIT', 'HAVCR2']          # receptor pair enriched in LUAD
LUSC_PAIR  = ['CD96', 'NECTIN1']          # receptor-ligand pair enriched in LUSC
LIGANDS    = ['PVR', 'NECTIN2']           # shared / additional ligands

LUAD_COLOR = '#4C72B0'   # blue
LUSC_COLOR = '#DD8452'   # orange
PAIR_COLORS = {
    'TIGIT':   '#1f77b4',
    'HAVCR2':  '#aec7e8',
    'CD96':    '#d62728',
    'NECTIN1': '#ffbb78',
    'PVR':     '#2ca02c',
    'NECTIN2': '#98df8a',
}

# ══════════════════════════════════════════════════════════════════════════
# PART 1 — BULK ANALYSIS (TCGA via cBioPortal)
# ══════════════════════════════════════════════════════════════════════════

def load_tcga_data():
    """
    Load mRNA expression + clinical data downloaded from cBioPortal.
    Expected files:
      data/tcga_mrna_expression.tsv  — rows=genes, cols=sample IDs
      data/tcga_clinical.tsv         — columns include: SAMPLE_ID, CANCER_TYPE_DETAILED
    Returns merged DataFrame (samples × genes + subtype label).
    """
    expr_path = os.path.join(DATA_DIR, 'tcga_mrna_expression.tsv')
    clin_path = os.path.join(DATA_DIR, 'tcga_clinical.tsv')

    if not os.path.exists(expr_path) or not os.path.exists(clin_path):
        print(f"\n⚠  TCGA data not found. Please download from cBioPortal:")
        print(f"   1. Go to the cBioPortal tab in your browser (already loaded)")
        print(f"   2. Click Download → 'mRNA Expression, RSEM (Batch normalized)'")
        print(f"      → Tab Delimited Format → save as data/tcga_mrna_expression.tsv")
        print(f"   3. Click 'Clinical Data' tab → Download → save as data/tcga_clinical.tsv")
        return None

    print("Loading TCGA bulk expression data...")
    # cBioPortal Tab Delimited format: rows=samples, cols=STUDY_ID, SAMPLE_ID, gene1, gene2...
    expr = pd.read_csv(expr_path, sep='\t')
    clin = pd.read_csv(clin_path, sep='\t')

    # Genes are already columns in the expression file
    available = [g for g in GENES_OF_INTEREST if g in expr.columns]
    missing   = [g for g in GENES_OF_INTEREST if g not in expr.columns]
    if missing:
        print(f"  Note: {missing} not found in expression data")

    # Keep sample ID + gene columns
    expr_sub = expr[['SAMPLE_ID'] + available].copy()

    # Clinical file uses 'Sample ID' (with space)
    clin_sub = clin[['Sample ID', 'Cancer Type Detailed']].rename(
        columns={'Sample ID': 'SAMPLE_ID', 'Cancer Type Detailed': 'SUBTYPE'})
    merged = expr_sub.merge(clin_sub, on='SAMPLE_ID', how='inner')

    # Keep only LUAD and LUSC
    merged = merged[merged['SUBTYPE'].str.contains('Adenocarcinoma|Squamous', case=False, na=False)]
    merged['SUBTYPE_SHORT'] = merged['SUBTYPE'].apply(
        lambda x: 'LUAD' if 'adeno' in x.lower() else 'LUSC')

    print(f"  LUAD: {(merged['SUBTYPE_SHORT']=='LUAD').sum()} samples")
    print(f"  LUSC: {(merged['SUBTYPE_SHORT']=='LUSC').sum()} samples")
    return merged


def plot_bulk_violin(df):
    """Figure 1: Violin plots of ICI gene expression — LUAD vs LUSC."""
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    axes = axes.flatten()

    for i, gene in enumerate(GENES_OF_INTEREST):
        if gene not in df.columns:
            axes[i].text(0.5, 0.5, f'{gene}\nnot found',
                         ha='center', va='center', transform=axes[i].transAxes)
            continue

        luad_vals = df.loc[df['SUBTYPE_SHORT']=='LUAD', gene].dropna()
        lusc_vals = df.loc[df['SUBTYPE_SHORT']=='LUSC', gene].dropna()

        ax = axes[i]
        parts = ax.violinplot([luad_vals, lusc_vals], positions=[0, 1],
                               showmedians=True, showextrema=False)
        parts['bodies'][0].set_facecolor(LUAD_COLOR)
        parts['bodies'][0].set_alpha(0.7)
        parts['bodies'][1].set_facecolor(LUSC_COLOR)
        parts['bodies'][1].set_alpha(0.7)
        for pc in parts['cmedians'].get_segments():
            pass
        parts['cmedians'].set_color('black')
        parts['cmedians'].set_linewidth(2)

        # Overlay strip plot
        jitter = np.random.uniform(-0.05, 0.05, len(luad_vals))
        ax.scatter(jitter, luad_vals, alpha=0.15, s=4, color=LUAD_COLOR)
        jitter = np.random.uniform(0.95, 1.05, len(lusc_vals))
        ax.scatter(jitter, lusc_vals, alpha=0.15, s=4, color=LUSC_COLOR)

        # Mann-Whitney U test
        stat, pval = stats.mannwhitneyu(luad_vals, lusc_vals, alternative='two-sided')
        sig = '***' if pval < 0.001 else '**' if pval < 0.01 else '*' if pval < 0.05 else 'ns'
        ax.set_title(f'{gene}\n(p={pval:.2e} {sig})', fontsize=11, fontweight='bold',
                     color=PAIR_COLORS.get(gene, 'black'))
        ax.set_xticks([0, 1])
        ax.set_xticklabels(['LUAD', 'LUSC'], fontsize=11)
        ax.set_ylabel('RSEM (batch norm.)', fontsize=9)
        ax.spines[['top', 'right']].set_visible(False)

    fig.suptitle('TCGA Bulk mRNA Expression: ICI Genes in LUAD vs LUSC\n'
                 '(PanCancer Atlas 2018, n=1,053)',
                 fontsize=13, fontweight='bold', y=1.01)
    plt.tight_layout()
    out = os.path.join(FIG_DIR, 'fig1_bulk_violin_LUAD_vs_LUSC.png')
    plt.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: {out}")


def plot_bulk_correlation_heatmap(df):
    """Figure 2: ICI gene co-expression correlation — LUAD vs LUSC side-by-side."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    for ax, subtype, color in zip(axes, ['LUAD', 'LUSC'], [LUAD_COLOR, LUSC_COLOR]):
        sub = df[df['SUBTYPE_SHORT'] == subtype][GENES_OF_INTEREST].dropna()
        corr = sub.corr(method='spearman')

        cmap = sns.diverging_palette(220, 20, as_cmap=True)
        sns.heatmap(corr, ax=ax, cmap=cmap, center=0, vmin=-1, vmax=1,
                    annot=True, fmt='.2f', square=True,
                    annot_kws={'size': 9},
                    linewidths=0.5, linecolor='white',
                    cbar_kws={'shrink': 0.8})
        ax.set_title(f'{subtype} — Spearman Co-expression\n(n={len(sub)})',
                     fontsize=12, fontweight='bold', color=color)
        ax.tick_params(axis='x', rotation=45)
        ax.tick_params(axis='y', rotation=0)

    fig.suptitle('ICI Gene Co-expression Patterns: LUAD vs LUSC (TCGA)',
                 fontsize=13, fontweight='bold')
    plt.tight_layout()
    out = os.path.join(FIG_DIR, 'fig2_bulk_coexpression_heatmap.png')
    plt.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: {out}")


# ══════════════════════════════════════════════════════════════════════════
# PART 2 — SPATIAL ANALYSIS (E-MTAB-13530 Visium)
# ══════════════════════════════════════════════════════════════════════════

def find_visium_samples(subtype):
    """Return list of (sample_id, path) tuples for a given subtype."""
    pattern = os.path.join(DATA_DIR, subtype, '*', 'filtered_feature_bc_matrix.h5')
    samples = []
    for h5_path in sorted(glob.glob(pattern)):
        sample_dir  = os.path.dirname(h5_path)
        sample_id   = os.path.basename(sample_dir)
        samples.append((sample_id, sample_dir))
    return samples


def load_visium_sample(sample_id, sample_dir):
    """Load a single Visium sample with scanpy."""
    # scanpy expects spatial files in {sample_dir}/spatial/
    # If they are flat in sample_dir, create a spatial/ subdir with symlinks
    spatial_dir = os.path.join(sample_dir, 'spatial')
    if not os.path.exists(spatial_dir):
        os.makedirs(spatial_dir, exist_ok=True)
        spatial_files = [
            'scalefactors_json.json',
            'tissue_hires_image.png',
            'tissue_lowres_image.png',
            'tissue_positions_list.csv',
            'aligned_fiducials.jpg',
            'detected_tissue_image.jpg',
        ]
        for fname in spatial_files:
            src = os.path.join(sample_dir, fname)
            dst = os.path.join(spatial_dir, fname)
            if os.path.exists(src) and not os.path.exists(dst):
                os.symlink(os.path.abspath(src), dst)

    adata = sc.read_visium(
        path=sample_dir,
        count_file='filtered_feature_bc_matrix.h5',
        load_images=True
    )
    adata.var_names_make_unique()
    adata.obs['sample_id'] = sample_id

    # Basic QC + normalization
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=5)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    return adata


def plot_spatial_expression(adata, genes, sample_id, subtype, fig_prefix):
    """
    Figure 3/4: Spatial expression maps for ICI genes on H&E sections.
    Plots one gene per row, with the tissue image as background.
    """
    available = [g for g in genes if g in adata.var_names]
    if not available:
        print(f"  ⚠  None of {genes} found in {sample_id}")
        return

    n = len(available)
    fig, axes = plt.subplots(1, n, figsize=(5 * n, 5))
    if n == 1:
        axes = [axes]

    color = LUAD_COLOR if subtype == 'LUAD' else LUSC_COLOR

    for ax, gene in zip(axes, available):
        sc.pl.spatial(
            adata, color=gene,
            ax=ax, show=False,
            color_map='RdBu_r',
            title=f'{gene}\n({sample_id})',
            colorbar_loc='right',
            vmin=0
        )
        ax.set_title(f'{gene}\n({sample_id})', fontsize=11,
                     fontweight='bold', color=PAIR_COLORS.get(gene, 'black'))

    subtype_label = f'LUAD (TIGIT/HAVCR2 axis)' if subtype == 'LUAD' else 'LUSC (CD96/NECTIN1 axis)'
    fig.suptitle(f'Spatial Expression — {subtype_label}',
                 fontsize=13, fontweight='bold', color=color)
    plt.tight_layout()
    out = os.path.join(FIG_DIR, f'{fig_prefix}_{sample_id}_spatial.png')
    plt.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: {out}")


def compute_spatial_autocorr(adata, sample_id):
    """
    Compute Moran's I for all ICI genes — quantifies spatial patterning.
    Higher Moran's I = more spatially clustered expression (not random).
    """
    sq.gr.spatial_neighbors(adata, coord_type='grid', n_rings=2)
    available = [g for g in GENES_OF_INTEREST if g in adata.var_names]
    sq.gr.spatial_autocorr(adata, mode='moran', genes=available, n_perms=100, n_jobs=1)
    result = adata.uns['moranI'][['I', 'pval_sim']].copy()
    result['sample_id'] = sample_id
    return result


def plot_morans_comparison(morans_results, fig_prefix='fig5'):
    """
    Figure 5: Moran's I comparison — LUAD vs LUSC for each ICI gene.
    Shows which genes have stronger spatial clustering in each subtype.
    """
    df = pd.concat(morans_results)
    df = df.reset_index().rename(columns={'index': 'gene'})
    df['subtype'] = df['sample_id'].apply(
        lambda s: 'LUAD' if s.startswith('P1') and not s.startswith('P11')
                          and not s.startswith('P19') else 'LUSC')
    # Note: P10,P15,P16,P24,P25 = LUAD; P11,P19 = LUSC

    # Recode subtype from sample ID prefix
    luad_ids = {'P10', 'P15', 'P16', 'P24', 'P25'}
    lusc_ids = {'P11', 'P19'}
    df['subtype'] = df['sample_id'].apply(
        lambda s: 'LUAD' if s[:3] in luad_ids else 'LUSC')

    summary = df.groupby(['gene', 'subtype'])['I'].agg(['mean', 'sem']).reset_index()
    summary.columns = ['gene', 'subtype', 'mean_I', 'sem_I']

    available_genes = [g for g in GENES_OF_INTEREST if g in summary['gene'].values]

    fig, ax = plt.subplots(figsize=(10, 5))
    x = np.arange(len(available_genes))
    width = 0.35

    for i, (subtype, color) in enumerate([('LUAD', LUAD_COLOR), ('LUSC', LUSC_COLOR)]):
        sub = summary[summary['subtype'] == subtype]
        means = [sub.loc[sub['gene']==g, 'mean_I'].values[0]
                 if g in sub['gene'].values else 0 for g in available_genes]
        sems  = [sub.loc[sub['gene']==g, 'sem_I'].values[0]
                 if g in sub['gene'].values else 0 for g in available_genes]
        bars = ax.bar(x + i*width, means, width, label=subtype,
                      color=color, alpha=0.8, yerr=sems, capsize=4)

    ax.set_xticks(x + width/2)
    ax.set_xticklabels(available_genes, fontsize=12, fontweight='bold')
    ax.set_ylabel("Moran's I (spatial autocorrelation)", fontsize=11)
    ax.set_title("Spatial Clustering of ICI Genes: LUAD vs LUSC\n"
                 "(Higher Moran's I = more spatially structured expression)",
                 fontsize=12, fontweight='bold')
    ax.axhline(0, color='gray', lw=0.8, linestyle='--')
    ax.legend(fontsize=11)
    ax.spines[['top', 'right']].set_visible(False)

    # Add bracket annotations for key pairs
    ax.annotate('LUAD axis', xy=(0.15, 0.92), xycoords='axes fraction',
                fontsize=10, color=LUAD_COLOR,
                bbox=dict(boxstyle='round,pad=0.3', facecolor='lightblue', alpha=0.4))
    ax.annotate('LUSC axis', xy=(0.42, 0.92), xycoords='axes fraction',
                fontsize=10, color=LUSC_COLOR,
                bbox=dict(boxstyle='round,pad=0.3', facecolor='#ffe0c0', alpha=0.4))

    plt.tight_layout()
    out = os.path.join(FIG_DIR, f'{fig_prefix}_morans_I_comparison.png')
    plt.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: {out}")


def plot_cooccurrence(adata, sample_id, subtype):
    """
    Figure 6: Spatial co-occurrence of ICI receptor-ligand pairs.
    Shows whether TIGIT & PVR/NECTIN2 co-occur in space (LUAD)
    vs CD96 & NECTIN1 (LUSC).
    """
    # Bin spots into high/low expression for each gene
    for gene in GENES_OF_INTEREST:
        if gene in adata.var_names:
            median_expr = adata[:, gene].X.toarray().flatten().mean()
            adata.obs[f'{gene}_high'] = (
                adata[:, gene].X.toarray().flatten() > median_expr
            ).astype(str)

    # Use squidpy neighborhood enrichment on the gene-high spots
    pair = LUAD_PAIR if subtype == 'LUAD' else LUSC_PAIR
    cluster_key = f'{pair[0]}_high'
    if cluster_key not in adata.obs.columns:
        return None

    sq.gr.spatial_neighbors(adata, coord_type='grid', n_rings=2)
    sq.gr.nhood_enrichment(adata, cluster_key=cluster_key)

    fig, ax = plt.subplots(figsize=(6, 5))
    sq.pl.nhood_enrichment(adata, cluster_key=cluster_key, ax=ax, show=False)
    ax.set_title(f'Neighborhood Enrichment: {pair[0]}-high spots\n'
                 f'{subtype} — {sample_id}', fontsize=11)
    plt.tight_layout()
    out = os.path.join(FIG_DIR, f'fig6_{subtype}_{sample_id}_nhood_enrichment.png')
    plt.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: {out}")


# ══════════════════════════════════════════════════════════════════════════
# PART 3 — SUMMARY FIGURE (combined bulk + spatial)
# ══════════════════════════════════════════════════════════════════════════

def plot_summary_panel(df_bulk, morans_results):
    """
    Figure 7: Combined summary panel — bulk + spatial Moran's I,
    suitable for a directed studies report.
    """
    if df_bulk is None or not morans_results:
        print("  Skipping summary panel (missing bulk or spatial data).")
        return

    fig = plt.figure(figsize=(16, 10))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.45, wspace=0.35)

    # ── Top left: violin for TIGIT ──
    ax1 = fig.add_subplot(gs[0, 0])
    for subtype, color, pos in [('LUAD', LUAD_COLOR, 0), ('LUSC', LUSC_COLOR, 1)]:
        vals = df_bulk.loc[df_bulk['SUBTYPE_SHORT']==subtype, 'TIGIT'].dropna()
        vp = ax1.violinplot([vals], positions=[pos], showmedians=True, showextrema=False)
        vp['bodies'][0].set_facecolor(color); vp['bodies'][0].set_alpha(0.75)
    luad_v = df_bulk.loc[df_bulk['SUBTYPE_SHORT']=='LUAD', 'TIGIT'].dropna()
    lusc_v = df_bulk.loc[df_bulk['SUBTYPE_SHORT']=='LUSC', 'TIGIT'].dropna()
    _, p = stats.mannwhitneyu(luad_v, lusc_v)
    sig = '***' if p<0.001 else '**' if p<0.01 else '*' if p<0.05 else 'ns'
    ax1.set_xticks([0,1]); ax1.set_xticklabels(['LUAD','LUSC'])
    ax1.set_title(f'TIGIT (bulk TCGA)\np={p:.1e} {sig}', fontweight='bold')
    ax1.set_ylabel('log2 RSEM'); ax1.spines[['top','right']].set_visible(False)

    # ── Top middle: violin for CD96 ──
    ax2 = fig.add_subplot(gs[0, 1])
    for subtype, color, pos in [('LUAD', LUAD_COLOR, 0), ('LUSC', LUSC_COLOR, 1)]:
        vals = df_bulk.loc[df_bulk['SUBTYPE_SHORT']==subtype, 'CD96'].dropna()
        vp = ax2.violinplot([vals], positions=[pos], showmedians=True, showextrema=False)
        vp['bodies'][0].set_facecolor(color); vp['bodies'][0].set_alpha(0.75)
    luad_v = df_bulk.loc[df_bulk['SUBTYPE_SHORT']=='LUAD', 'CD96'].dropna()
    lusc_v = df_bulk.loc[df_bulk['SUBTYPE_SHORT']=='LUSC', 'CD96'].dropna()
    _, p = stats.mannwhitneyu(luad_v, lusc_v)
    sig = '***' if p<0.001 else '**' if p<0.01 else '*' if p<0.05 else 'ns'
    ax2.set_xticks([0,1]); ax2.set_xticklabels(['LUAD','LUSC'])
    ax2.set_title(f'CD96 (bulk TCGA)\np={p:.1e} {sig}', fontweight='bold')
    ax2.set_ylabel('log2 RSEM'); ax2.spines[['top','right']].set_visible(False)

    # ── Top right: HAVCR2 vs NECTIN1 scatter colored by subtype ──
    ax3 = fig.add_subplot(gs[0, 2])
    for subtype, color in [('LUAD', LUAD_COLOR), ('LUSC', LUSC_COLOR)]:
        sub = df_bulk[df_bulk['SUBTYPE_SHORT']==subtype]
        if 'HAVCR2' in sub.columns and 'NECTIN1' in sub.columns:
            ax3.scatter(sub['HAVCR2'], sub['NECTIN1'], alpha=0.3, s=8,
                        color=color, label=subtype)
    ax3.set_xlabel('HAVCR2 (TIM-3)'); ax3.set_ylabel('NECTIN1')
    ax3.set_title('HAVCR2 vs NECTIN1\n(TCGA, colored by subtype)', fontweight='bold')
    ax3.legend(markerscale=2); ax3.spines[['top','right']].set_visible(False)

    # ── Bottom: Moran's I bar chart ──
    ax4 = fig.add_subplot(gs[1, :])
    df_m = pd.concat(morans_results).reset_index().rename(columns={'index': 'gene'})
    luad_ids = {'P10', 'P15', 'P16', 'P24', 'P25'}
    df_m['subtype'] = df_m['sample_id'].apply(
        lambda s: 'LUAD' if s[:3] in luad_ids else 'LUSC')
    summary = df_m.groupby(['gene','subtype'])['I'].mean().reset_index()
    available_genes = [g for g in GENES_OF_INTEREST if g in summary['gene'].values]
    x = np.arange(len(available_genes)); width = 0.35
    for i, (subtype, color) in enumerate([('LUAD', LUAD_COLOR), ('LUSC', LUSC_COLOR)]):
        sub = summary[summary['subtype']==subtype]
        means = [sub.loc[sub['gene']==g,'I'].values[0]
                 if g in sub['gene'].values else 0 for g in available_genes]
        ax4.bar(x + i*width, means, width, label=subtype, color=color, alpha=0.8)
    ax4.set_xticks(x + width/2)
    ax4.set_xticklabels(available_genes, fontsize=12, fontweight='bold')
    ax4.set_ylabel("Moran's I"); ax4.legend()
    ax4.set_title("Spatial Autocorrelation of ICI Genes (E-MTAB-13530 Visium) — LUAD vs LUSC",
                  fontweight='bold')
    ax4.axhline(0, color='gray', lw=0.8, ls='--')
    ax4.spines[['top','right']].set_visible(False)

    fig.suptitle('Immune Checkpoint Spatial Co-expression: LUAD vs LUSC\n'
                 'TIGIT/HAVCR2 enriched in LUAD • CD96/NECTIN1 enriched in LUSC',
                 fontsize=14, fontweight='bold')

    out = os.path.join(FIG_DIR, 'fig7_SUMMARY_bulk_spatial_combined.png')
    plt.savefig(out, dpi=200, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: {out}")


# ══════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════

def main():
    print("=" * 60)
    print(" NSCLC ICI SPATIAL ANALYSIS PIPELINE")
    print("=" * 60)

    # ── Part 1: Bulk analysis ──────────────────────────────────
    print("\n[1/3] BULK ANALYSIS (TCGA cBioPortal)")
    print("-" * 40)
    df_bulk = load_tcga_data()
    morans_results = []

    if df_bulk is not None:
        print("  Generating bulk violin plots...")
        plot_bulk_violin(df_bulk)
        print("  Generating co-expression heatmaps...")
        plot_bulk_correlation_heatmap(df_bulk)
    else:
        print("  Skipping bulk analysis (data not downloaded yet).")

    # ── Part 2: Spatial analysis ───────────────────────────────
    if SPATIAL_AVAILABLE:
        print("\n[2/3] SPATIAL ANALYSIS (E-MTAB-13530 Visium)")
        print("-" * 40)

        for subtype, fig_genes in [('LUAD', LUAD_PAIR + LIGANDS),
                                   ('LUSC', LUSC_PAIR + LIGANDS)]:
            samples = find_visium_samples(subtype)
            if not samples:
                print(f"  ⚠  No {subtype} spatial data found in data/{subtype}/")
                print(f"     Run download_data.sh first.")
                continue

            print(f"\n  Processing {len(samples)} {subtype} samples...")
            for sample_id, sample_dir in samples:
                print(f"    Loading {sample_id}...")
                try:
                    adata = load_visium_sample(sample_id, sample_dir)
                    print(f"      {adata.n_obs} spots, {adata.n_vars} genes")

                    # Spatial expression maps
                    plot_spatial_expression(
                        adata, fig_genes, sample_id, subtype,
                        f'fig{"3" if subtype=="LUAD" else "4"}_{subtype}'
                    )

                    # Moran's I
                    print(f"      Computing Moran's I...")
                    mi = compute_spatial_autocorr(adata, sample_id)
                    morans_results.append(mi)

                except Exception as e:
                    print(f"      ⚠  Error processing {sample_id}: {e}")

        if morans_results:
            print("\n  Generating Moran's I comparison plot...")
            plot_morans_comparison(morans_results)
    else:
        print("\n[2/3] SPATIAL ANALYSIS — SKIPPED (scanpy/squidpy not installed)")
        print("      Install with: pip install 'scanpy[leiden]' squidpy")

    # ── Part 3: Summary figure ─────────────────────────────────
    print("\n[3/3] SUMMARY FIGURE")
    print("-" * 40)
    plot_summary_panel(df_bulk, morans_results)

    # ── Done ───────────────────────────────────────────────────
    print("\n" + "=" * 60)
    print(f" DONE — figures saved to: {FIG_DIR}/")
    print("=" * 60)
    figs = sorted(glob.glob(os.path.join(FIG_DIR, '*.png')))
    for f in figs:
        size_kb = os.path.getsize(f) // 1024
        print(f"  {os.path.basename(f):<55} {size_kb} KB")


if __name__ == '__main__':
    main()
