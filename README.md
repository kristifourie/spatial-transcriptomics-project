# NSCLC Immune Checkpoint Spatial Analysis

Spatial transcriptomics analysis of immune checkpoint receptor-ligand co-expression in non-small cell lung cancer (NSCLC), comparing lung adenocarcinoma (LUAD) and lung squamous cell carcinoma (LUSC).

**Research question:** Do TIGIT/HAVCR2 and CD96/NECTIN1 show subtype-specific spatial co-localization in LUAD vs LUSC tumor microenvironments, and are spatial patterns consistent with bulk transcriptomic differences in TCGA?

## Data sources

| Dataset | Description | Access |
|---------|-------------|--------|
| E-MTAB-13530 | 10x Visium, human NSCLC, Sanger Institute (2024) | [EBI BioStudies](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13530) |
| TCGA PanCancer Atlas 2018 | LUAD + LUSC bulk mRNA expression (RSEM), n=1,053 | [cBioPortal](https://www.cbioportal.org/) |

Genes analysed: **TIGIT, HAVCR2, CD96, NECTIN1, PVR, NECTIN2**

## Setup

```bash
pip install -r requirements.txt
```

Tested with Python 3.10, scanpy 1.11.5, squidpy 1.8.1.

## Getting the data

### Spatial data (E-MTAB-13530)

```bash
bash download_data.sh
```

Downloads 12 Visium sections (~150 MB total) from EBI into `data/LUAD/` and `data/LUSC/`.

### TCGA bulk data (cBioPortal)

1. Go to [cBioPortal TCGA PanCancer Atlas](https://www.cbioportal.org/study/summary?id=nsclc_tcga_pan_can_atlas_2018)
2. Select the LUAD + LUSC cohorts
3. Download mRNA expression (RSEM, batch normalised) → save as `data/tcga_mrna_expression.tsv`
4. Download clinical data → save as `data/tcga_clinical.tsv`

## Running the analysis

```bash
python3 analysis.py
```

Outputs 16 figures to `figures/`:

| Figure | Description |
|--------|-------------|
| `fig1_bulk_violin_LUAD_vs_LUSC.png` | Violin plots, all 6 ICI genes, LUAD vs LUSC (Mann-Whitney U) |
| `fig2_bulk_coexpression_heatmap.png` | Spearman co-expression heatmaps, LUAD vs LUSC |
| `fig3_LUAD_*_spatial.png` | Spatial expression maps, LUAD sections (TIGIT/HAVCR2 axis) |
| `fig4_LUSC_*_spatial.png` | Spatial expression maps, LUSC sections (CD96/NECTIN1 axis) |
| `fig5_morans_I_comparison.png` | Moran's I spatial autocorrelation, LUAD vs LUSC |
| `fig7_SUMMARY_bulk_spatial_combined.png` | Combined summary panel |

## Key findings

- **NECTIN1** is the dominant subtype-specific signal: massively overexpressed in LUSC (p~10⁻¹³²) and shows the highest spatial autocorrelation (Moran's I ≈ 0.135 in LUSC vs ≤ 0.06 elsewhere), forming coherent high-expression patches in LUSC tissue sections.
- **TIGIT, HAVCR2, CD96, PVR, NECTIN2** are all higher in LUAD at the bulk level. TIGIT/HAVCR2/CD96 form a tightly co-expressed immune cell block in both subtypes.
- In LUSC, NECTIN1 is **anti-correlated** with the checkpoint receptor block (ρ = −0.31 to −0.39), suggesting spatial segregation between the ligand-expressing tumour/stromal compartment and receptor-bearing immune infiltrates.
- TIGIT and HAVCR2 show no difference in spatial clustering between subtypes (Moran's I ≈ 0.02 in both), so the LUAD-specific spatial co-localization hypothesis for this pair is not supported.

## Project structure

```
.
├── analysis.py          # Main analysis script
├── download_data.sh     # Data download script (E-MTAB-13530)
├── requirements.txt     # Python dependencies
├── data/                # Data directory (not tracked — see above)
│   ├── LUAD/            # Visium sections by patient/section
│   ├── LUSC/
│   ├── tcga_mrna_expression.tsv
│   └── tcga_clinical.tsv
└── figures/             # Output figures (not tracked)
```
