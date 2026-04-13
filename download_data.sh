#!/bin/bash
# ============================================================
# NSCLC ICI Spatial Analysis — Data Download Script
# E-MTAB-13530: 10x Visium of human NSCLC (Sanger Institute)
#
# LUAD patients: P10, P15, P16, P24, P25
# LUSC patients: P11, P19
# T = tumor sections, B = background/normal adjacent
# ============================================================

BASE_URL="https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/530/E-MTAB-13530/Files"
DATA_DIR="$(dirname "$0")/data"

echo "Downloading NSCLC Visium spatial data from EBI (E-MTAB-13530)..."
echo "Total download: ~150MB"
echo ""

# ---- LUAD tumor sections (3 patients, 2 sections each = 6 total) ----
LUAD_SAMPLES=("P15_T1" "P15_T2" "P16_T1" "P16_T2" "P24_T1" "P24_T2")

echo "--- Downloading LUAD tumor sections ---"
for SAMPLE in "${LUAD_SAMPLES[@]}"; do
    PATIENT="${SAMPLE%%_*}"
    DEST="$DATA_DIR/LUAD/$SAMPLE"
    mkdir -p "$DEST"
    echo "  $SAMPLE..."
    wget -q --show-progress -O "$DEST/filtered_feature_bc_matrix.h5" \
        "$BASE_URL/${SAMPLE}-filtered_feature_bc_matrix.h5"
    wget -q --show-progress -O "$DEST/spatial.tar" \
        "$BASE_URL/${SAMPLE}-spatial.tar"
    tar -xf "$DEST/spatial.tar" -C "$DEST" && rm "$DEST/spatial.tar"
    echo "  ✓ $SAMPLE done"
done

# ---- LUSC tumor sections (2 patients, P11 has 4, P19 has 2 = 6 total) ----
LUSC_SAMPLES=("P11_T1" "P11_T2" "P11_T3" "P11_T4" "P19_T1" "P19_T2")

echo ""
echo "--- Downloading LUSC tumor sections ---"
for SAMPLE in "${LUSC_SAMPLES[@]}"; do
    PATIENT="${SAMPLE%%_*}"
    DEST="$DATA_DIR/LUSC/$SAMPLE"
    mkdir -p "$DEST"
    echo "  $SAMPLE..."
    wget -q --show-progress -O "$DEST/filtered_feature_bc_matrix.h5" \
        "$BASE_URL/${SAMPLE}-filtered_feature_bc_matrix.h5"
    wget -q --show-progress -O "$DEST/spatial.tar" \
        "$BASE_URL/${SAMPLE}-spatial.tar"
    tar -xf "$DEST/spatial.tar" -C "$DEST" && rm "$DEST/spatial.tar"
    echo "  ✓ $SAMPLE done"
done

echo ""
echo "=== Download complete! ==="
echo "LUAD sections: ${#LUAD_SAMPLES[@]}"
echo "LUSC sections: ${#LUSC_SAMPLES[@]}"
echo ""
echo "Next: place your cBioPortal mRNA expression TSV at:"
echo "  data/tcga_mrna_expression.tsv"
echo "And the cBioPortal clinical data TSV at:"
echo "  data/tcga_clinical.tsv"
echo "Then run: python3 analysis.py"
