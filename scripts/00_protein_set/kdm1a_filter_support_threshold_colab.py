# ============================================================
# KDM1A sphere panel — support-threshold filter (Colab)
# Keeps only proteins with >=10 binders AND >=10 non-binders
# Source: KDM1A_ligand_binding_matrix_v4.xlsx (Ligand_matrix sheet)
#
# Uses openpyxl in read_only/streaming mode -- pandas.read_excel
# is noticeably slower on this file (25MB, ~39k rows x 243 cols).
# ============================================================

# If your file lives on Google Drive, mount it first:
# from google.colab import drive
# drive.mount('/content/drive')

import openpyxl
import csv

MATRIX_PATH = "KDM1A_ligand_binding_matrix_v4.xlsx"  # <-- update path if needed
MIN_BINDERS = 10
MIN_NONBINDERS = 10
META_COLS = ["Ligand_identity_key", "Canonical_SMILES", "ChEMBL_IDs", "BindingDB_IDs", "Sources"]

# --- Load matrix, streaming (avoids loading the whole sheet into memory twice) ---
wb = openpyxl.load_workbook(MATRIX_PATH, read_only=True)
ws = wb["Ligand_matrix"]
row_iter = ws.iter_rows(values_only=True)
header = next(row_iter)

n_meta = len(META_COLS)
protein_cols = header[n_meta:]
counts = {p: [0, 0] for p in protein_cols}  # protein -> [n_binders, n_nonbinders]

n_compounds = 0
for row in row_iter:
    n_compounds += 1
    for p, v in zip(protein_cols, row[n_meta:]):
        if v == 1:
            counts[p][0] += 1
        elif v == 0:
            counts[p][1] += 1

print(f"Loaded {n_compounds:,} compounds x {len(protein_cols)} proteins")
print(f"Whole-matrix totals: {sum(c[0] for c in counts.values()):,} binders, "
      f"{sum(c[1] for c in counts.values()):,} non-binders")

# --- Apply the support threshold ---
kept = [
    (p, c[0], c[1]) for p, c in counts.items()
    if c[0] >= MIN_BINDERS and c[1] >= MIN_NONBINDERS
]
kept.sort(key=lambda x: -x[1])  # sort by N_binders desc

print(f"\nProteins passing >= {MIN_BINDERS} binders AND >= {MIN_NONBINDERS} non-binders: "
      f"{len(kept)} / {len(protein_cols)}")
print(f"{'Protein':<12}{'N_binders':>12}{'N_nonbinders':>15}")
for p, nb, nnb in kept:
    print(f"{p:<12}{nb:>12}{nnb:>15}")

# --- Save the filtered protein list + counts ---
with open("kdm1a_support_threshold_proteins.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["Protein", "N_binders", "N_nonbinders"])
    w.writerows(kept)
print("\nSaved: kdm1a_support_threshold_proteins.csv")

# --- Optional: build the filtered training matrix itself ---
# (metadata columns + only the qualifying protein columns, dropping compounds
#  that end up with zero classified data across the kept proteins)
kept_proteins = {p for p, _, _ in kept}
kept_idx = [i for i, p in enumerate(protein_cols) if p in kept_proteins]

wb2 = openpyxl.load_workbook(MATRIX_PATH, read_only=True)
ws2 = wb2["Ligand_matrix"]
row_iter2 = ws2.iter_rows(values_only=True)
header2 = next(row_iter2)
out_header = list(META_COLS) + [protein_cols[i] for i in kept_idx]

n_written = 0
with open("kdm1a_filtered_training_matrix.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(out_header)
    for row in row_iter2:
        meta = row[:n_meta]
        vals = [row[n_meta + i] for i in kept_idx]
        if any(v != "N/A" for v in vals):  # drop compounds with no signal on kept proteins
            w.writerow(list(meta) + vals)
            n_written += 1

print(f"Filtered training matrix: {n_written:,} compounds x {len(kept_idx)} protein targets")
print("Saved: kdm1a_filtered_training_matrix.csv")
