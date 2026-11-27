#!/usr/bin/env python3
# ============================================================
# KDM1A LIGAND MATRIX -- STEP 7: build a model-ready dataset + baseline
# classifier for "does this compound bind KDM1A"
#
# One-time setup in Terminal:
#     pip3 install pandas numpy scikit-learn rdkit joblib python-calamine
#
# Run from your KDM1A_compartment_analysis folder (needs
# KDM1A_ligand_binding_matrix_v4.xlsx from Step 6):
#     python3 kdm1a_step7_build_kdm1a_binder_model_local.py
#
# WHY THIS SCOPE
# ---------------
# The promiscuity summary showed 83% of binder-compounds are only ever
# tested against ONE protein in the 238-protein panel -- that skew is
# real and won't be fixed by more fetching (5 separate sources tried).
# It mostly rules out a clean multi-task model across all 238 proteins
# right now (most columns don't have enough data to train on).
# KDM1A itself is the one column with real, usable volume: 5209
# binders + 944 non-binders = 6153 labeled compounds -- that's the
# actual subject of this whole project, and it's what this step
# models: binder (1) vs non-binder (0) for KDM1A specifically.
#
# FEATURES: RDKit physicochemical descriptors (15) + a 512-bit Morgan
# fingerprint (radius=2), computed from each compound's Canonical_SMILES.
#
# SPLIT STRATEGY: scaffold-based, not random. Random splitting on
# bioactivity data leaks -- near-identical analogs from the same
# chemical series end up on both sides of the split, which inflates
# apparent accuracy without the model learning anything generalizable.
# Every compound's Bemis-Murcko scaffold is computed and used as the
# grouping key for both the held-out test split AND 5-fold CV
# (sklearn's StratifiedGroupKFold, so class balance is preserved
# across folds too) -- a scaffold that appears in train never also
# appears in test.
#
# OUTPUTS:
#   kdm1a_model_dataset.csv        -- full feature matrix + label +
#                                      scaffold + ligand key, for use
#                                      in any other tool/notebook
#   kdm1a_model_metrics.csv        -- CV + held-out-test metrics for
#                                      3 baseline models
#   kdm1a_binder_model.joblib      -- final Random Forest, refit on
#                                      ALL labeled data, for scoring
#                                      new compounds later
#   kdm1a_model_feature_columns.txt -- exact feature column order the
#                                      saved model expects
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
from python_calamine import CalamineWorkbook
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, balanced_accuracy_score, classification_report, roc_auc_score
from sklearn.model_selection import GroupShuffleSplit, StratifiedGroupKFold
import joblib

RDLogger.DisableLog("rdApp.*")

BASE_DIR = Path.cwd()
V4_XLSX = BASE_DIR / "KDM1A_ligand_binding_matrix_v4.xlsx"
DATASET_CSV = BASE_DIR / "kdm1a_model_dataset.csv"
METRICS_CSV = BASE_DIR / "kdm1a_model_metrics.csv"
MODEL_PATH = BASE_DIR / "kdm1a_binder_model.joblib"
FEATURE_LIST_PATH = BASE_DIR / "kdm1a_model_feature_columns.txt"

MORGAN_NBITS = 512
MORGAN_RADIUS = 2
RANDOM_STATE = 42

DESCRIPTOR_FUNCS = {
    "MolWt": Descriptors.MolWt,
    "LogP": Crippen.MolLogP,
    "TPSA": Descriptors.TPSA,
    "NumHDonors": Descriptors.NumHDonors,
    "NumHAcceptors": Descriptors.NumHAcceptors,
    "NumRotatableBonds": Descriptors.NumRotatableBonds,
    "NumAromaticRings": Descriptors.NumAromaticRings,
    "RingCount": Descriptors.RingCount,
    "FractionCSP3": Descriptors.FractionCSP3,
    "NumHeteroatoms": Descriptors.NumHeteroatoms,
    "HeavyAtomCount": Descriptors.HeavyAtomCount,
    "NumSaturatedRings": Descriptors.NumSaturatedRings,
    "NumAliphaticRings": Descriptors.NumAliphaticRings,
    "MolMR": Crippen.MolMR,
    "NumValenceElectrons": Descriptors.NumValenceElectrons,
}


def mol_features(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    try:
        desc = {name: func(mol) for name, func in DESCRIPTOR_FUNCS.items()}
        fp = rdMolDescriptors.GetMorganFingerprintAsBitVect(mol, MORGAN_RADIUS, nBits=MORGAN_NBITS)
        fp_arr = np.zeros((MORGAN_NBITS,), dtype=int)
        for bit in fp.GetOnBits():
            fp_arr[bit] = 1
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
        if not scaffold:
            scaffold = smi  # acyclic compounds have no ring scaffold -- treat as their own group
        return desc, fp_arr, scaffold
    except Exception:
        return None


def main():
    if not V4_XLSX.exists():
        raise SystemExit(f"Can't find {V4_XLSX} -- run Steps 1-6 first.")

    print("=" * 70)
    print("Loading v4 Ligand_matrix, filtering to labeled KDM1A rows...")
    print("=" * 70)
    wb = CalamineWorkbook.from_path(str(V4_XLSX))
    sheet = wb.get_sheet_by_name("Ligand_matrix").to_python()
    header, rows = sheet[0], sheet[1:]
    df = pd.DataFrame(rows, columns=header)

    def to_label(v):
        s = str(v).strip()
        if s == "1.0" or s == "1":
            return 1
        if s == "0.0" or s == "0":
            return 0
        return None

    df["Label"] = df["KDM1A"].apply(to_label)
    labeled = df[df["Label"].notna()][["Ligand_identity_key", "Canonical_SMILES", "Label"]].copy()
    labeled["Label"] = labeled["Label"].astype(int)
    print(f"Labeled compounds: {len(labeled)} ({(labeled.Label==1).sum()} binder, {(labeled.Label==0).sum()} non-binder)")

    print("\nComputing RDKit descriptors + Morgan fingerprints + Bemis-Murcko scaffolds...")
    feat_rows, desc_names = [], list(DESCRIPTOR_FUNCS.keys())
    fp_names = [f"FP_{i}" for i in range(MORGAN_NBITS)]
    kept_idx = []
    for i, row in labeled.iterrows():
        result = mol_features(row["Canonical_SMILES"])
        if result is None:
            continue
        desc, fp_arr, scaffold = result
        feat_rows.append({**desc, **dict(zip(fp_names, fp_arr)), "Scaffold": scaffold})
        kept_idx.append(i)
    n_dropped = len(labeled) - len(kept_idx)
    if n_dropped:
        print(f"  {n_dropped} compound(s) dropped -- SMILES failed to parse (shouldn't happen since v4 already "
              f"filtered these, but guarding against it anyway).")
    labeled = labeled.loc[kept_idx].reset_index(drop=True)
    feat_df = pd.DataFrame(feat_rows).reset_index(drop=True)

    dataset = pd.concat([labeled[["Ligand_identity_key", "Canonical_SMILES", "Label"]], feat_df], axis=1)
    n_scaffolds = dataset["Scaffold"].nunique()
    print(f"  {len(dataset)} compound(s) with usable features, spanning {n_scaffolds} unique scaffolds.")
    dataset.to_csv(DATASET_CSV, index=False)
    print(f"Saved {DATASET_CSV.name} ({len(dataset)} rows x {len(dataset.columns)} cols).")

    feature_cols = desc_names + fp_names
    X = dataset[feature_cols].values
    y = dataset["Label"].values
    groups = dataset["Scaffold"].values

    # ---- Held-out scaffold-split test set (80/20) for a final honest read ----
    print("\n" + "=" * 70)
    print("Scaffold-based 80/20 train/test split (no scaffold appears on both sides)...")
    print("=" * 70)
    gss = GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=RANDOM_STATE)
    train_idx, test_idx = next(gss.split(X, y, groups))
    X_train, X_test = X[train_idx], X[test_idx]
    y_train, y_test = y[train_idx], y[test_idx]
    train_scaffolds, test_scaffolds = set(groups[train_idx]), set(groups[test_idx])
    overlap = train_scaffolds & test_scaffolds
    print(f"Train: {len(train_idx)} compounds ({len(train_scaffolds)} scaffolds) | "
          f"Test: {len(test_idx)} compounds ({len(test_scaffolds)} scaffolds) | "
          f"Scaffold overlap: {len(overlap)} (should be 0)")

    models = {
        "RandomForest": RandomForestClassifier(n_estimators=300, class_weight="balanced",
                                                 random_state=RANDOM_STATE, n_jobs=-1),
        "GradientBoosting": GradientBoostingClassifier(random_state=RANDOM_STATE),
        "LogisticRegression": LogisticRegression(class_weight="balanced", max_iter=2000,
                                                   random_state=RANDOM_STATE),
    }

    # ---- 5-fold scaffold-grouped CV on the training set (class balance preserved per fold) ----
    print("\n" + "=" * 70)
    print("5-fold scaffold-grouped cross-validation on the training set...")
    print("=" * 70)
    cv_results = []
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=RANDOM_STATE)
    for name, model in models.items():
        fold_roc, fold_pr, fold_bal_acc = [], [], []
        for fold_train_idx, fold_val_idx in sgkf.split(X_train, y_train, groups[train_idx]):
            if name == "GradientBoosting":
                sample_weight = np.where(y_train[fold_train_idx] == 0,
                                          (y_train[fold_train_idx] == 1).sum() / max((y_train[fold_train_idx] == 0).sum(), 1),
                                          1.0)
                model.fit(X_train[fold_train_idx], y_train[fold_train_idx], sample_weight=sample_weight)
            else:
                model.fit(X_train[fold_train_idx], y_train[fold_train_idx])
            proba = model.predict_proba(X_train[fold_val_idx])[:, 1]
            pred = (proba >= 0.5).astype(int)
            fold_roc.append(roc_auc_score(y_train[fold_val_idx], proba))
            fold_pr.append(average_precision_score(y_train[fold_val_idx], proba))
            fold_bal_acc.append(balanced_accuracy_score(y_train[fold_val_idx], pred))
        print(f"  {name:20s} ROC-AUC={np.mean(fold_roc):.3f}+/-{np.std(fold_roc):.3f}  "
              f"PR-AUC={np.mean(fold_pr):.3f}+/-{np.std(fold_pr):.3f}  "
              f"BalAcc={np.mean(fold_bal_acc):.3f}+/-{np.std(fold_bal_acc):.3f}")
        cv_results.append({"Model": name, "Split": "5-fold scaffold-grouped CV (train set)",
                            "ROC_AUC_mean": np.mean(fold_roc), "ROC_AUC_std": np.std(fold_roc),
                            "PR_AUC_mean": np.mean(fold_pr), "PR_AUC_std": np.std(fold_pr),
                            "BalAcc_mean": np.mean(fold_bal_acc), "BalAcc_std": np.std(fold_bal_acc)})

    # ---- Refit each model on the full training set, evaluate once on the held-out test set ----
    print("\n" + "=" * 70)
    print("Held-out scaffold-split test set performance (refit on full train set)...")
    print("=" * 70)
    test_results = []
    for name, model in models.items():
        if name == "GradientBoosting":
            sample_weight = np.where(y_train == 0, (y_train == 1).sum() / max((y_train == 0).sum(), 1), 1.0)
            model.fit(X_train, y_train, sample_weight=sample_weight)
        else:
            model.fit(X_train, y_train)
        proba = model.predict_proba(X_test)[:, 1]
        pred = (proba >= 0.5).astype(int)
        roc = roc_auc_score(y_test, proba)
        pr = average_precision_score(y_test, proba)
        bal_acc = balanced_accuracy_score(y_test, pred)
        print(f"\n  {name}: ROC-AUC={roc:.3f}  PR-AUC={pr:.3f}  BalAcc={bal_acc:.3f}")
        print("  " + classification_report(y_test, pred, target_names=["non-binder", "binder"]).replace("\n", "\n  "))
        test_results.append({"Model": name, "Split": "held-out scaffold test (20%)",
                              "ROC_AUC_mean": roc, "ROC_AUC_std": None,
                              "PR_AUC_mean": pr, "PR_AUC_std": None,
                              "BalAcc_mean": bal_acc, "BalAcc_std": None})

    metrics_df = pd.DataFrame(cv_results + test_results)
    metrics_df.to_csv(METRICS_CSV, index=False)
    print(f"\nSaved {METRICS_CSV.name}.")

    # ---- Final model: Random Forest refit on ALL labeled data, for scoring new compounds ----
    print("\n" + "=" * 70)
    print("Refitting final Random Forest on ALL labeled data and saving...")
    print("=" * 70)
    final_model = RandomForestClassifier(n_estimators=300, class_weight="balanced",
                                          random_state=RANDOM_STATE, n_jobs=-1)
    final_model.fit(X, y)
    joblib.dump(final_model, MODEL_PATH)
    with open(FEATURE_LIST_PATH, "w") as f:
        f.write("\n".join(feature_cols))
    print(f"Saved {MODEL_PATH.name} and {FEATURE_LIST_PATH.name}.")
    print(f"\nDONE. {len(dataset)} compounds, {n_scaffolds} scaffolds, {len(feature_cols)} features "
          f"({len(desc_names)} descriptors + {MORGAN_NBITS}-bit Morgan fingerprint).")
    print("To score a NEW compound: compute the same feature columns (see kdm1a_model_feature_columns.txt) "
          "from its SMILES with the mol_features() function in this script, then "
          "joblib.load('kdm1a_binder_model.joblib').predict_proba([...]).")


if __name__ == "__main__":
    main()
