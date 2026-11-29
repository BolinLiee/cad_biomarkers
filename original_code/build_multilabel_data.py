"""
Build the official PTB-XL 5-class multi-label dataset with patient-level split.

Label construction (following PTB-XL benchmark convention):
- Read ptbxl_database.csv.
- For each record, parse scp_codes (the dictionary of assigned SCP-ECG statements).
- A record is positive for a superclass if ANY of its listed SCP-ECG codes maps to
  that superclass in the official diagnostic_class mapping.
- likelihood=0 in scp_codes means "likelihood not provided / unknown" (per PTB-XL
  documentation); it does NOT mean the diagnosis is absent. Therefore we do NOT
  filter codes by likelihood.
- We keep only records that have at least one mapped superclass.

Split:
- PTB-XL's strat_fold is already patient-level.
- folds 1-8: development / training
- fold 9: validation (calibration + threshold selection)
- fold 10: final test (locked, used once)

Outputs:
  - topic20_data/ptbxl/multilabel_metadata.csv
  - topic20_data/results/exp30_multilabel/labels.csv
  - topic20_data/results/exp30_multilabel/split_indices.npz
  - topic20_data/results/exp30_multilabel/data_summary.json
"""
import os
import json
import ast
import numpy as np
import pandas as pd
from collections import Counter

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = os.path.join(BASE, 'results', 'exp30_multilabel')
os.makedirs(OUT, exist_ok=True)

# Official 5 superclasses (PTB-XL standard order)
SUPERCLASSES = ['NORM', 'MI', 'STTC', 'CD', 'HYP']


def parse_scp_codes(s):
    try:
        return ast.literal_eval(s)
    except Exception:
        return {}


def build_label(scp_dict, code_to_super):
    y = np.zeros(len(SUPERCLASSES), dtype=int)
    for code in scp_dict.keys():
        sc = code_to_super.get(code)
        if sc in SUPERCLASSES:
            y[SUPERCLASSES.index(sc)] = 1
    return y


def main():
    db = pd.read_csv(os.path.join(BASE, 'ptbxl', 'ptbxl_database.csv'))
    with open(os.path.join(BASE, 'ptbxl', 'superclass_mapping.json'), 'r') as f:
        code_to_super = json.load(f)

    db['scp_dict'] = db['scp_codes'].apply(parse_scp_codes)
    labels = np.stack(
        db['scp_dict'].apply(lambda d: build_label(d, code_to_super)).values
    )

    has_label = labels.sum(axis=1) > 0
    db = db[has_label].copy().reset_index(drop=True)
    labels = labels[has_label]

    # Use official patient-level stratified folds
    db['split'] = db['strat_fold'].apply(
        lambda x: 'train' if x <= 8 else ('val' if x == 9 else 'test')
    )

    # Metadata
    meta = db[['ecg_id', 'patient_id', 'age', 'sex',
               'strat_fold', 'split', 'filename_lr', 'filename_hr']].copy()
    for i, sc in enumerate(SUPERCLASSES):
        meta[sc] = labels[:, i]

    # Save
    meta.to_csv(os.path.join(OUT, 'multilabel_metadata.csv'), index=False)
    labels_df = pd.DataFrame(labels, columns=SUPERCLASSES)
    labels_df['ecg_id'] = meta['ecg_id'].values
    labels_df.to_csv(os.path.join(OUT, 'labels.csv'), index=False)

    train_idx = meta[meta['split'] == 'train'].index.values
    val_idx = meta[meta['split'] == 'val'].index.values
    test_idx = meta[meta['split'] == 'test'].index.values
    np.savez(os.path.join(OUT, 'split_indices.npz'),
             train=train_idx, val=val_idx, test=test_idx,
             ecg_ids=meta['ecg_id'].values)

    # Diagnostics
    print(f"Records with at least one official superclass: {len(meta)}")
    print(f"Unique patients: {meta['patient_id'].nunique()}")
    print(f"Split sizes: {dict(Counter(meta['split']))}")
    print(f"Patients per split: {meta.groupby('split')['patient_id'].nunique().to_dict()}")
    print("\nPer-class prevalence (%):")
    for i, sc in enumerate(SUPERCLASSES):
        prev = labels[:, i].mean() * 100
        print(f"  {sc}: {prev:.1f}%")
    print(f"\nMulti-label records (>=2 classes): {(labels.sum(axis=1) >= 2).mean()*100:.1f}%")

    # Per-fold counts
    print("\nFold distribution (records / patients):")
    for fold in sorted(meta['strat_fold'].unique()):
        sub = meta[meta['strat_fold'] == fold]
        print(f"  Fold {fold}: {len(sub)} / {sub['patient_id'].nunique()}")

    summary = {
        'n_records': int(len(meta)),
        'n_patients': int(meta['patient_id'].nunique()),
        'train_records': int((meta['split'] == 'train').sum()),
        'val_records': int((meta['split'] == 'val').sum()),
        'test_records': int((meta['split'] == 'test').sum()),
        'class_prevalence': {sc: float(labels[:, i].mean()) for i, sc in enumerate(SUPERCLASSES)},
        'multilabel_fraction': float((labels.sum(axis=1) >= 2).mean()),
    }
    with open(os.path.join(OUT, 'data_summary.json'), 'w') as f:
        json.dump(summary, f, indent=2)

    print("\nSaved to", OUT)


if __name__ == '__main__':
    main()
