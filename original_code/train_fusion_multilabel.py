"""
Train per-class Logistic Regression stacking fusion for the 5-class multi-label task.

Inputs: CNN1D_v2 OOF probabilities, hand88 OOF probabilities, hand131 OOF probabilities.
Training: OOF predictions on folds 1-8.
Evaluation: fold 9 and fold 10.
"""
import os
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = os.path.join(BASE, 'results', 'exp30_multilabel')
SUPERCLASSES = ['NORM', 'MI', 'STTC', 'CD', 'HYP']


def align_outputs(path, target_ecg_ids):
    data = np.load(path)
    ids = data['ecg_ids']
    order = {eid: i for i, eid in enumerate(ids)}
    idx = [order[e] for e in target_ecg_ids]
    return data['probs'][idx]


def compute_metrics(y_true, probs):
    preds = (probs >= 0.5).astype(int)
    metrics = {}
    for i, sc in enumerate(SUPERCLASSES):
        metrics[sc] = {
            'auroc': float(roc_auc_score(y_true[:, i], probs[:, i])),
            'auprc': float(average_precision_score(y_true[:, i], probs[:, i])),
            'f1': float(f1_score(y_true[:, i], preds[:, i], zero_division=0)),
        }
    metrics['macro'] = {
        'auroc': float(np.mean([metrics[sc]['auroc'] for sc in SUPERCLASSES])),
        'auprc': float(np.mean([metrics[sc]['auprc'] for sc in SUPERCLASSES])),
        'f1': float(np.mean([metrics[sc]['f1'] for sc in SUPERCLASSES])),
    }
    return metrics


def main():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    labels = pd.read_csv(os.path.join(OUT, 'labels.csv'))[SUPERCLASSES].values.astype(int)

    dev_mask = meta['split'] == 'train'
    val_mask = meta['split'] == 'val'
    test_mask = meta['split'] == 'test'
    dev_ecg_ids = meta.loc[dev_mask, 'ecg_id'].values
    val_ecg_ids = meta.loc[val_mask, 'ecg_id'].values
    test_ecg_ids = meta.loc[test_mask, 'ecg_id'].values
    dev_labels = labels[dev_mask]
    val_labels = labels[val_mask]
    test_labels = labels[test_mask]

    # OOF sources (for training stacking)
    oof_sources = {
        'deep': os.path.join(OUT, 'cnn1d_v2', 'oof_outputs.npz'),
        'hand88': os.path.join(OUT, 'hand88', 'oof_outputs.npz'),
        'hand131': os.path.join(OUT, 'hand131', 'oof_outputs.npz'),
    }
    # Final sources (for evaluation on fold 9/10)
    final_val_sources = {
        'deep': os.path.join(OUT, 'cnn1d_v2', 'val_outputs.npz'),
        'hand88': os.path.join(OUT, 'hand88', 'val_outputs.npz'),
        'hand131': os.path.join(OUT, 'hand131', 'val_outputs.npz'),
    }
    final_test_sources = {
        'deep': os.path.join(OUT, 'cnn1d_v2', 'test_outputs.npz'),
        'hand88': os.path.join(OUT, 'hand88', 'test_outputs.npz'),
        'hand131': os.path.join(OUT, 'hand131', 'test_outputs.npz'),
    }

    # Verify all required files exist
    for name, p in list(oof_sources.items()) + list(final_val_sources.items()) + list(final_test_sources.items()):
        if not os.path.exists(p):
            raise FileNotFoundError(f'Missing {name} outputs: {p}')

    oof_probs = {k: align_outputs(p, dev_ecg_ids) for k, p in oof_sources.items()}
    val_probs = {k: align_outputs(p, val_ecg_ids) for k, p in final_val_sources.items()}
    test_probs = {k: align_outputs(p, test_ecg_ids) for k, p in final_test_sources.items()}

    results = {}
    for fusion_name, source_keys in [
        ('deep_only', ['deep']),
        ('hand88_only', ['hand88']),
        ('hand131_only', ['hand131']),
        ('deep_hand88', ['deep', 'hand88']),
        ('deep_hand131', ['deep', 'hand131']),
        ('hand88_hand131', ['hand88', 'hand131']),
        ('all_three', ['deep', 'hand88', 'hand131']),
    ]:
        print(f"\n=== {fusion_name} ===")
        X_oof = np.hstack([oof_probs[k] for k in source_keys])
        X_val = np.hstack([val_probs[k] for k in source_keys])
        X_test = np.hstack([test_probs[k] for k in source_keys])

        fused_val = np.zeros_like(val_labels, dtype=np.float32)
        fused_test = np.zeros_like(test_labels, dtype=np.float32)
        coeffs = {}
        for i, sc in enumerate(SUPERCLASSES):
            clf = LogisticRegression(max_iter=1000, C=1.0, class_weight='balanced')
            clf.fit(X_oof, dev_labels[:, i])
            fused_val[:, i] = clf.predict_proba(X_val)[:, 1]
            fused_test[:, i] = clf.predict_proba(X_test)[:, 1]
            coeffs[sc] = {'intercept': float(clf.intercept_[0]), 'coef': clf.coef_[0].tolist()}

        val_metrics = compute_metrics(val_labels, fused_val)
        test_metrics = compute_metrics(test_labels, fused_test)
        print(f"Val  Macro AUROC: {val_metrics['macro']['auroc']:.3f}")
        print(f"Test Macro AUROC: {test_metrics['macro']['auroc']:.3f}")
        print(f"Test Macro F1:    {test_metrics['macro']['f1']:.3f}")

        subout = os.path.join(OUT, 'fusion', fusion_name)
        os.makedirs(subout, exist_ok=True)
        np.savez(os.path.join(subout, 'test_outputs.npz'),
                 ecg_ids=test_ecg_ids, probs=fused_test,
                 preds=(fused_test >= 0.5).astype(int), labels=test_labels)
        np.savez(os.path.join(subout, 'val_outputs.npz'),
                 ecg_ids=val_ecg_ids, probs=fused_val,
                 preds=(fused_val >= 0.5).astype(int), labels=val_labels)
        with open(os.path.join(subout, 'metrics.json'), 'w') as f:
            json.dump({'val': val_metrics, 'test': test_metrics, 'coefficients': coeffs}, f, indent=2)
        results[fusion_name] = test_metrics['macro']

    with open(os.path.join(OUT, 'fusion', 'summary.json'), 'w') as f:
        json.dump(results, f, indent=2)


if __name__ == '__main__':
    main()
