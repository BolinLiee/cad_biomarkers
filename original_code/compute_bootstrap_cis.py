"""
Compute 1,000-bootstrap 95% confidence intervals for multi-label test metrics,
plus paired bootstrap comparisons between stacking and single representations.
"""
import os
import json
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = os.path.join(BASE, 'results', 'exp30_multilabel')
SUPERCLASSES = ['NORM', 'MI', 'STTC', 'CD', 'HYP']


def align_outputs(path, target_ecg_ids):
    data = np.load(path)
    ids = data['ecg_ids']
    order = {eid: i for i, eid in enumerate(ids)}
    idx = [order[e] for e in target_ecg_ids]
    return data['probs'][idx], data['labels'][idx]


def compute_metrics(probs, labels):
    preds = (probs >= 0.5).astype(int)
    metrics = {}
    for i, sc in enumerate(SUPERCLASSES):
        try:
            auroc = roc_auc_score(labels[:, i], probs[:, i])
        except ValueError:
            auroc = np.nan
        metrics[sc] = {
            'auroc': float(auroc),
            'auprc': float(average_precision_score(labels[:, i], probs[:, i])),
            'f1': float(f1_score(labels[:, i], preds[:, i], zero_division=0)),
        }
    metrics['macro'] = {
        'auroc': float(np.nanmean([metrics[sc]['auroc'] for sc in SUPERCLASSES])),
        'auprc': float(np.nanmean([metrics[sc]['auprc'] for sc in SUPERCLASSES])),
        'f1': float(np.nanmean([metrics[sc]['f1'] for sc in SUPERCLASSES])),
    }
    return metrics


def bootstrap_ci(probs, labels, n_boot=1000, seed=42):
    rng = np.random.default_rng(seed)
    n = len(labels)
    macro_records = []
    per_class_records = {sc: [] for sc in SUPERCLASSES}
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        m = compute_metrics(probs[idx], labels[idx])
        macro_records.append(m['macro'])
        for sc in SUPERCLASSES:
            per_class_records[sc].append(m[sc])

    def ci(vals):
        arr = np.array([v for v in vals if not np.isnan(v)])
        return float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))

    out = {'macro': {k: ci([r[k] for r in macro_records]) for k in ['auroc', 'auprc', 'f1']}}
    for sc in SUPERCLASSES:
        out[sc] = {k: ci([r[k] for r in per_class_records[sc]]) for k in ['auroc', 'auprc', 'f1']}
    return out


def paired_bootstrap_test(probs_a, probs_b, labels, n_boot=1000, seed=42):
    """Paired bootstrap for delta metrics (a - b) and two-sided p-value."""
    rng = np.random.default_rng(seed)
    n = len(labels)
    diffs = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        m_a = compute_metrics(probs_a[idx], labels[idx])
        m_b = compute_metrics(probs_b[idx], labels[idx])
        diffs.append({
            'macro_auroc': m_a['macro']['auroc'] - m_b['macro']['auroc'],
            'macro_auprc': m_a['macro']['auprc'] - m_b['macro']['auprc'],
            'macro_f1': m_a['macro']['f1'] - m_b['macro']['f1'],
        })
    arr = np.array([d['macro_auroc'] for d in diffs])
    ci_low, ci_high = float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))
    p_value = float(2 * min(np.mean(arr <= 0), np.mean(arr >= 0)))
    return {
        'delta_macro_auroc': float(np.mean(arr)),
        'ci_low': ci_low,
        'ci_high': ci_high,
        'p_value': p_value,
    }


def main():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    test_mask = meta['split'] == 'test'
    test_ecg_ids = meta.loc[test_mask, 'ecg_id'].values

    models = {
        'CNN1D_v2': os.path.join(OUT, 'cnn1d_v2', 'test_outputs.npz'),
        'hand88': os.path.join(OUT, 'hand88', 'test_outputs.npz'),
        'hand131': os.path.join(OUT, 'hand131', 'test_outputs.npz'),
        'stacking': os.path.join(OUT, 'fusion', 'all_three', 'test_outputs.npz'),
    }

    probs_dict = {}
    results = {}
    for name, path in models.items():
        probs, labels = align_outputs(path, test_ecg_ids)
        probs_dict[name] = probs
        point = compute_metrics(probs, labels)
        cis = bootstrap_ci(probs, labels)
        results[name] = {'point': point, 'ci': cis}
        print(f"{name}: macro AUROC={point['macro']['auroc']:.3f} [{cis['macro']['auroc'][0]:.3f}, {cis['macro']['auroc'][1]:.3f}]")

    # Paired comparisons: stacking vs each single representation
    comparisons = {}
    for comparator in ['CNN1D_v2', 'hand88', 'hand131']:
        cmp = paired_bootstrap_test(probs_dict['stacking'], probs_dict[comparator], labels)
        comparisons[f'stacking_vs_{comparator}'] = cmp
        print(f"stacking vs {comparator}: ΔAUROC={cmp['delta_macro_auroc']:.4f} [{cmp['ci_low']:.4f}, {cmp['ci_high']:.4f}], p={cmp['p_value']:.4f}")

    results['paired_comparisons'] = comparisons
    with open(os.path.join(OUT, 'bootstrap_cis.json'), 'w') as f:
        json.dump(results, f, indent=2)

    # Save a readable CSV of paired comparisons
    cmp_rows = []
    for key, val in comparisons.items():
        cmp_rows.append({
            'Comparison': key,
            'Delta macro AUROC': round(val['delta_macro_auroc'], 4),
            '95% CI low': round(val['ci_low'], 4),
            '95% CI high': round(val['ci_high'], 4),
            'p-value': round(val['p_value'], 4),
        })
    pd.DataFrame(cmp_rows).to_csv(os.path.join(OUT, 'paired_bootstrap_tests.csv'), index=False)


if __name__ == '__main__':
    main()
