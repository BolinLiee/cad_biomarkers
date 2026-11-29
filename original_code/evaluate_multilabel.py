"""
Evaluate calibration, confidence-aware selective classification, and cross-representation
agreement for the multi-label PTB-XL task.

Key definitions:
- "High-confidence positive-call rate" is the fraction of class-level decisions
  (label positions) that exceed a per-class probability threshold chosen to reach
  a target precision on the validation set.
- "High-confidence negative-call rate" is the fraction of class-level decisions
  whose probability is below a threshold chosen to reach a target negative-predictive
  value (NPV) on the validation set.
- "Unclassified / review rate" = 1 - positive-call-rate - negative-call-rate.
"""
import os
import json
import numpy as np
import pandas as pd
from sklearn.metrics import precision_recall_curve, brier_score_loss, log_loss, accuracy_score
from sklearn.metrics import precision_score, recall_score, f1_score

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = os.path.join(BASE, 'results', 'exp30_multilabel')
SUPERCLASSES = ['NORM', 'MI', 'STTC', 'CD', 'HYP']


def align_outputs(path, target_ecg_ids):
    data = np.load(path)
    ids = data['ecg_ids']
    order = {eid: i for i, eid in enumerate(ids)}
    idx = [order[e] for e in target_ecg_ids]
    return data['probs'][idx], data['labels'][idx]


def multiclass_brier(probs, labels):
    return float(np.mean([brier_score_loss(labels[:, i], probs[:, i]) for i in range(labels.shape[1])]))


def multiclass_nll(probs, labels, eps=1e-7):
    nlls = []
    for i in range(labels.shape[1]):
        p = np.clip(probs[:, i], eps, 1 - eps)
        nlls.append(log_loss(labels[:, i], p))
    return float(np.mean(nlls))


def multiclass_ece(probs, labels, n_bins=15):
    eces = []
    for i in range(labels.shape[1]):
        bin_boundaries = np.linspace(0, 1, n_bins + 1)
        ece = 0.0
        for b in range(n_bins):
            in_bin = (probs[:, i] > bin_boundaries[b]) & (probs[:, i] <= bin_boundaries[b + 1])
            prop = in_bin.mean()
            if prop > 0:
                avg_conf = probs[:, i][in_bin].mean()
                avg_acc = labels[:, i][in_bin].mean()
                ece += np.abs(avg_conf - avg_acc) * prop
        eces.append(ece)
    return float(np.mean(eces))


def find_positive_threshold(probs, labels, target_precision):
    """Threshold on validation set achieving at least target precision with max recall."""
    precision, recall, thresholds = precision_recall_curve(labels, probs)
    valid = precision[:-1] >= target_precision
    if not valid.any():
        return 1.0
    best_idx = np.where(valid)[0][np.argmax(recall[:-1][valid])]
    return float(thresholds[best_idx])


def find_negative_threshold(probs, labels, target_npv, pos_th=None):
    """Highest threshold below which NPV is at least target_npv.

    NPV = P(label=0 | prob <= t).  Scanning from high to low probabilities and
    choosing the last (largest) t that still satisfies NPV >= target_npv
    maximizes the fraction of samples that can be confidently called negative
    while preserving the NPV guarantee.  The returned threshold is capped below
    pos_th (if provided) so that negative and positive decision regions do not
    overlap.
    """
    sorted_idx = np.argsort(probs)
    probs_sorted = probs[sorted_idx]
    labels_sorted = labels[sorted_idx]
    best_t = 0.0
    cumulative_neg = 0  # number of negative labels with prob <= current t
    cumulative_n = 0
    upper_bound = pos_th - 1e-6 if pos_th is not None else 1.0
    for i in range(len(probs_sorted)):
        if probs_sorted[i] > upper_bound:
            continue
        cumulative_n += 1
        if labels_sorted[i] == 0:
            cumulative_neg += 1
        npv = cumulative_neg / cumulative_n if cumulative_n > 0 else 1.0
        if npv >= target_npv:
            best_t = float(probs_sorted[i])
        else:
            break
    return best_t


def apply_selective_thresholds(probs, labels, pos_thresholds, neg_thresholds):
    """Return positive-call rate, negative-call rate, review rate, and accuracies."""
    n = probs.shape[0] * probs.shape[1]
    pos_mask = np.zeros_like(probs, dtype=bool)
    neg_mask = np.zeros_like(probs, dtype=bool)
    for i, sc in enumerate(SUPERCLASSES):
        pos_mask[:, i] = probs[:, i] >= pos_thresholds[i]
        neg_mask[:, i] = probs[:, i] <= neg_thresholds[i]
    # A label position cannot be both; if both true (rare), treat as uncertain
    both = pos_mask & neg_mask
    pos_mask = pos_mask & ~both
    neg_mask = neg_mask & ~both
    review_mask = ~(pos_mask | neg_mask)

    pos_acc = labels[pos_mask].mean() if pos_mask.any() else np.nan
    neg_acc = 1.0 - labels[neg_mask].mean() if neg_mask.any() else np.nan
    return {
        'positive_call_rate': float(pos_mask.sum() / n),
        'negative_call_rate': float(neg_mask.sum() / n),
        'review_rate': float(review_mask.sum() / n),
        'positive_call_accuracy': float(pos_acc),
        'negative_call_accuracy': float(neg_acc),
    }


def main():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    val_mask = meta['split'] == 'val'
    test_mask = meta['split'] == 'test'
    val_ecg_ids = meta.loc[val_mask, 'ecg_id'].values
    test_ecg_ids = meta.loc[test_mask, 'ecg_id'].values

    models = {
        'CNN1D_v2': os.path.join(OUT, 'cnn1d_v2', 'test_outputs.npz'),
        'hand88': os.path.join(OUT, 'hand88', 'test_outputs.npz'),
        'hand131': os.path.join(OUT, 'hand131', 'test_outputs.npz'),
        'stacking': os.path.join(OUT, 'fusion', 'all_three', 'test_outputs.npz'),
    }
    val_models = {
        'CNN1D_v2': os.path.join(OUT, 'cnn1d_v2', 'val_outputs.npz'),
        'hand88': os.path.join(OUT, 'hand88', 'val_outputs.npz'),
        'hand131': os.path.join(OUT, 'hand131', 'val_outputs.npz'),
        'stacking': os.path.join(OUT, 'fusion', 'all_three', 'val_outputs.npz'),
    }

    # Calibration metrics
    cal_rows = []
    for name, path in models.items():
        probs, labels = align_outputs(path, test_ecg_ids)
        cal_rows.append({
            'Model': name,
            'Mean Brier': round(multiclass_brier(probs, labels), 4),
            'Mean NLL': round(multiclass_nll(probs, labels), 4),
            'ECE (15 bins)': round(multiclass_ece(probs, labels, n_bins=15), 4),
        })
    cal_df = pd.DataFrame(cal_rows)
    cal_df.to_csv(os.path.join(OUT, 'calibration_metrics.csv'), index=False)
    print("Calibration metrics:")
    print(cal_df)

    # Bilateral thresholds on validation, evaluate on test
    targets = [0.85, 0.90, 0.95]
    threshold_rows = []
    for class_i, sc in enumerate(SUPERCLASSES):
        val_probs, val_labels = align_outputs(val_models['stacking'], val_ecg_ids)
        test_probs, test_labels = align_outputs(models['stacking'], test_ecg_ids)
        for target in targets:
            pos_th = find_positive_threshold(val_probs[:, class_i], val_labels[:, class_i], target)
            neg_th = find_negative_threshold(val_probs[:, class_i], val_labels[:, class_i], target, pos_th=pos_th)
            auto = test_probs[:, class_i] >= pos_th
            n_auto = int(auto.sum())
            rate = n_auto / len(test_probs)
            acc = test_labels[:, class_i][auto].mean() if n_auto > 0 else 0.0
            threshold_rows.append({
                'Class': sc,
                'Precision target': target,
                'NPV target': target,
                'Positive threshold': round(pos_th, 3),
                'Negative threshold': round(neg_th, 3),
                'Positive-call rate': round(rate, 3),
                'Positive-call accuracy': round(acc, 3),
                'N positive calls': n_auto,
            })
    thresh_df = pd.DataFrame(threshold_rows)
    thresh_df.to_csv(os.path.join(OUT, 'per_class_thresholds.csv'), index=False)
    print("\nPer-class thresholds (stacking):")
    print(thresh_df)

    # ECG-level selective classification.
    # Each class-level decision is either high-confidence positive, high-confidence
    # negative, or uncertain.  An ECG is sent to review if any class is uncertain.
    # Otherwise it is high-confidence positive if at least one class is positive,
    # and high-confidence negative if all classes are negative.
    sel_rows = []
    for target in targets:
        val_probs, val_labels = align_outputs(val_models['stacking'], val_ecg_ids)
        pos_ths = []
        for i, sc in enumerate(SUPERCLASSES):
            pos_ths.append(find_positive_threshold(val_probs[:, i], val_labels[:, i], target))
        pos_ths = np.array(pos_ths)
        neg_ths = []
        for i, sc in enumerate(SUPERCLASSES):
            neg_ths.append(find_negative_threshold(val_probs[:, i], val_labels[:, i], target, pos_th=pos_ths[i]))
        neg_ths = np.array(neg_ths)

        test_probs, test_labels = align_outputs(models['stacking'], test_ecg_ids)
        pos_mask = test_probs >= pos_ths
        neg_mask = test_probs <= neg_ths
        # A position cannot be both confidently positive and confidently negative.
        # If both (rare, when pos_th == neg_th), mark as uncertain.
        both = pos_mask & neg_mask
        pos_mask = pos_mask & ~both
        neg_mask = neg_mask & ~both
        uncertain_mask = ~(pos_mask | neg_mask)

        # ECG-level decision
        any_uncertain = uncertain_mask.any(axis=1)
        any_pos = pos_mask.any(axis=1)
        all_neg = neg_mask.all(axis=1)
        # all_neg implies no positive and no uncertain
        confident = ~any_uncertain
        review = any_uncertain
        pos_ecg = confident & any_pos
        neg_ecg = confident & all_neg
        # Sanity: pos_ecg and neg_ecg should be disjoint
        sel_rows.append({
            'Target precision/NPV': target,
            'ECG-level confident rate': round(confident.mean(), 3),
            'ECG-level review rate': round(review.mean(), 3),
            'High-confidence positive fraction': round(pos_ecg.mean(), 3),
            'High-confidence negative fraction': round(neg_ecg.mean(), 3),
        })
    sel_df = pd.DataFrame(sel_rows)
    sel_df.to_csv(os.path.join(OUT, 'selective_classification.csv'), index=False)
    print("\nECG-level selective classification:")
    print(sel_df)

    # Agreement analysis: deep vs hand88 per class
    deep_probs, labels = align_outputs(models['CNN1D_v2'], test_ecg_ids)
    hand_probs, _ = align_outputs(models['hand88'], test_ecg_ids)
    agreement_rows = []
    for i, sc in enumerate(SUPERCLASSES):
        deep_pred = (deep_probs[:, i] >= 0.5).astype(int)
        hand_pred = (hand_probs[:, i] >= 0.5).astype(int)
        agree = deep_pred == hand_pred
        agree_frac = agree.mean()
        acc_agree = accuracy_score(labels[:, i][agree], deep_pred[agree])
        acc_disagree = accuracy_score(labels[:, i][~agree], deep_pred[~agree])
        both_pos = (deep_pred == 1) & (hand_pred == 1)
        prec_both_pos = labels[:, i][both_pos].mean() if both_pos.any() else 0.0
        agreement_rows.append({
            'Class': sc,
            'Agreement fraction': round(agree_frac, 3),
            'Accuracy when agree': round(acc_agree, 3),
            'Accuracy when disagree': round(acc_disagree, 3),
            'Both positive precision': round(prec_both_pos, 3),
        })
    agree_df = pd.DataFrame(agreement_rows)
    agree_df.to_csv(os.path.join(OUT, 'agreement_analysis.csv'), index=False)
    print("\nAgreement analysis (deep vs hand88):")
    print(agree_df)

    summary = {
        'calibration': cal_df.to_dict(orient='records'),
        'thresholds': thresh_df.to_dict(orient='records'),
        'selective_classification': sel_df.to_dict(orient='records'),
        'agreement': agree_df.to_dict(orient='records'),
    }
    with open(os.path.join(OUT, 'evaluation_summary.json'), 'w') as f:
        json.dump(summary, f, indent=2)


if __name__ == '__main__':
    main()
