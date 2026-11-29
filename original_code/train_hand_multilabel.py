"""
Train one-vs-rest XGBoost classifiers for the 5 official PTB-XL superclasses
using hand-crafted features (88-dim and 131-dim).

Generates out-of-fold (OOF) predictions on folds 1-8 for stacking training,
and final predictions on fold 9 and fold 10.
"""
import os
import json
import joblib
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score
from xgboost import XGBClassifier

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = os.path.join(BASE, 'results', 'exp30_multilabel')
SUPERCLASSES = ['NORM', 'MI', 'STTC', 'CD', 'HYP']


def load_features(feature_csv, meta):
    df = pd.read_csv(feature_csv)
    df = df.merge(meta[['ecg_id', 'split', 'strat_fold']], on='ecg_id', how='right')
    exclude = {'ecg_id', 'superclass', 'split', 'strat_fold', 'filename_lr', 'filename_hr'}
    feat_cols = [c for c in df.columns if c not in exclude]
    X = df[feat_cols].values.astype(np.float32)
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    return X, df['ecg_id'].values, df['split'].values, df['strat_fold'].values, feat_cols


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


def train_one_xgboost(X_train, y_train, X_val, y_val):
    """Return a fitted one-vs-rest dict of classifiers and validation probabilities."""
    probs_val = np.zeros((len(X_val), len(SUPERCLASSES)), dtype=np.float32)
    models = {}
    for i, sc in enumerate(SUPERCLASSES):
        clf = XGBClassifier(
            n_estimators=300,
            max_depth=5,
            learning_rate=0.08,
            subsample=0.8,
            colsample_bytree=0.8,
            objective='binary:logistic',
            eval_metric='logloss',
            random_state=42,
            n_jobs=4,
            use_label_encoder=False,
        )
        clf.fit(X_train, y_train[:, i],
                eval_set=[(X_val, y_val[:, i])], verbose=False)
        probs_val[:, i] = clf.predict_proba(X_val)[:, 1]
        models[sc] = clf
    return models, probs_val


def main():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    labels = pd.read_csv(os.path.join(OUT, 'labels.csv'))[SUPERCLASSES].values.astype(int)
    ecg_ids = meta['ecg_id'].values

    for feat_name, feat_csv in [
        ('hand88', os.path.join(OUT, 'handcrafted_features.csv')),
        ('hand131', os.path.join(OUT, 'enhanced_handcrafted_features.csv')),
    ]:
        print(f"\n=== {feat_name} ===")
        X, feat_ecg_ids, splits, strat_folds, feat_cols = load_features(feat_csv, meta)
        order_map = {eid: i for i, eid in enumerate(feat_ecg_ids)}
        idx = [order_map[e] for e in ecg_ids]
        X = X[idx]
        splits = splits[idx]
        strat_folds = strat_folds[idx]

        dev_mask = splits == 'train'
        val_mask = splits == 'val'
        test_mask = splits == 'test'

        # OOF predictions on folds 1-8 for stacking training
        oof_probs = np.zeros((dev_mask.sum(), len(SUPERCLASSES)), dtype=np.float32)
        dev_ecg_ids = ecg_ids[dev_mask]
        dev_labels = labels[dev_mask]
        dev_folds = strat_folds[dev_mask]
        for held_fold in sorted(np.unique(dev_folds)):
            print(f"  OOF fold {held_fold}")
            train_fold_mask = dev_folds != held_fold
            val_fold_mask = dev_folds == held_fold
            _, probs_val = train_one_xgboost(
                X[dev_mask][train_fold_mask], dev_labels[train_fold_mask],
                X[dev_mask][val_fold_mask], dev_labels[val_fold_mask]
            )
            oof_probs[val_fold_mask] = probs_val

        # Final models trained on all folds 1-8, evaluated on fold 9 and 10
        print("  Final models (folds 1-8 -> 9/10)")
        models, probs_val = train_one_xgboost(
            X[dev_mask], labels[dev_mask],
            X[val_mask], labels[val_mask]
        )
        probs_test = np.zeros((test_mask.sum(), len(SUPERCLASSES)), dtype=np.float32)
        for i, sc in enumerate(SUPERCLASSES):
            probs_test[:, i] = models[sc].predict_proba(X[test_mask])[:, 1]

        val_metrics = compute_metrics(labels[val_mask], probs_val)
        test_metrics = compute_metrics(labels[test_mask], probs_test)
        print(f"Val  Macro AUROC: {val_metrics['macro']['auroc']:.3f}")
        print(f"Test Macro AUROC: {test_metrics['macro']['auroc']:.3f}")
        print(f"Test Macro F1:    {test_metrics['macro']['f1']:.3f}")

        subout = os.path.join(OUT, feat_name)
        os.makedirs(subout, exist_ok=True)

        # Save OOF, val, test outputs
        np.savez(os.path.join(subout, 'oof_outputs.npz'),
                 ecg_ids=dev_ecg_ids, probs=oof_probs,
                 preds=(oof_probs >= 0.5).astype(int), labels=dev_labels)
        np.savez(os.path.join(subout, 'val_outputs.npz'),
                 ecg_ids=ecg_ids[val_mask], probs=probs_val,
                 preds=(probs_val >= 0.5).astype(int), labels=labels[val_mask])
        np.savez(os.path.join(subout, 'test_outputs.npz'),
                 ecg_ids=ecg_ids[test_mask], probs=probs_test,
                 preds=(probs_test >= 0.5).astype(int), labels=labels[test_mask])
        with open(os.path.join(subout, 'metrics.json'), 'w') as f:
            json.dump({'val': val_metrics, 'test': test_metrics}, f, indent=2)
        joblib.dump(models, os.path.join(subout, 'models.joblib'))

        # Feature importance summary
        imp = np.zeros(len(feat_cols))
        for i, sc in enumerate(SUPERCLASSES):
            imp += models[sc].feature_importances_
        imp /= len(SUPERCLASSES)
        pd.DataFrame({'feature': feat_cols, 'importance': imp}).sort_values(
            'importance', ascending=False
        ).to_csv(os.path.join(subout, 'feature_importance.csv'), index=False)


if __name__ == '__main__':
    main()
