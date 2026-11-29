"""
Compute cross-representation alignment metrics between CNN1D_v2 embeddings
and hand-crafted features on the locked patient-level test set, including
permutation baselines for CKA and CCA.
"""
import os
import json
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge, LogisticRegression
from sklearn.metrics import r2_score, accuracy_score
from scipy.linalg import orthogonal_procrustes
from scipy.stats import pearsonr
from sklearn.cross_decomposition import CCA

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = os.path.join(BASE, 'results', 'exp30_multilabel')
SUPERCLASSES = ['NORM', 'MI', 'STTC', 'CD', 'HYP']


def cka(X, Y):
    X = X - X.mean(axis=0, keepdims=True)
    Y = Y - Y.mean(axis=0, keepdims=True)
    xx = X @ X.T
    yy = Y @ Y.T
    xy = X.T @ Y
    return float(np.sum(xy * xy) / np.sqrt(np.sum(xx * xx) * np.sum(yy * yy)))


def procrustes_distance(X, Y, n_components=20):
    k = min(n_components, X.shape[1], Y.shape[1], X.shape[0] - 1)
    pca_X = PCA(n_components=k).fit_transform(StandardScaler().fit_transform(X))
    pca_Y = PCA(n_components=k).fit_transform(StandardScaler().fit_transform(Y))
    R, _ = orthogonal_procrustes(pca_X, pca_Y)
    aligned = pca_X @ R
    mse = float(np.mean(np.sum((aligned - pca_Y) ** 2, axis=1)))
    ref = float(np.mean(np.sum(pca_Y ** 2, axis=1)))
    norm_mse = mse / ref if ref > 0 else np.nan
    return mse, norm_mse


def linear_probe_r2(X, Y):
    Xs = StandardScaler().fit_transform(X)
    Ys = StandardScaler().fit_transform(Y)
    model = Ridge(alpha=1.0)
    model.fit(Xs, Ys)
    pred = model.predict(Xs)
    return float(r2_score(Ys, pred, multioutput='uniform_average'))


def linear_probe_acc(X, y):
    Xs = StandardScaler().fit_transform(X)
    model = LogisticRegression(max_iter=1000)
    model.fit(Xs, y)
    return float(accuracy_score(y, model.predict(Xs)))


def cca_mean(X, Y, n_components=10):
    k = min(n_components, X.shape[1], Y.shape[1])
    Xs = StandardScaler().fit_transform(X)
    Ys = StandardScaler().fit_transform(Y)
    cca = CCA(n_components=k)
    cca.fit(Xs, Ys)
    Xc = Xs @ cca.x_rotations_
    Yc = Ys @ cca.y_rotations_
    corrs = [pearsonr(Xc[:, i], Yc[:, i])[0] for i in range(k)]
    return float(np.mean(corrs))


def main():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    test_mask = meta['split'] == 'test'
    test_ecg_ids = meta.loc[test_mask, 'ecg_id'].values

    deep = np.load(os.path.join(OUT, 'cnn1d_v2', 'test_outputs.npz'))
    hand_df = pd.read_csv(os.path.join(OUT, 'handcrafted_features.csv'))
    feat_cols = [c for c in hand_df.columns if c not in {'ecg_id'}]

    order = {eid: i for i, eid in enumerate(deep['ecg_ids'])}
    idx = [order[e] for e in test_ecg_ids]
    deep_feats = deep['features'][idx]
    hand_df = hand_df.set_index('ecg_id').loc[test_ecg_ids].reset_index()
    hand_feats = hand_df[feat_cols].values.astype(np.float32)
    hand_feats = np.nan_to_num(hand_feats, nan=0.0, posinf=0.0, neginf=0.0)
    labels = deep['labels'][idx]

    metrics = {}
    metrics['CKA'] = cka(deep_feats, hand_feats)
    mse, norm_mse = procrustes_distance(deep_feats, hand_feats)
    metrics['Procrustes_MSE'] = mse
    metrics['Procrustes_norm_MSE'] = norm_mse
    metrics['LinearProbe_R2'] = linear_probe_r2(deep_feats, hand_feats)
    metrics['LinearProbe_Acc_HandFeatures'] = linear_probe_acc(hand_feats, labels.argmax(axis=1))
    metrics['LinearProbe_Acc_DeepFeatures'] = linear_probe_acc(deep_feats, labels.argmax(axis=1))
    metrics['CCA_mean_top10'] = cca_mean(deep_feats, hand_feats)

    rng = np.random.default_rng(42)
    n_perm = 100
    perm_cka = []
    perm_cca = []
    for _ in range(n_perm):
        perm_idx = rng.permutation(len(deep_feats))
        perm_cka.append(cka(deep_feats, hand_feats[perm_idx]))
        perm_cca.append(cca_mean(deep_feats, hand_feats[perm_idx]))
    metrics['CKA_baseline_mean'] = float(np.mean(perm_cka))
    metrics['CKA_baseline_std'] = float(np.std(perm_cka))
    metrics['CCA_baseline_mean'] = float(np.mean(perm_cca))
    metrics['CCA_baseline_std'] = float(np.std(perm_cca))

    print('Alignment metrics:')
    for k, v in metrics.items():
        print(f"  {k}: {v:.4f}" if isinstance(v, float) else f"  {k}: {v}")

    with open(os.path.join(OUT, 'alignment_metrics.json'), 'w') as f:
        json.dump(metrics, f, indent=2)


if __name__ == '__main__':
    main()
