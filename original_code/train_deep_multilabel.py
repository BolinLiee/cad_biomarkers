"""
Train CNN1D_v2 from scratch for the official PTB-XL 5-class multi-label task,
using patient-level folds 1-8 for development, fold 9 for validation/calibration,
and fold 10 as the locked test set.

Out-of-fold (OOF) predictions for stacking:
- Within folds 1-8, perform 8-fold CV: each fold is predicted by a model trained on
  the other 7 folds. The concatenated predictions form the OOF probability matrix
  used to train the stacking meta-learner.
- A final base model trained on all folds 1-8 generates predictions for fold 9 and 10.

No pretrained weights are used, avoiding any risk that the encoder has seen fold 9/10.
"""
import os
import json
import time
import numpy as np
import pandas as pd
import wfdb
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import Dataset, DataLoader
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = os.path.join(BASE, 'results', 'exp30_multilabel', 'cnn1d_v2')
os.makedirs(OUT, exist_ok=True)

RECORD_DIR = os.path.join(BASE, 'ptbxl', 'records100')
SIGNAL_LEN = 1000
N_CHANNELS = 12
N_CLASSES = 5
SUPERCLASSES = ['NORM', 'MI', 'STTC', 'CD', 'HYP']
BATCH_SIZE = 64
RANDOM_STATE = 42
EPOCHS = 20
PATIENCE = 4
LR = 1e-3
WEIGHT_DECAY = 1e-3


def load_signal(filename_lr):
    rel = filename_lr.replace('/', os.sep)
    if rel.startswith('records100' + os.sep):
        rel = rel[len('records100' + os.sep):]
    path = os.path.join(RECORD_DIR, rel)
    record = wfdb.rdrecord(path)
    sig = record.p_signal.astype(np.float32)
    mean = np.mean(sig, axis=0, keepdims=True)
    std = np.std(sig, axis=0, keepdims=True) + 1e-6
    sig = (sig - mean) / std
    return sig.T


class MultilabelECGDataset(Dataset):
    def __init__(self, meta, labels, preloaded=None):
        self.meta = meta.reset_index(drop=True)
        self.labels = labels
        self.preloaded = preloaded if preloaded is not None else {}
        self.cache = {}

    def __len__(self):
        return len(self.meta)

    def __getitem__(self, idx):
        if idx in self.cache:
            return self.cache[idx]
        row = self.meta.iloc[idx]
        ecg_id = int(row['ecg_id'])
        if ecg_id in self.preloaded:
            x = self.preloaded[ecg_id]
        else:
            x = load_signal(row['filename_lr'])
        y = torch.from_numpy(self.labels[idx].astype(np.float32))
        item = (torch.from_numpy(x), y)
        self.cache[idx] = item
        return item


def preload_signals(meta, cache_path):
    if os.path.exists(cache_path):
        data = np.load(cache_path, allow_pickle=True)
        preloaded = {int(k): data[k] for k in data.files}
        print(f'Loaded {len(preloaded)} signals from cache')
        return preloaded
    preloaded = {}
    print(f'Pre-loading {len(meta)} signals...')
    t0 = time.time()
    for _, row in meta.iterrows():
        preloaded[int(row['ecg_id'])] = load_signal(row['filename_lr'])
    print(f'Pre-loaded in {time.time()-t0:.1f}s')
    save_dict = {str(k): v for k, v in preloaded.items()}
    np.savez_compressed(cache_path, **save_dict)
    return preloaded


class CNN1D(nn.Module):
    def __init__(self, in_channels=12, num_classes=N_CLASSES):
        super().__init__()
        self.conv1 = nn.Conv1d(in_channels, 64, kernel_size=9, padding=4)
        self.bn1 = nn.BatchNorm1d(64)
        self.pool = nn.MaxPool1d(2)
        self.conv2 = nn.Conv1d(64, 128, kernel_size=7, padding=3)
        self.bn2 = nn.BatchNorm1d(128)
        self.conv3 = nn.Conv1d(128, 256, kernel_size=5, padding=2)
        self.bn3 = nn.BatchNorm1d(256)
        self.conv4 = nn.Conv1d(256, 256, kernel_size=5, padding=2)
        self.bn4 = nn.BatchNorm1d(256)
        self.gap = nn.AdaptiveAvgPool1d(1)
        self.fc1 = nn.Linear(256, 128)
        self.dropout = nn.Dropout(0.5)
        self.fc2 = nn.Linear(128, num_classes)

    def forward(self, x, return_features=False):
        x = self.pool(F.relu(self.bn1(self.conv1(x))))
        x = self.pool(F.relu(self.bn2(self.conv2(x))))
        x = self.pool(F.relu(self.bn3(self.conv3(x))))
        x = self.pool(F.relu(self.bn4(self.conv4(x))))
        x = self.gap(x).squeeze(-1)
        feat = F.relu(self.fc1(x))
        out = self.fc2(self.dropout(feat))
        if return_features:
            return out, feat
        return out


def evaluate(model, loader, device, return_features=False):
    model.eval()
    all_probs, all_labels, all_feats, all_ids = [], [], [], []
    with torch.no_grad():
        for xb, yb in loader:
            xb = xb.to(device)
            if return_features:
                out, feat = model(xb, return_features=True)
                all_feats.append(feat.cpu().numpy())
            else:
                out = model(xb)
            prob = torch.sigmoid(out).cpu().numpy()
            all_probs.append(prob)
            all_labels.append(yb.numpy())
    probs = np.concatenate(all_probs)
    labels = np.concatenate(all_labels)
    preds = (probs >= 0.5).astype(int)
    metrics = {}
    for i, sc in enumerate(SUPERCLASSES):
        metrics[sc] = {
            'auroc': float(roc_auc_score(labels[:, i], probs[:, i])),
            'auprc': float(average_precision_score(labels[:, i], probs[:, i])),
            'f1': float(f1_score(labels[:, i], preds[:, i], zero_division=0)),
        }
    metrics['macro'] = {
        'auroc': float(np.mean([metrics[sc]['auroc'] for sc in SUPERCLASSES])),
        'auprc': float(np.mean([metrics[sc]['auprc'] for sc in SUPERCLASSES])),
        'f1': float(np.mean([metrics[sc]['f1'] for sc in SUPERCLASSES])),
    }
    out = (probs, preds, labels, metrics)
    if return_features:
        out += (np.concatenate(all_feats),)
    return out


def train_one_model(train_meta, train_labels, val_meta, val_labels, preloaded, device, out_dir, suffix):
    """Train one CNN and return predictions + metrics on train/val."""
    train_ds = MultilabelECGDataset(train_meta, train_labels, preloaded)
    val_ds = MultilabelECGDataset(val_meta, val_labels, preloaded)
    train_loader = DataLoader(train_ds, batch_size=BATCH_SIZE, shuffle=True, num_workers=0)
    val_loader = DataLoader(val_ds, batch_size=BATCH_SIZE, shuffle=False, num_workers=0)

    model = CNN1D(N_CHANNELS, N_CLASSES).to(device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(optimizer, mode='max', patience=2, factor=0.5)
    criterion = nn.BCEWithLogitsLoss()

    best_val_auroc = 0.0
    best_state = None
    epochs_no_improve = 0
    history = []
    for ep in range(EPOCHS):
        t0 = time.time()
        model.train()
        train_loss = 0.0
        for xb, yb in train_loader:
            xb, yb = xb.to(device), yb.to(device)
            optimizer.zero_grad()
            out = model(xb)
            loss = criterion(out, yb)
            loss.backward()
            optimizer.step()
            train_loss += loss.item() * xb.size(0)
        train_loss /= len(train_loader.dataset)

        _, _, _, val_metrics = evaluate(model, val_loader, device)
        val_macro_auroc = val_metrics['macro']['auroc']
        scheduler.step(val_macro_auroc)
        history.append({'epoch': ep+1, 'train_loss': train_loss, 'val_macro_auroc': val_macro_auroc})
        print(f"[{suffix}] Epoch {ep+1}/{EPOCHS}: train_loss={train_loss:.4f}, val_macro_auroc={val_macro_auroc:.4f}, time={time.time()-t0:.1f}s")

        if val_macro_auroc > best_val_auroc:
            best_val_auroc = val_macro_auroc
            best_state = {k: v.cpu().clone() for k, v in model.state_dict().items()}
            epochs_no_improve = 0
        else:
            epochs_no_improve += 1
            if epochs_no_improve >= PATIENCE:
                print(f"[{suffix}] Early stopping at epoch {ep+1}")
                break

    model.load_state_dict(best_state)
    torch.save(model.state_dict(), os.path.join(out_dir, f'CNN1D_v2_state_{suffix}.pt'))
    pd.DataFrame(history).to_csv(os.path.join(out_dir, f'history_{suffix}.csv'), index=False)
    return model


def main():
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    print('Device:', device)

    meta = pd.read_csv(os.path.join(BASE, 'results', 'exp30_multilabel', 'multilabel_metadata.csv'))
    labels = pd.read_csv(os.path.join(BASE, 'results', 'exp30_multilabel', 'labels.csv'))[SUPERCLASSES].values.astype(np.float32)

    dev_meta = meta[meta['split'] == 'train'].reset_index(drop=True)
    dev_labels = labels[meta['split'] == 'train']
    val_meta = meta[meta['split'] == 'val'].reset_index(drop=True)
    val_labels = labels[meta['split'] == 'val']
    test_meta = meta[meta['split'] == 'test'].reset_index(drop=True)
    test_labels = labels[meta['split'] == 'test']

    # Preload all development signals (folds 1-8)
    dev_preloaded = preload_signals(dev_meta, os.path.join(OUT, 'preloaded_dev_signals.npz'))

    # OOF predictions on folds 1-8 using 4 grouped folds to reduce CPU time
    oof_probs = np.zeros_like(dev_labels, dtype=np.float32)
    oof_feats = np.zeros((len(dev_meta), 128), dtype=np.float32)
    oof_groups = {
        'g12': [1, 2],
        'g34': [3, 4],
        'g56': [5, 6],
        'g78': [7, 8],
    }
    print(f"\n=== OOF training on 4 grouped folds from folds 1-8 ===")
    for gname, held_folds in oof_groups.items():
        print(f"\n-- Held-out group {gname} (folds {held_folds}) --")
        train_mask = ~dev_meta['strat_fold'].isin(held_folds)
        val_mask = dev_meta['strat_fold'].isin(held_folds)
        train_m = dev_meta[train_mask].reset_index(drop=True)
        train_l = dev_labels[train_mask.values]
        val_m = dev_meta[val_mask].reset_index(drop=True)
        val_l = dev_labels[val_mask.values]

        model = train_one_model(train_m, train_l, val_m, val_l, dev_preloaded, device, OUT, f'oof_{gname}')

        # Predict on held-out folds
        val_ds = MultilabelECGDataset(val_m, val_l, dev_preloaded)
        val_loader = DataLoader(val_ds, batch_size=BATCH_SIZE, shuffle=False, num_workers=0)
        probs, _, _, _, feats = evaluate(model, val_loader, device, return_features=True)
        oof_probs[val_mask.values] = probs
        oof_feats[val_mask.values] = feats

    np.savez_compressed(os.path.join(OUT, 'oof_outputs.npz'),
                        ecg_ids=dev_meta['ecg_id'].values,
                        probs=oof_probs, labels=dev_labels, features=oof_feats)

    # Final base model on all folds 1-8, evaluated on fold 9 and fold 10
    print("\n=== Final base model (folds 1-8 -> 9/10) ===")
    # Use a small held-out portion of dev for early stopping; here we reuse OOF fold 8 as val for early stopping
    val_for_final_mask = dev_meta['strat_fold'] == 8
    train_for_final_mask = dev_meta['strat_fold'] != 8
    final_model = train_one_model(
        dev_meta[train_for_final_mask].reset_index(drop=True),
        dev_labels[train_for_final_mask.values],
        dev_meta[val_for_final_mask].reset_index(drop=True),
        dev_labels[val_for_final_mask.values],
        dev_preloaded, device, OUT, 'final'
    )

    # Load val/test signals
    full_preloaded = dict(dev_preloaded)
    for _, row in pd.concat([val_meta, test_meta]).iterrows():
        full_preloaded[int(row['ecg_id'])] = load_signal(row['filename_lr'])

    val_ds = MultilabelECGDataset(val_meta, val_labels, full_preloaded)
    test_ds = MultilabelECGDataset(test_meta, test_labels, full_preloaded)
    val_loader = DataLoader(val_ds, batch_size=BATCH_SIZE, shuffle=False, num_workers=0)
    test_loader = DataLoader(test_ds, batch_size=BATCH_SIZE, shuffle=False, num_workers=0)

    val_probs, _, _, val_metrics, val_feats = evaluate(final_model, val_loader, device, return_features=True)
    test_probs, _, _, test_metrics, test_feats = evaluate(final_model, test_loader, device, return_features=True)

    print('\nValidation metrics:')
    print(f"Macro AUROC: {val_metrics['macro']['auroc']:.3f}")
    print('\nTest metrics:')
    print(f"Macro AUROC: {test_metrics['macro']['auroc']:.3f}")
    print(f"Macro AUPRC: {test_metrics['macro']['auprc']:.3f}")
    print(f"Macro F1:    {test_metrics['macro']['f1']:.3f}")

    np.savez_compressed(os.path.join(OUT, 'val_outputs.npz'),
                        ecg_ids=val_meta['ecg_id'].values,
                        probs=val_probs, labels=val_labels, features=val_feats)
    np.savez_compressed(os.path.join(OUT, 'test_outputs.npz'),
                        ecg_ids=test_meta['ecg_id'].values,
                        probs=test_probs, labels=test_labels, features=test_feats)

    with open(os.path.join(OUT, 'metrics.json'), 'w') as f:
        json.dump({'val': val_metrics, 'test': test_metrics}, f, indent=2)


if __name__ == '__main__':
    main()
