"""
Extract hand-crafted ECG features for the full official PTB-XL multi-label subset.

Produces:
  - results/exp30_multilabel/handcrafted_features.csv      (88-dim base set)
  - results/exp30_multilabel/enhanced_handcrafted_features.csv  (131-dim enhanced set)

The feature definitions mirror exp03 and exp10 from the original experiments, but
are computed on all 21,388 records with an official multi-label mapping.
"""
import os
import json
import numpy as np
import pandas as pd
import wfdb
import neurokit2 as nk
from scipy import stats
from scipy.signal import correlate
from multiprocessing import Pool, cpu_count

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = os.path.join(BASE, 'results', 'exp30_multilabel')
os.makedirs(OUT, exist_ok=True)

RECORD_DIR = os.path.join(BASE, 'ptbxl', 'records100')
FS = 100
LEAD_NAMES = ['I', 'II', 'III', 'AVR', 'AVL', 'AVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6']


def load_signal(filename_lr):
    # filename_lr includes the 'records100/' prefix; RECORD_DIR already points to records100
    rel = filename_lr.replace('/', os.sep)
    if rel.startswith('records100' + os.sep):
        rel = rel[len('records100' + os.sep):]
    path = os.path.join(RECORD_DIR, rel)
    record = wfdb.rdrecord(path)
    return record.p_signal.astype(np.float32), record.sig_name


def base_features(sig12, sig_names):
    """88-dim base handcrafted features (exp03)."""
    feats = {}
    lead_ii = sig12[:, 1]

    # 1. Global 12-lead statistics (6 stats * 12 leads = 72)
    for i, name in enumerate(sig_names):
        s = sig12[:, i]
        feats[f'{name}_mean'] = np.mean(s)
        feats[f'{name}_std'] = np.std(s)
        feats[f'{name}_min'] = np.min(s)
        feats[f'{name}_max'] = np.max(s)
        feats[f'{name}_skew'] = stats.skew(s)
        feats[f'{name}_kurt'] = stats.kurtosis(s)

    # 2. HRV / interval features from lead II
    try:
        signals, info = nk.ecg_process(lead_ii, sampling_rate=FS)
        r_peaks = info['ECG_R_Peaks']
        feats['n_beats'] = len(r_peaks)

        if len(r_peaks) >= 2:
            rr = np.diff(r_peaks) / FS
            feats['hr_mean'] = 60.0 / np.mean(rr)
            feats['hr_std'] = 60.0 * np.std(rr) / np.mean(rr) ** 2
            feats['rr_mean'] = np.mean(rr)
            feats['rr_std'] = np.std(rr)
            feats['rmssd'] = np.sqrt(np.mean(np.diff(rr) ** 2))
            feats['pnn50'] = np.mean(np.abs(np.diff(rr)) > 0.05) * 100
        else:
            for k in ['hr_mean', 'hr_std', 'rr_mean', 'rr_std', 'rmssd', 'pnn50']:
                feats[k] = np.nan

        intervals = {'pr': [], 'qrs': [], 'qt': [], 'st': []}
        for i in range(len(r_peaks)):
            p_on = info.get('ECG_P_Onsets', [np.nan] * len(r_peaks))[i]
            r_on = info.get('ECG_R_Onsets', [np.nan] * len(r_peaks))[i]
            r_off = info.get('ECG_R_Offsets', [np.nan] * len(r_peaks))[i]
            t_off = info.get('ECG_T_Offsets', [np.nan] * len(r_peaks))[i]

            if not np.isnan(p_on) and not np.isnan(r_on):
                intervals['pr'].append((r_on - p_on) / FS * 1000)
            if not np.isnan(r_on) and not np.isnan(r_off):
                intervals['qrs'].append((r_off - r_on) / FS * 1000)
            if not np.isnan(r_on) and not np.isnan(t_off):
                qt = (t_off - r_on) / FS * 1000
                intervals['qt'].append(qt)
                rr_sec = np.mean(rr) if len(rr) > 0 else 1.0
                intervals['st'].append(qt / np.sqrt(rr_sec))

        for k in ['pr', 'qrs', 'qt', 'st']:
            arr = np.array(intervals[k], dtype=float)
            if len(arr) > 0:
                feats[f'{k}_mean'] = np.mean(arr)
                feats[f'{k}_std'] = np.std(arr)
            else:
                feats[f'{k}_mean'] = np.nan
                feats[f'{k}_std'] = np.nan

        feats['ecg_quality'] = np.nanmean(signals['ECG_Quality'].values)
    except Exception:
        for k in ['n_beats', 'hr_mean', 'hr_std', 'rr_mean', 'rr_std', 'rmssd', 'pnn50',
                  'pr_mean', 'pr_std', 'qrs_mean', 'qrs_std', 'qt_mean', 'qt_std',
                  'st_mean', 'st_std', 'ecg_quality']:
            feats[k] = np.nan

    return feats


def qrs_amplitude(sig):
    return sig.max() - sig.min()


def t_wave_amplitude(sig):
    return np.percentile(sig, 90) - np.percentile(sig, 10)


def qrs_area(sig):
    return np.sum(np.abs(sig - sig.mean()))


def axis_estimate(i_sig, avf_sig):
    i_net = i_sig.max() + i_sig.min()
    avf_net = avf_sig.max() + avf_sig.min()
    return np.degrees(np.arctan2(avf_net, i_net + 1e-9))


def lead_correlation(sig_a, sig_b):
    a = sig_a - sig_a.mean()
    b = sig_b - sig_b.mean()
    return np.sum(a * b) / (np.sqrt(np.sum(a ** 2)) * np.sqrt(np.sum(b ** 2)) + 1e-9)


def enhanced_features(sig12):
    """43-dim extra morphology features (exp10)."""
    feats = {}
    for i, name in enumerate(LEAD_NAMES):
        s = sig12[:, i]
        feats[f'{name}_qrs_amp'] = qrs_amplitude(s)
        feats[f'{name}_t_amp'] = t_wave_amplitude(s)
        feats[f'{name}_qrs_area'] = qrs_area(s)

    feats['frontal_axis'] = axis_estimate(sig12[:, 0], sig12[:, 5])
    feats['I_III_corr'] = lead_correlation(sig12[:, 0], sig12[:, 2])
    feats['I_aVF_corr'] = lead_correlation(sig12[:, 0], sig12[:, 5])
    feats['II_V5_corr'] = lead_correlation(sig12[:, 1], sig12[:, 10])
    feats['V1_V6_corr'] = lead_correlation(sig12[:, 6], sig12[:, 11])
    feats['I_III_ratio'] = feats['I_qrs_amp'] / (feats['III_qrs_amp'] + 1e-6)
    feats['aVR_aVF_ratio'] = feats['AVR_qrs_amp'] / (feats['AVF_qrs_amp'] + 1e-6)
    return feats


def extract_one(args):
    ecg_id, filename_lr = args
    try:
        sig12, sig_names = load_signal(filename_lr)
        feats = base_features(sig12, sig_names)
        feats.update(enhanced_features(sig12))
        feats['ecg_id'] = ecg_id
        return feats
    except Exception as e:
        print(f'Error on ecg_id {ecg_id}: {e}')
        return {'ecg_id': ecg_id}


def impute_median(df, exclude_cols):
    feat_cols = [c for c in df.columns if c not in exclude_cols]
    X = df[feat_cols].values.astype(np.float32)
    col_medians = np.nanmedian(X, axis=0)
    inds = np.where(np.isnan(X))
    X[inds] = np.take(col_medians, inds[1])
    df[feat_cols] = X
    return df


def main():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    print(f'Processing {len(meta)} records ...')

    records = list(meta[['ecg_id', 'filename_lr']].itertuples(index=False, name=None))

    n_workers = min(cpu_count(), 8)
    # Use small chunks for better load balancing; neurokit2 processing time is variable
    n_chunks = n_workers * 8
    chunk_size = max(1, int(np.ceil(len(records) / n_chunks)))
    chunks = [records[i:i + chunk_size] for i in range(0, len(records), chunk_size)]
    print(f'Using {n_workers} workers, {len(chunks)} chunks')

    rows = []
    with Pool(n_workers) as pool:
        for i, result in enumerate(pool.imap_unordered(extract_one_chunk, chunks), 1):
            rows.extend(result)
            if i % max(1, len(chunks) // 10) == 0:
                print(f'Completed {i}/{len(chunks)} chunks ({len(rows)}/{len(records)} records)')

    feature_df = pd.DataFrame(rows)
    feature_df = impute_median(feature_df, exclude_cols={'ecg_id'})

    # Define 88-dim base set (same columns as exp03)
    base_cols = []
    for name in ['I', 'II', 'III', 'AVR', 'AVL', 'AVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6']:
        for stat in ['mean', 'std', 'min', 'max', 'skew', 'kurt']:
            base_cols.append(f'{name}_{stat}')
    base_cols += ['n_beats', 'hr_mean', 'hr_std', 'rr_mean', 'rr_std', 'rmssd', 'pnn50',
                  'pr_mean', 'pr_std', 'qrs_mean', 'qrs_std', 'qt_mean', 'qt_std',
                  'st_mean', 'st_std', 'ecg_quality']

    base_df = feature_df[['ecg_id'] + [c for c in base_cols if c in feature_df.columns]].copy()
    base_df.to_csv(os.path.join(OUT, 'handcrafted_features.csv'), index=False)
    print('Saved handcrafted_features.csv:', base_df.shape)

    enhanced_df = feature_df.copy()
    enhanced_df.to_csv(os.path.join(OUT, 'enhanced_handcrafted_features.csv'), index=False)
    print('Saved enhanced_handcrafted_features.csv:', enhanced_df.shape)

    # Save matrices
    base_feat_cols = [c for c in base_df.columns if c != 'ecg_id']
    np.savez_compressed(os.path.join(OUT, 'handcrafted_matrix.npz'),
                        X=base_df[base_feat_cols].values.astype(np.float32),
                        columns=np.array(base_feat_cols),
                        ecg_ids=base_df['ecg_id'].values)

    enh_feat_cols = [c for c in enhanced_df.columns if c != 'ecg_id']
    np.savez_compressed(os.path.join(OUT, 'enhanced_handcrafted_matrix.npz'),
                        X=enhanced_df[enh_feat_cols].values.astype(np.float32),
                        columns=np.array(enh_feat_cols),
                        ecg_ids=enhanced_df['ecg_id'].values)


# Helper at module level for pickle compatibility
def extract_one_chunk(chunk):
    return [extract_one(r) for r in chunk]


if __name__ == '__main__':
    main()
