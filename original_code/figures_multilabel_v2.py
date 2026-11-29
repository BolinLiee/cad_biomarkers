"""
Richer, non-bar-chart visualizations for the multi-label PTB-XL manuscript.
"""
import os
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from sklearn.metrics import roc_curve, auc, precision_recall_curve, confusion_matrix
import joblib
import shap

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = os.path.join(BASE, 'results', 'exp30_multilabel')
FIG_OUT = os.path.join(OUT, 'figures')
os.makedirs(FIG_OUT, exist_ok=True)

SUPERCLASSES = ['NORM', 'MI', 'STTC', 'CD', 'HYP']
MODELS = ['CNN1D_v2', 'hand88', 'hand131', 'stacking']
MODEL_COLORS = {'CNN1D_v2': '#1f77b4', 'hand88': '#ff7f0e', 'hand131': '#2ca02c', 'stacking': '#d62728'}

def align_outputs(path, target_ecg_ids):
    data = np.load(path)
    order = {eid: i for i, eid in enumerate(data['ecg_ids'])}
    idx = [order[e] for e in target_ecg_ids]
    return data['probs'][idx], data['labels'][idx]

def load_all(meta):
    test_mask = meta['split'] == 'test'
    test_ecg_ids = meta.loc[test_mask, 'ecg_id'].values
    out = {}
    for m in ['CNN1D_v2', 'hand88', 'hand131']:
        path = os.path.join(OUT, {'CNN1D_v2':'cnn1d_v2','hand88':'hand88','hand131':'hand131'}[m], 'test_outputs.npz')
        out[m] = align_outputs(path, test_ecg_ids)
    out['stacking'] = align_outputs(os.path.join(OUT, 'fusion', 'all_three', 'test_outputs.npz'), test_ecg_ids)
    return out

# ------------------------- Figure 1: Performance -------------------------
def figure1():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    data = load_all(meta)
    with open(os.path.join(OUT, 'bootstrap_cis.json'), 'r') as f:
        cis = json.load(f)

    fig = plt.figure(figsize=(10, 10))
    gs = gridspec.GridSpec(2, 2, figure=fig)

    # a) per-class AUROC heatmap
    ax1 = fig.add_subplot(gs[0, 0])
    auroc_mat = np.zeros((len(MODELS), len(SUPERCLASSES)))
    for i, m in enumerate(MODELS):
        probs, labels = data[m]
        for j, sc in enumerate(SUPERCLASSES):
            auroc_mat[i, j] = cis[m]['point'][sc]['auroc']
    im = ax1.imshow(auroc_mat, cmap='YlGnBu', vmin=0.8, vmax=1.0)
    ax1.set_xticks(np.arange(len(SUPERCLASSES)))
    ax1.set_yticks(np.arange(len(MODELS)))
    ax1.set_xticklabels(SUPERCLASSES)
    ax1.set_yticklabels(MODELS)
    for i in range(len(MODELS)):
        for j in range(len(SUPERCLASSES)):
            ax1.text(j, i, f"{auroc_mat[i,j]:.2f}", ha='center', va='center', color='black', fontsize=9)
    ax1.set_title('Per-class AUROC')
    plt.colorbar(im, ax=ax1, fraction=0.046)
    ax1.text(-0.15, 1.02, 'a', transform=ax1.transAxes, fontsize=14, fontweight='bold')

    # b) macro metrics bar with CI
    ax2 = fig.add_subplot(gs[0, 1])
    x = np.arange(3)
    width = 0.2
    for i, m in enumerate(MODELS):
        macro = [cis[m]['point']['macro'][k] for k in ['auroc','auprc','f1']]
        lo = [cis[m]['point']['macro'][k] - cis[m]['ci']['macro'][k][0] for k in ['auroc','auprc','f1']]
        hi = [cis[m]['ci']['macro'][k][1] - cis[m]['point']['macro'][k] for k in ['auroc','auprc','f1']]
        ax2.bar(x + i*width, macro, width, yerr=[lo, hi], label=m, color=MODEL_COLORS[m], capsize=3)
    ax2.set_ylabel('Score')
    ax2.set_title('Macro-averaged performance')
    ax2.set_xticks(x + width*1.5)
    ax2.set_xticklabels(['AUROC','AUPRC','F1'])
    ax2.set_ylim([0.5, 1.0])
    ax2.legend(loc='upper right')
    ax2.text(-0.15, 1.02, 'b', transform=ax2.transAxes, fontsize=14, fontweight='bold')

    # c) ROC curves for stacking
    ax3 = fig.add_subplot(gs[1, :])
    probs, labels = data['stacking']
    for j, sc in enumerate(SUPERCLASSES):
        fpr, tpr, _ = roc_curve(labels[:, j], probs[:, j])
        ax3.plot(fpr, tpr, label=f"{sc} (AUC={cis['stacking']['point'][sc]['auroc']:.2f})")
    ax3.plot([0, 1], [0, 1], 'k--', lw=1)
    ax3.set_xlabel('False positive rate')
    ax3.set_ylabel('True positive rate')
    ax3.set_title('ROC curves for stacking fusion')
    ax3.legend(loc='lower right')
    ax3.text(-0.08, 1.02, 'c', transform=ax3.transAxes, fontsize=14, fontweight='bold')

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_OUT, 'Figure2.png'), dpi=300, bbox_inches='tight')
    fig.savefig(os.path.join(FIG_OUT, 'Figure2.tiff'), dpi=300, bbox_inches='tight')
    plt.close()
    print('Saved Figure2')

# ------------------------- Figure 2: Alignment & agreement -------------------------
def figure2():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    data = load_all(meta)
    with open(os.path.join(OUT, 'alignment_metrics.json'), 'r') as f:
        align = json.load(f)
    agree = pd.read_csv(os.path.join(OUT, 'agreement_analysis.csv'))

    fig = plt.figure(figsize=(11, 9))
    gs = gridspec.GridSpec(2, 2, figure=fig)

    # a) source probability correlation heatmap
    ax1 = fig.add_subplot(gs[0, 0])
    sources = ['CNN1D_v2', 'hand88', 'hand131']
    corr_mat = np.zeros((len(sources), len(sources)))
    vecs = []
    for s in sources:
        p, _ = data[s]
        vecs.append(p.ravel())
    for i in range(len(sources)):
        for j in range(len(sources)):
            corr_mat[i, j] = np.corrcoef(vecs[i], vecs[j])[0, 1]
    im1 = ax1.imshow(corr_mat, cmap='RdYlBu_r', vmin=0, vmax=1)
    ax1.set_xticks(np.arange(len(sources)))
    ax1.set_yticks(np.arange(len(sources)))
    ax1.set_xticklabels(sources)
    ax1.set_yticklabels(sources)
    for i in range(len(sources)):
        for j in range(len(sources)):
            ax1.text(j, i, f"{corr_mat[i,j]:.2f}", ha='center', va='center', color='black', fontsize=10)
    ax1.set_title('Probability correlation across sources')
    plt.colorbar(im1, ax=ax1, fraction=0.046)
    ax1.text(-0.15, 1.02, 'a', transform=ax1.transAxes, fontsize=14, fontweight='bold')

    # b) per-class deep-hand88 correlation
    ax2 = fig.add_subplot(gs[0, 1])
    deep_p, _ = data['CNN1D_v2']
    hand_p, _ = data['hand88']
    corrs = [np.corrcoef(deep_p[:, j], hand_p[:, j])[0, 1] for j in range(len(SUPERCLASSES))]
    ax2.bar(SUPERCLASSES, corrs, color='steelblue')
    ax2.set_ylabel('Pearson r')
    ax2.set_title('Deep vs hand88 probability correlation per class')
    ax2.set_ylim([0, 1])
    ax2.text(-0.15, 1.02, 'b', transform=ax2.transAxes, fontsize=14, fontweight='bold')

    # c) alignment metrics vs baselines
    ax3 = fig.add_subplot(gs[1, 0])
    names = ['CKA', 'CCA\ntop-10']
    obs = [align['CKA'], align['CCA_mean_top10']]
    base = [align['CKA_baseline_mean'], align['CCA_baseline_mean']]
    x = np.arange(len(names))
    w = 0.35
    ax3.bar(x - w/2, obs, w, label='Observed', color='#1f77b4')
    ax3.bar(x + w/2, base, w, label='Permutation baseline', color='#ff7f0e')
    ax3.set_ylabel('Score')
    ax3.set_title('Cross-representation alignment')
    ax3.set_xticks(x)
    ax3.set_xticklabels(names)
    ax3.legend()
    ax3.text(-0.15, 1.02, 'c', transform=ax3.transAxes, fontsize=14, fontweight='bold')

    # d) agreement heatmap (models x classes) - only deep vs hand88
    ax4 = fig.add_subplot(gs[1, 1])
    mat = np.zeros((3, len(SUPERCLASSES)))
    for j, sc in enumerate(SUPERCLASSES):
        mat[0, j] = agree.loc[j, 'Agreement fraction']
        mat[1, j] = agree.loc[j, 'Accuracy when agree']
        mat[2, j] = agree.loc[j, 'Accuracy when disagree']
    im4 = ax4.imshow(mat, cmap='RdYlGn', vmin=0, vmax=1)
    ax4.set_xticks(np.arange(len(SUPERCLASSES)))
    ax4.set_yticks(np.arange(3))
    ax4.set_xticklabels(SUPERCLASSES)
    ax4.set_yticklabels(['Agreement\nfraction', 'Accuracy\nwhen agree', 'Accuracy\nwhen disagree'])
    for i in range(3):
        for j in range(len(SUPERCLASSES)):
            ax4.text(j, i, f"{mat[i,j]:.2f}", ha='center', va='center', color='black', fontsize=9)
    ax4.set_title('Deep vs hand88 agreement')
    plt.colorbar(im4, ax=ax4, fraction=0.046)
    ax4.text(-0.15, 1.02, 'd', transform=ax4.transAxes, fontsize=14, fontweight='bold')

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_OUT, 'Figure3.png'), dpi=300, bbox_inches='tight')
    fig.savefig(os.path.join(FIG_OUT, 'Figure3.tiff'), dpi=300, bbox_inches='tight')
    plt.close()
    print('Saved Figure3')

# ------------------------- Figure 3: Risk stratification -------------------------
def figure3():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    data = load_all(meta)
    probs, labels = data['stacking']

    fig = plt.figure(figsize=(11, 9))
    gs = gridspec.GridSpec(2, 2, figure=fig)

    # a) PR curves
    ax1 = fig.add_subplot(gs[0, :])
    for j, sc in enumerate(SUPERCLASSES):
        prec, rec, _ = precision_recall_curve(labels[:, j], probs[:, j])
        ax1.plot(rec, prec, label=sc)
    ax1.set_xlabel('Recall')
    ax1.set_ylabel('Precision')
    ax1.set_title('Precision-recall curves (stacking)')
    ax1.legend()
    ax1.text(-0.08, 1.02, 'a', transform=ax1.transAxes, fontsize=14, fontweight='bold')

    # b) auto-pass rate vs threshold
    ax2 = fig.add_subplot(gs[1, 0])
    for j, sc in enumerate(SUPERCLASSES):
        ths = np.linspace(0, 1, 101)
        rates = [(probs[:, j] >= t).mean() for t in ths]
        ax2.plot(ths, rates, label=sc)
    ax2.set_xlabel('Confidence threshold')
    ax2.set_ylabel('Positive-call rate')
    ax2.set_title('Positive-call rate vs threshold')
    ax2.legend(fontsize=8)
    ax2.text(-0.15, 1.02, 'b', transform=ax2.transAxes, fontsize=14, fontweight='bold')

    # c) auto-pass precision vs threshold
    ax3 = fig.add_subplot(gs[1, 1])
    for j, sc in enumerate(SUPERCLASSES):
        ths = np.linspace(0, 1, 101)
        precs = []
        for t in ths:
            auto = probs[:, j] >= t
            if auto.sum() == 0:
                precs.append(np.nan)
            else:
                precs.append(labels[:, j][auto].mean())
        ax3.plot(ths, precs, label=sc)
    ax3.axhline(0.9, color='k', linestyle='--', lw=1)
    ax3.set_xlabel('Confidence threshold')
    ax3.set_ylabel('Positive-call precision')
    ax3.set_title('Positive-call precision vs threshold')
    ax3.legend(fontsize=8)
    ax3.text(-0.15, 1.02, 'c', transform=ax3.transAxes, fontsize=14, fontweight='bold')

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_OUT, 'Figure4.png'), dpi=300, bbox_inches='tight')
    fig.savefig(os.path.join(FIG_OUT, 'Figure4.tiff'), dpi=300, bbox_inches='tight')
    plt.close()
    print('Saved Figure4')

# ------------------------- Figure 4: Interpretability -------------------------
def figure4():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    test_mask = meta['split'] == 'test'
    test_ecg_ids = meta.loc[test_mask, 'ecg_id'].values

    hand_df = pd.read_csv(os.path.join(OUT, 'handcrafted_features.csv'))
    exclude = {'ecg_id', 'superclass', 'filename_lr', 'filename_hr'}
    feat_cols = [c for c in hand_df.columns if c not in exclude]

    models = joblib.load(os.path.join(OUT, 'hand88', 'models.joblib'))
    hand_df = hand_df.set_index('ecg_id').loc[test_ecg_ids].reset_index()
    X = hand_df[feat_cols].values.astype(np.float32)
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)

    mean_abs = np.zeros((len(feat_cols), len(SUPERCLASSES)))
    for j, sc in enumerate(SUPERCLASSES):
        explainer = shap.Explainer(models[sc])
        sv = explainer(X).values
        mean_abs[:, j] = np.abs(sv).mean(axis=0)

    # top 20 features by row mean
    top_idx = np.argsort(mean_abs.mean(axis=1))[-20:][::-1]

    fig, ax = plt.subplots(figsize=(8, 8))
    im = ax.imshow(mean_abs[top_idx, :], cmap='YlOrRd', aspect='auto')
    ax.set_xticks(np.arange(len(SUPERCLASSES)))
    ax.set_xticklabels(SUPERCLASSES)
    ax.set_yticks(np.arange(20))
    ax.set_yticklabels([feat_cols[i] for i in top_idx])
    for i in range(20):
        for j in range(len(SUPERCLASSES)):
            ax.text(j, i, f"{mean_abs[top_idx[i], j]:.2f}", ha='center', va='center', color='black', fontsize=7)
    ax.set_title('Mean |SHAP value| of top 20 hand-crafted features per class')
    plt.colorbar(im, ax=ax, fraction=0.046)
    ax.text(-0.12, 1.02, 'a', transform=ax.transAxes, fontsize=14, fontweight='bold')
    plt.tight_layout()
    fig.savefig(os.path.join(FIG_OUT, 'Figure5.png'), dpi=300, bbox_inches='tight')
    fig.savefig(os.path.join(FIG_OUT, 'Figure5.tiff'), dpi=300, bbox_inches='tight')
    plt.close()
    print('Saved Figure5')

# ------------------------- Supplementary Figure 1: Calibration -------------------------
def supplementary1():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    data = load_all(meta)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    # a) reliability curves
    ax = axes[0]
    for name in ['CNN1D_v2', 'hand88', 'stacking']:
        probs, labels = data[name]
        all_probs = probs.ravel()
        all_labels = labels.ravel()
        bins = np.linspace(0, 1, 11)
        accs, confs = [], []
        for i in range(len(bins)-1):
            mask = (all_probs > bins[i]) & (all_probs <= bins[i+1])
            if mask.sum() > 0:
                accs.append(all_labels[mask].mean())
                confs.append(all_probs[mask].mean())
        ax.plot(confs, accs, marker='o', label=name, color=MODEL_COLORS[name])
    ax.plot([0, 1], [0, 1], 'k--', label='Perfect calibration')
    ax.set_xlabel('Mean predicted confidence')
    ax.set_ylabel('Observed accuracy')
    ax.set_title('Reliability curves (all classes pooled)')
    ax.legend()
    ax.text(-0.12, 1.02, 'a', transform=ax.transAxes, fontsize=14, fontweight='bold')

    # b) stacking per-class reliability diagram
    ax = axes[1]
    probs, labels = data['stacking']
    width = 0.08
    x = np.arange(len(SUPERCLASSES))
    for b in range(5):
        lo = b * 0.2
        hi = lo + 0.2
        accs = []
        for j in range(len(SUPERCLASSES)):
            mask = (probs[:, j] > lo) & (probs[:, j] <= hi)
            accs.append(labels[:, j][mask].mean() if mask.sum() > 0 else np.nan)
        ax.bar(x + (b-2)*width, accs, width, label=f'{lo:.1f}–{hi:.1f}')
    ax.plot(x, [0.1, 0.3, 0.5, 0.7, 0.9], 'k--', lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels(SUPERCLASSES)
    ax.set_ylabel('Observed accuracy')
    ax.set_xlabel('Superclass')
    ax.set_title('Stacking reliability diagram per class')
    ax.legend(title='Confidence bin', fontsize=7)
    ax.text(-0.12, 1.02, 'b', transform=ax.transAxes, fontsize=14, fontweight='bold')

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_OUT, 'SupplementaryFigure1.png'), dpi=300, bbox_inches='tight')
    fig.savefig(os.path.join(FIG_OUT, 'SupplementaryFigure1.tiff'), dpi=300, bbox_inches='tight')
    plt.close()
    print('Saved SupplementaryFigure1')

# ------------------------- Supplementary Figure 2: Confusion & ablation -------------------------
def supplementary2():
    meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
    data = load_all(meta)
    with open(os.path.join(OUT, 'fusion', 'summary.json'), 'r') as f:
        fusion_summary = json.load(f)

    # Landscape layout: ablation heatmap on top, 5 confusion matrices in one row below
    fig = plt.figure(figsize=(14, 7))
    gs = gridspec.GridSpec(2, 5, figure=fig, height_ratios=[1.1, 1], hspace=0.35, wspace=0.35)

    # a) fusion ablation heatmap spanning the top row
    ax = fig.add_subplot(gs[0, :])
    names = list(fusion_summary.keys())
    pretty_names = [n.replace('_', ' ') for n in names]
    mat = np.array([[fusion_summary[n]['auroc'], fusion_summary[n]['auprc'], fusion_summary[n]['f1']] for n in names])
    im = ax.imshow(mat, cmap='YlGnBu', vmin=0.6, vmax=1.0, aspect='auto')
    ax.set_xticks(np.arange(3))
    ax.set_xticklabels(['AUROC', 'AUPRC', 'F1'])
    ax.set_yticks(np.arange(len(names)))
    ax.set_yticklabels(pretty_names, fontsize=9)
    for i in range(len(names)):
        for j in range(3):
            ax.text(j, i, f"{mat[i,j]:.3f}", ha='center', va='center', color='black', fontsize=9)
    ax.set_title('Fusion ablation', pad=10)
    cbar = plt.colorbar(im, ax=ax, fraction=0.02, pad=0.02)
    cbar.set_label('Score', rotation=270, labelpad=15)
    ax.text(-0.03, 1.06, 'a', transform=ax.transAxes, fontsize=14, fontweight='bold', va='top')

    # b-f) per-class binary confusion matrices for stacking at threshold 0.5
    probs, labels = data['stacking']
    preds = (probs >= 0.5).astype(int)
    for j, sc in enumerate(SUPERCLASSES):
        ax = fig.add_subplot(gs[1, j])
        cm = confusion_matrix(labels[:, j], preds[:, j])
        im2 = ax.imshow(cm, cmap='Blues', vmin=0)
        ax.set_xticks([0, 1])
        ax.set_yticks([0, 1])
        ax.set_xticklabels(['Pred 0', 'Pred 1'], fontsize=9)
        ax.set_yticklabels(['True 0', 'True 1'], fontsize=9)
        for ii in range(2):
            for jj in range(2):
                ax.text(jj, ii, str(cm[ii, jj]), ha='center', va='center', color='black', fontsize=11)
        ax.set_title(sc, fontsize=11)
        label = chr(ord('b') + j)
        ax.text(-0.18, 1.06, label, transform=ax.transAxes, fontsize=14, fontweight='bold', va='top')

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_OUT, 'SupplementaryFigure2.png'), dpi=300, bbox_inches='tight')
    fig.savefig(os.path.join(FIG_OUT, 'SupplementaryFigure2.tiff'), dpi=300, bbox_inches='tight')
    plt.close()
    print('Saved SupplementaryFigure2')


def main():
    figure1()
    figure2()
    figure3()
    figure4()
    supplementary1()
    supplementary2()
    print('All richer figures saved to', FIG_OUT)

if __name__ == '__main__':
    main()
