"""
Build manuscript_main.docx and manuscript_supplementary.docx for the
PTB-XL five-superclass multi-label analysis.
"""
import os
import shutil
import json
import re
import numpy as np
import pandas as pd
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = os.path.join(BASE, 'results', 'exp30_multilabel')
JOURNAL = os.path.join(BASE, 'Draft', 'Journal')
FIG_SRC = os.path.join(OUT, 'figures')
FIG_DST = os.path.join(JOURNAL, 'Figures')
TABLES_DIR = os.path.join(JOURNAL, 'Tables')
SUPERCLASSES = ['NORM', 'MI', 'STTC', 'CD', 'HYP']

# Ensure figure and table directories
for d in [os.path.join(FIG_DST, 'Main'), os.path.join(FIG_DST, 'Supplementary'), TABLES_DIR]:
    os.makedirs(d, exist_ok=True)

# Copy figures
for f in ['Figure1.png','Figure2.png','Figure3.png','Figure4.png','Figure5.png','SupplementaryFigure1.png','SupplementaryFigure2.png']:
    src = os.path.join(FIG_SRC, f)
    dst = os.path.join(FIG_DST, 'Main' if f.startswith('Figure') else 'Supplementary', f)
    if os.path.exists(src):
        shutil.copy2(src, dst)
    # also copy tiff if available
    tiff = f.replace('.png', '.tiff')
    src_tiff = os.path.join(FIG_SRC, tiff)
    if os.path.exists(src_tiff):
        shutil.copy2(src_tiff, dst.replace('.png', '.tiff'))

# Load data
with open(os.path.join(OUT, 'data_summary.json'), 'r') as f:
    data_summary = json.load(f)
with open(os.path.join(OUT, 'bootstrap_cis.json'), 'r') as f:
    cis = json.load(f)
with open(os.path.join(OUT, 'alignment_metrics.json'), 'r') as f:
    align = json.load(f)
with open(os.path.join(OUT, 'fusion', 'summary.json'), 'r') as f:
    fusion_summary = json.load(f)
cal = pd.read_csv(os.path.join(OUT, 'calibration_metrics.csv'))
thresh = pd.read_csv(os.path.join(OUT, 'per_class_thresholds.csv'))
agree = pd.read_csv(os.path.join(OUT, 'agreement_analysis.csv'))
sel = pd.read_csv(os.path.join(OUT, 'selective_classification.csv'))
pb = pd.read_csv(os.path.join(OUT, 'paired_bootstrap_tests.csv'))

# Add per-split patient counts from metadata
meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))
pat_counts = meta.groupby('split')['patient_id'].nunique()
data_summary['train_patients'] = int(pat_counts.get('train', 0))
data_summary['val_patients'] = int(pat_counts.get('val', 0))
data_summary['test_patients'] = int(pat_counts.get('test', 0))

# Extract references from the canonical list if available, otherwise from existing docx
ref_list_path = os.path.join(JOURNAL, 'existing_refs.txt')
references = []
if os.path.exists(ref_list_path):
    with open(ref_list_path, 'r', encoding='utf-8') as f:
        references = [line.strip() for line in f if line.strip()]
elif os.path.exists(os.path.join(JOURNAL, 'manuscript_main.docx')):
    old_doc = Document(os.path.join(JOURNAL, 'manuscript_main.docx'))
    in_refs = False
    for p in old_doc.paragraphs:
        text = p.text.strip()
        if text.lower().startswith('references'):
            in_refs = True
            continue
        if in_refs and text:
            references.append(text)
else:
    print('Warning: no existing references file found; using placeholder list.')

# Helpers
def fmt_ci(point, lo, hi):
    return f"{point:.3f} ({lo:.3f}–{hi:.3f})"

def fmt_pct(x):
    return f"{x*100:.1f}%"

def add_heading(doc, text, level=1):
    return doc.add_heading(text, level=level)

def add_para(doc, text, style=None, bold=False, italic=False, align=None):
    p = doc.add_paragraph(text, style=style)
    if bold:
        p.runs[0].bold = True
    if italic:
        p.runs[0].italic = True
    if align is not None:
        p.alignment = align
    return p

def add_figure(doc, img_path, caption, width=Inches(6.0)):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run()
    run.add_picture(img_path, width=width)
    cap = doc.add_paragraph(caption)
    cap.alignment = WD_ALIGN_PARAGRAPH.LEFT
    return cap

TABLE_COUNTERS = {'main': 0, 'sup': 0}

def add_table(doc, headers, rows, kind='main', label=None):
    table = doc.add_table(rows=1, cols=len(headers))
    table.style = 'Light Grid Accent 1'
    hdr = table.rows[0].cells
    for i, h in enumerate(headers):
        hdr[i].text = str(h)
    for row in rows:
        cells = table.add_row().cells
        for i, v in enumerate(row):
            cells[i].text = str(v)
    # Save corresponding CSV
    TABLE_COUNTERS[kind] += 1
    prefix = f'Table{TABLE_COUNTERS[kind]}' if kind == 'main' else f'SupplementaryTable{TABLE_COUNTERS[kind]}'
    if label:
        prefix = f'{prefix}_{label}'
    csv_path = os.path.join(TABLES_DIR, f'{prefix}.csv')
    pd.DataFrame(rows, columns=headers).to_csv(csv_path, index=False)
    return table

# ===================== MAIN MANUSCRIPT =====================
doc = Document()

# Title
title = doc.add_paragraph()
title.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = title.add_run('Cross-Representation Agreement Enables Confidence-Aware Selective Classification of 12-Lead ECGs')
run.bold = True
run.font.size = Pt(16)
doc.add_paragraph()

# Abstract
add_heading(doc, 'Abstract', level=1)
add_para(doc, (
    "Background. Deep learning electrocardiogram (ECG) classifiers can achieve high discriminative "
    "accuracy, but their black-box nature limits clinical trust. We asked whether combining deep waveform "
    "representations with traditional signal-derived morphological features improves both "
    "classification performance and the reliability of model decisions."
))
add_para(doc, (
    "Methods. We used the PTB-XL dataset and defined a five-superclass multi-label task "
    "(normal ECG, myocardial infarction, ST/T change, conduction disturbance, hypertrophy). "
    f"All {data_summary['n_records']:,} records from {data_summary['n_patients']:,} patients that mapped "
    "to the five superclasses were retained. Labels were constructed by mapping any SCP-ECG code in "
    "scp_codes to its superclass via superclass_mapping.json; a likelihood of 0 means the code was "
    "unknown or not provided and was not treated as a negative label or used to exclude records. "
    "Records were split by the patient-level stratified folds into training (folds 1–8, "
    f"{data_summary['train_records']:,} records from {data_summary['train_patients']:,} patients), "
    f"validation (fold 9, {data_summary['val_records']:,} records from {data_summary['val_patients']:,} patients) "
    f"and a locked final test set (fold 10, {data_summary['test_records']:,} records from {data_summary['test_patients']:,} patients). "
    "A CNN1D_v2 waveform encoder was trained from scratch on folds 1–8, with four grouped out-of-fold "
    "folds inside folds 1–8 providing OOF probabilities for stacking. Hand-crafted 88-dimensional and "
    "131-dimensional morphological features were extracted for all retained records with neurokit2; "
    "one-vs-rest XGBoost classifiers were trained with 8-fold OOF predictions within folds 1–8. "
    "The three probability sources were fused by a per-class logistic regression. Confidence-aware "
    "selective classification used class-specific positive thresholds (chosen on fold 9 to reach 85%, "
    "90% or 95% precision) and negative thresholds (chosen on fold 9 to reach the same NPV target), "
    "yielding ECG-level high-confidence positive-call, negative-call and review rates."
))
add_para(doc, (
    "Results. The stacking fusion achieved a macro AUROC of "
    f"{cis['stacking']['point']['macro']['auroc']:.3f} "
    f"[{cis['stacking']['ci']['macro']['auroc'][0]:.3f}–{cis['stacking']['ci']['macro']['auroc'][1]:.3f}], "
    f"macro AUPRC of {cis['stacking']['point']['macro']['auprc']:.3f} and macro F1 of "
    f"{cis['stacking']['point']['macro']['f1']:.3f}, exceeding the deep-only model "
    f"(AUROC {cis['CNN1D_v2']['point']['macro']['auroc']:.3f} "
    f"[{cis['CNN1D_v2']['ci']['macro']['auroc'][0]:.3f}–{cis['CNN1D_v2']['ci']['macro']['auroc'][1]:.3f}]), "
    f"hand88 (AUROC {cis['hand88']['point']['macro']['auroc']:.3f}) and hand131 "
    f"(AUROC {cis['hand131']['point']['macro']['auroc']:.3f}). "
    f"Paired bootstrap tests confirmed the improvement over CNN1D_v2 "
    f"(ΔAUROC={pb.loc[pb['Comparison']=='stacking_vs_CNN1D_v2','Delta macro AUROC'].values[0]:.3f}, "
    f"p={pb.loc[pb['Comparison']=='stacking_vs_CNN1D_v2','p-value'].values[0]:.3f}), hand88 "
    f"(ΔAUROC={pb.loc[pb['Comparison']=='stacking_vs_hand88','Delta macro AUROC'].values[0]:.3f}, "
    f"p={pb.loc[pb['Comparison']=='stacking_vs_hand88','p-value'].values[0]:.3f}) and hand131 "
    f"(ΔAUROC={pb.loc[pb['Comparison']=='stacking_vs_hand131','Delta macro AUROC'].values[0]:.3f}, "
    f"p={pb.loc[pb['Comparison']=='stacking_vs_hand131','p-value'].values[0]:.3f}). "
    "Cross-representation agreement was a strong predictor of correctness: when deep and hand88 models "
    f"agreed, per-class accuracy ranged from {agree['Accuracy when agree'].min():.2f} to "
    f"{agree['Accuracy when agree'].max():.2f}, compared with "
    f"{agree['Accuracy when disagree'].min():.2f}–{agree['Accuracy when disagree'].max():.2f} when they disagreed. "
    "Class-specific confidence thresholds allowed a subset of predictions to be called high-confidence "
    "positive or negative; at the 90% precision/NPV target, "
    f"{sel.loc[sel['Target precision/NPV']==0.90,'ECG-level confident rate'].values[0]*100:.1f}% of ECGs "
    "were high-confidence and "
    f"{sel.loc[sel['Target precision/NPV']==0.90,'ECG-level review rate'].values[0]*100:.1f}% were routed to review."
))
add_para(doc, (
    "Conclusions. Fusing deep waveform and signal-derived morphological representations improves "
    "both discrimination and decision reliability for multi-label ECG classification. The framework "
    "provides a transparent, confidence-aware mechanism to route uncertain cases to expert review."
))

add_para(doc, (
    "Keywords. Electrocardiography; deep learning; multi-label classification; "
    "cross-representation alignment; selective classification; trustworthy artificial intelligence."
), italic=True)

# Introduction
add_heading(doc, 'Introduction', level=1)
add_para(doc, (
    "Accurate interpretation of the 12-lead electrocardiogram (ECG) remains central to cardiovascular "
    "care and clinical practice guidelines [1,2,3]. Automated ECG analysis has progressed rapidly from "
    "rule-based interpreters through classical machine learning to deep learning [3,17,23,48]. Convolutional and recurrent neural networks now approach or exceed human-level "
    "accuracy on large datasets for arrhythmia detection, myocardial infarction detection "
    "and cardiac function assessment [4,7,8,44,45,46]. These advances have fuelled expectations that AI-enabled "
    "ECG analysis could augment clinical workflow, reduce inter-reader variability and accelerate "
    "detection of life-threatening abnormalities [38,43,54,55,56]."
))
add_para(doc, (
    "Yet high accuracy alone is insufficient for deployment in safety-critical medicine. Deep models "
    "are often opaque, can produce over-confident predictions on out-of-distribution inputs and may "
    "embed biases that are difficult to detect without careful auditing [6,52,53]. Regulatory and "
    "ethical frameworks for medical AI therefore emphasize not only performance but also transparency, "
    "robustness and human oversight [14,19,58,59,60]. For ECG interpretation specifically, clinicians need "
    "to know when a model is likely to be correct and when an automated output should be treated with "
    "caution."
))
add_para(doc, (
    "A second limitation of much prior work is the reduction of ECG diagnosis to a single-label "
    "classification task. In clinical practice, multiple abnormalities frequently co-exist on the same "
    "tracing—for example, myocardial infarction may accompany conduction disturbance or ST/T change. "
    "Single-label formulations discard this co-morbidity structure and make performance metrics hard "
    "to interpret clinically [15,26,47]. The PTB-XL dataset addresses this by providing SCP-ECG diagnostic "
    "statements that map to five co-existing superclasses, enabling a more realistic multi-label "
    "formulation [5,13,25]."
))
add_para(doc, (
    "Here we re-examine ECG abnormality detection through the lens of trustworthy AI. We combine "
    "deep waveform representations with signal-derived morphological features, train the system on the "
    "five-superclass multi-label PTB-XL task and evaluate it with patient-level splits. Rather than "
    "pursuing raw accuracy alone, we ask whether fusing complementary representations improves both "
    "discrimination and the reliability of individual decisions. We further operationalize trustworthiness "
    "by quantifying cross-representation alignment, calibration and per-class confidence, and by routing "
    "uncertain predictions to expert review. Figure 1 summarizes the overall framework."
))
add_figure(doc, os.path.join(FIG_DST, 'Main', 'Figure1.png'),
           'Figure 1 | Study design overview. PTB-XL records were mapped to the five-superclass multi-label task '
           '(NORM, MI, STTC, CD, HYP) and split by patient into training, validation and test folds. Three parallel '
           'representation branches—deep waveform CNN1D_v2, 88-dimensional hand-crafted features and 131-dimensional '
           'hand-crafted features—each produce per-class probabilities. These probabilities are fused by a per-class '
           'logistic regression (stacking fusion). Cross-representation agreement and per-class confidence thresholds '
           'drive a confidence-aware selective classification decision, routing uncertain cases to expert review while '
           'automatically passing high-confidence predictions. '
           'CKA, centered kernel alignment; CCA, canonical correlation analysis; ECE, expected calibration error.',
           width=Inches(6.5))

# Methods
add_heading(doc, 'Methods', level=1)
add_heading(doc, 'Dataset and task definition', level=2)
add_para(doc, (
    "We used PTB-XL, a publicly available 12-lead ECG dataset of 21,799 records from 18,869 patients, "
    "sampled at 100 Hz over 10 seconds. PTB-XL provides SCP-ECG (Standard Communications Protocol for Computerized Electrocardiography) diagnostic statements for each record. "
    "We mapped the SCP-ECG statements to five diagnostic superclasses: "
    "normal ECG (NORM), myocardial infarction (MI), ST/T change (STTC), conduction disturbance (CD) "
    "and hypertrophy (HYP). Each record was assigned a five-dimensional binary label indicating the "
    "presence or absence of each superclass. Labels were constructed by mapping any SCP-ECG code in "
    "a record's scp_codes dictionary to its superclass via superclass_mapping.json. In the PTB-XL "
    "format a likelihood of 0 means the code was unknown or not provided; it was not treated as a "
    "negative label and was not used to filter or exclude records. Records that contained only unmapped "
    "SCP-ECG statements (for example, paced rhythm or atrial fibrillation without a co-occurring superclass) "
    "were excluded. "
    f"This retained {data_summary['n_records']:,} records from {data_summary['n_patients']:,} unique patients. "
    "We used the patient-level stratified folds: folds 1–8 for model training and development "
    f"({data_summary['train_records']:,} records from {data_summary['train_patients']:,} patients), "
    f"fold 9 for validation (calibration and threshold selection; {data_summary['val_records']:,} records "
    f"from {data_summary['val_patients']:,} patients), and fold 10 as the locked final test set "
    f"({data_summary['test_records']:,} records from {data_summary['test_patients']:,} patients). "
    "Because folds are stratified by patient, no patient appears in more than one split."
))

add_heading(doc, 'Signal preprocessing', level=2)
add_para(doc, (
    "Each 10-s, 12-lead signal was z-score normalized per lead, preserving the relative amplitude "
    "relationships between leads [12]. No additional filtering or resampling was applied."
))

add_heading(doc, 'Deep waveform model', level=2)
add_para(doc, (
    "The deep branch used a 1-D convolutional neural network (CNN1D_v2) with four convolutional blocks, "
    "global average pooling and a 128-unit fully connected layer. The final layer was replaced by five "
    "independent sigmoid outputs for the multi-label task. The network was trained from scratch on "
    "folds 1–8; no pretrained weights were used, so that no information from the validation or test "
    "patients leaked into the feature encoder. Training used binary cross-entropy, AdamW "
    "(learning rate 1e-3, weight decay 1e-3), batch size 64, and ReduceLROnPlateau, with early stopping "
    "(patience 4) for up to 20 epochs. To supply out-of-fold probabilities for stacking, "
    "folds 1–8 were further grouped into four OOF folds; each group was held out once while the "
    "remaining training folds were used to predict it."
))

add_heading(doc, 'Hand-crafted feature classifiers', level=2)
add_para(doc, (
    f"We extracted two sets of signal-derived morphological features for all {data_summary['n_records']:,} "
    "retained records using neurokit2: an original 88-dimensional set "
    "(lead-level mean, standard deviation, min, max, skewness and kurtosis for all 12 leads plus "
    "global P-QRS-T interval statistics) and an enhanced 131-dimensional set that adds additional "
    "amplitude and morphology descriptors. For each superclass we trained a one-vs-rest XGBoost "
    "binary classifier. Hand-crafted models used 8-fold out-of-fold predictions "
    "within folds 1–8 to generate training-set probabilities for the stacking meta-learner; training "
    "used an internal validation fold for early stopping."
))

add_heading(doc, 'Multi-representation fusion', level=2)
add_para(doc, (
    "We stacked the probability outputs of CNN1D_v2, hand88 and hand131 with a per-class logistic "
    "regression. The meta-learner was trained on the out-of-fold probabilities produced inside folds 1–8 "
    "(deep 4-group OOF and hand 8-fold OOF). The resulting fused probability was used for final "
    "prediction and confidence scoring; calibration and threshold selection were performed on fold 9, "
    "and final evaluation was performed on the held-out fold 10."
))

add_heading(doc, 'Evaluation and trustworthiness metrics', level=2)
add_para(doc, (
    "Primary metrics were per-class AUROC, AUPRC and F1, plus macro- and micro-averaged AUROC, AUPRC "
    "and F1. We report 1,000-bootstrap 95% confidence intervals (CIs) for macro metrics. "
    "Calibration was assessed with mean Brier score, negative log-likelihood (NLL) and expected "
    "calibration error (15 bins) [11,20,57]. "
    "Cross-representation alignment was quantified with centered kernel alignment (CKA), canonical "
    "correlation analysis (CCA, mean top-10), normalized Procrustes distance and linear-probe R²; each "
    "metric was compared with a permutation baseline. "
    "To operationalize trustworthy selective classification, we computed class-specific positive "
    "thresholds on the validation set that achieved 85%, 90% or 95% precision and class-specific "
    "negative thresholds that achieved the same negative predictive value (NPV) targets. At the ECG "
    "level, each superclass was independently called high-confidence positive, high-confidence negative "
    "or uncertain. An ECG was high-confidence only when every superclass was confidently classified; "
    "it was then labelled positive if at least one superclass was positive and negative if all "
    "superclasses were negative. Any ECG with at least one uncertain superclass was routed to expert "
    "review. We report the class-level positive-call rate and precision, the ECG-level high-confidence "
    "rate, and the high-confidence positive, high-confidence negative and review fractions on the "
    "test set. We also measured deep-vs-hand agreement fraction and accuracy on agreeing and "
    "disagreeing samples."
))

# Results
add_heading(doc, 'Results', level=1)
add_para(doc, (
    f"The retained dataset contained {data_summary['n_records']:,} records from "
    f"{data_summary['n_patients']:,} patients, with class prevalences ranging from "
    f"{min(data_summary['class_prevalence'].values())*100:.1f}% to "
    f"{max(data_summary['class_prevalence'].values())*100:.1f}%. "
    f"{data_summary['multilabel_fraction']*100:.1f}% of records carried more than one superclass label. "
    f"The patient-level split contained {data_summary['train_records']:,} / {data_summary['val_records']:,} / "
    f"{data_summary['test_records']:,} records and {data_summary['train_patients']:,} / "
    f"{data_summary['val_patients']:,} / {data_summary['test_patients']:,} patients in training, validation and test, respectively."
))

add_heading(doc, 'Single-representation and fusion performance', level=2)
add_para(doc, (
    "Table 1 summarizes test-set performance. The deep waveform model outperformed both hand-crafted "
    "feature sets on macro AUROC and AUPRC. The stacking fusion achieved the highest macro AUROC, AUPRC "
    "and F1, with the largest gains over the deep model in HYP and smaller gains in NORM and CD; MI and "
    "STTC were comparable between the two representations."
))

# Table 1
rows = []
for m in ['CNN1D_v2', 'hand88', 'hand131', 'stacking']:
    p = cis[m]['point']['macro']
    c = cis[m]['ci']['macro']
    rows.append([
        m,
        fmt_ci(p['auroc'], c['auroc'][0], c['auroc'][1]),
        f"{p['auprc']:.3f}",
        f"{p['f1']:.3f}",
    ])
add_table(doc, ['Model', 'Macro AUROC (95% CI)', 'Macro AUPRC', 'Macro F1'], rows)
add_para(doc, 'Table 1 | Macro-averaged test-set performance on the five-superclass multi-label task. AUROC values are reported with 1,000-bootstrap 95% confidence intervals (CIs).', align=WD_ALIGN_PARAGRAPH.LEFT)

# Paired bootstrap comparisons
pb_texts = []
for _, r in pb.iterrows():
    comp = r['Comparison'].replace('stacking_vs_', '')
    pb_texts.append(
        f"{comp} (ΔAUROC={r['Delta macro AUROC']:.3f}, 95% CI {r['95% CI low']:.3f}–{r['95% CI high']:.3f}, p={r['p-value']:.3f})"
    )
add_para(doc, (
    "Paired bootstrap tests showed that the stacking fusion improved macro AUROC over each single "
    "representation: " + '; '.join(pb_texts) + "."
))

add_para(doc, (
    "Stacking fusion achieved the strongest macro AUROC, AUPRC and F1 of any representation (Figure 2), "
    "with the largest per-class gain in HYP."
))
add_figure(doc, os.path.join(FIG_DST, 'Main', 'Figure2.png'),
           'Figure 2 | Model performance on the five-superclass multi-label task. a, Per-class AUROC heatmap across single representations and stacking fusion. b, Macro-averaged AUROC, AUPRC and F1 with 95% CIs. c, ROC curves for the stacking fusion model.')

add_heading(doc, 'Cross-representation alignment', level=2)
add_para(doc, (
    f"Deep embeddings and hand-crafted features showed clear but moderate alignment. CKA was "
    f"{align['CKA']:.3f} versus a permutation baseline of {align['CKA_baseline_mean']:.3f} "
    f"(±{align['CKA_baseline_std']:.3f}); CCA mean top-10 was {align['CCA_mean_top10']:.3f} versus "
    f"{align['CCA_baseline_mean']:.3f} (±{align['CCA_baseline_std']:.3f}). "
    f"The normalized Procrustes distance was {align['Procrustes_norm_MSE']:.3f}. "
    f"A ridge regression between the two representations achieved R²={align['LinearProbe_R2']:.3f}. "
    f"Logistic regressions trained on deep features and hand features to predict the presence of each "
    f"superclass achieved accuracies of {align['LinearProbe_Acc_DeepFeatures']:.1%} and "
    f"{align['LinearProbe_Acc_HandFeatures']:.1%}, respectively."
))
rows = [
    ['CKA', f"{align['CKA']:.4f}", f"{align['CKA_baseline_mean']:.4f} ± {align['CKA_baseline_std']:.4f}"],
    ['CCA mean top-10', f"{align['CCA_mean_top10']:.4f}", f"{align['CCA_baseline_mean']:.4f} ± {align['CCA_baseline_std']:.4f}"],
    ['Procrustes norm-MSE', f"{align['Procrustes_norm_MSE']:.4f}", '—'],
    ['Linear probe R²', f"{align['LinearProbe_R2']:.4f}", '—'],
    ['Linear-probe accuracy (deep features)', f"{align['LinearProbe_Acc_DeepFeatures']:.4f}", '—'],
    ['Linear-probe accuracy (hand features)', f"{align['LinearProbe_Acc_HandFeatures']:.4f}", '—'],
]
add_table(doc, ['Metric', 'Observed', 'Permutation baseline'], rows)
add_para(doc, (
    'Table 2 | Cross-representation alignment between deep waveform embeddings and hand-crafted features on the test set. '
    'Higher CKA and CCA values indicate greater alignment; the Procrustes norm-MSE is normalized by the centroid scale. '
    'Linear-probe accuracy is the accuracy of a logistic regression trained on the indicated representation '
    'to predict the presence of each superclass.'
), align=WD_ALIGN_PARAGRAPH.LEFT)

add_figure(doc, os.path.join(FIG_DST, 'Main', 'Figure3.png'),
           'Figure 3 | Cross-representation alignment and agreement. a, Pairwise correlation of predicted probabilities across the three source models. b, Deep versus hand88 probability correlation per superclass. c, CKA and CCA mean top-10 against permutation baselines. d, Per-class agreement fraction, accuracy when deep and hand88 predictions agree, and accuracy when they disagree.')

add_heading(doc, 'Calibration', level=2)
add_para(doc, (
    "Table 3 reports calibration metrics. The deep model was the best calibrated by Brier score, NLL "
    "and ECE; the stacking fusion improved discrimination but at the cost of reduced calibration, "
    "suggesting that temperature scaling or isotonic regression would be useful before deployment."
))
rows = []
for _, r in cal.iterrows():
    rows.append([r['Model'], f"{r['Mean Brier']:.4f}", f"{r['Mean NLL']:.4f}", f"{r['ECE (15 bins)']:.4f}"])
add_table(doc, ['Model', 'Mean Brier', 'Mean NLL', 'ECE (15 bins)'], rows)
add_para(doc, 'Table 3 | Calibration metrics on the patient-level test set. NLL, negative log-likelihood; ECE, expected calibration error (15 equal-width bins).', align=WD_ALIGN_PARAGRAPH.LEFT)

add_heading(doc, 'Confidence-aware selective classification', level=2)
add_para(doc, (
    "Table 4 shows class-specific positive and negative thresholds optimized on the validation set "
    "to reach at least 90% precision and 90% NPV, respectively, together with the resulting "
    "positive-call rate and positive-call accuracy on the test set. CD and STTC could be called "
    "high-confidence positive at lower thresholds, whereas NORM, MI and HYP required higher confidence."
))
t90 = thresh[thresh['Precision target'] == 0.90]
rows = []
for _, r in t90.iterrows():
    rows.append([
        r['Class'],
        f"{r['Positive threshold']:.3f}",
        f"{r['Negative threshold']:.3f}",
        f"{r['Positive-call rate']:.1%}",
        f"{r['Positive-call accuracy']:.1%}",
        f"{int(r['N positive calls'])}",
    ])
add_table(doc, ['Class', 'Positive threshold', 'Negative threshold', 'Positive-call rate', 'Positive-call precision', 'N positive calls'], rows)
add_para(doc, (
    'Table 4 | Per-class confidence thresholds at the 90% precision/NPV target. '
    'Positive thresholds were selected on the validation set to achieve at least 90% precision; '
    'negative thresholds were selected to achieve at least 90% NPV. Positive-call rate and '
    'positive-call precision are observed on the held-out test set.'
), align=WD_ALIGN_PARAGRAPH.LEFT)

sel90 = sel[sel['Target precision/NPV'] == 0.90].iloc[0]
add_para(doc, (
    "At the ECG level, each superclass was called high-confidence positive if its probability exceeded "
    "the class-specific positive threshold, high-confidence negative if it fell below the negative "
    "threshold, and uncertain otherwise. An ECG was routed to expert review if any superclass remained "
    "uncertain; otherwise it was classified as high-confidence positive if at least one superclass was "
    "positive and high-confidence negative if all superclasses were negative. At the 90% precision/NPV "
    f"target, {sel90['ECG-level confident rate']*100:.1f}% of test ECGs were high-confidence "
    f"({sel90['High-confidence positive fraction']*100:.1f}% positive and {sel90['High-confidence negative fraction']*100:.1f}% negative), "
    f"and {sel90['ECG-level review rate']*100:.1f}% were flagged for review (Table 5)."
))
rows = []
for _, r in sel.iterrows():
    rows.append([
        f"{r['Target precision/NPV']:.0%}",
        f"{r['ECG-level confident rate']:.1%}",
        f"{r['High-confidence positive fraction']:.1%}",
        f"{r['High-confidence negative fraction']:.1%}",
        f"{r['ECG-level review rate']:.1%}",
    ])
add_table(doc, ['Target precision/NPV', 'High-confidence rate', 'High-confidence positive', 'High-confidence negative', 'Review rate'], rows)
add_para(doc, (
    'Table 5 | ECG-level selective classification rates for the stacking fusion model. '
    'A superclass is high-confidence positive (negative) when its probability is above (below) the '
    'per-class threshold. An ECG is high-confidence when every superclass is confidently classified; '
    'otherwise it is sent to review.'
), align=WD_ALIGN_PARAGRAPH.LEFT)

add_figure(doc, os.path.join(FIG_DST, 'Main', 'Figure4.png'),
           'Figure 4 | Confidence-aware selective classification for the stacking fusion model. a, Precision-recall curves per superclass. b, Positive-call rate as a function of confidence threshold. c, Positive-call precision as a function of confidence threshold; the dashed line marks the 90% precision target.')

add_heading(doc, 'Interpretability', level=2)
add_para(doc, (
    "Lead-level statistics (mean, standard deviation and extremes) and global interval measures "
    "(PR, QT, QRS) dominated the XGBoost importance rankings, consistent with their clinical relevance "
    "for morphological ECG interpretation (Figure 5)."
))
add_figure(doc, os.path.join(FIG_DST, 'Main', 'Figure5.png'),
           'Figure 5 | Interpretability of hand-crafted classifiers. Heatmap of mean |SHapley Additive exPlanations (SHAP) value| for the top 20 signal-derived morphological features across the five PTB-XL superclasses.')

# Discussion
add_heading(doc, 'Discussion', level=1)
add_para(doc, (
    "By defining the diagnostic task as the PTB-XL five-superclass multi-label problem and "
    "fusing deep waveform probabilities with signal-derived morphological features, we obtained both "
    "better discrimination and a richer vocabulary for assessing trustworthiness. The stacking fusion "
    "improved macro AUROC, AUPRC and F1 over any single representation. More importantly, it provided "
    "a mechanism to identify low-confidence decisions: when the deep and hand-crafted models agreed, "
    "per-class accuracy was high, whereas disagreement flagged cases with substantially elevated error "
    "rates. This agreement signal is clinically interpretable because it is grounded in two independent "
    "knowledge sources—learned waveform patterns and explicit P-QRS-T morphology. Such a confidence-aware "
    "workflow could complement existing AI ECG applications for risk stratification and early disease detection [18,44,45,46]."
))
add_para(doc, (
    "The moderate CKA and CCA values between deep embeddings and hand-crafted features suggest that "
    "the two representations capture partly complementary information [24]. Deep convolutions excel at "
    "discovering subtle waveform motifs and spatial correlations across leads, while hand-crafted features "
    "encode established physiological measurements such as intervals, amplitudes and lead-level moments. "
    "Their combination therefore functions as a form of structured regularization: the hand-crafted branch "
    "anchors predictions in clinically meaningful quantities, while the deep branch captures residual "
    "signal structure that hand-engineering misses. This complementarity is reflected in the fusion "
    "ablation, where any pair involving the deep model outperformed hand-only pairs, and the full "
    "three-source fusion achieved the strongest F1."
))
add_para(doc, (
    "Our findings also highlight the importance of calibration and selective prediction in medical AI. "
    "Even a model with high AUROC can make clinically harmful errors if its predicted probabilities are "
    "poorly calibrated [11,57]. The stacking fusion improved discrimination but increased ECE relative "
    "to the deep model, indicating that confidence thresholds should be set and validated on the target "
    "population rather than transferred naively. Class-specific positive and negative thresholds offer "
    "a pragmatic compromise: they allow a substantial fraction of straightforward cases to be called "
    "high-confidence while reserving ambiguous or high-stakes abnormalities for expert review. "
    "This selective-automation paradigm aligns with emerging recommendations for human-AI collaboration "
    "in high-risk domains [41,42]."
))
add_para(doc, (
    "Several limitations remain. First, the analysis is retrospective and confined to PTB-XL; external "
    "validation on hospital ECG cohorts is essential before any clinical consideration. Second, the "
    "five-superclass task excludes rhythm abnormalities such as atrial fibrillation that are not mapped "
    "to the five superclasses; a deployed system would need to handle these explicitly. Third, calibration "
    "of the stacking fusion was worse than that of the deep model, so any confidence threshold should be "
    "recalibrated on the target population, for example with temperature scaling or isotonic regression "
    "[11,57]. Fourth, we did not perform a prospective human-AI collaboration study; the proposed review "
    "workflow therefore remains a computational proof of concept. Finally, while SHAP analysis linked "
    "feature importance to established morphological quantities, formal validation against expert-annotated "
    "regions would strengthen the interpretability claims [28,29,30,31,51]."
))
add_para(doc, (
    "Looking forward, several directions could extend this work. Transformer and self-supervised "
    "architectures may provide richer deep representations than the convolutional encoder used here, "
    "especially when pre-trained on large unlabelled ECG corpora [9,10,27]. Integrating uncertainty estimation "
    "techniques such as deep ensembles, Bayesian dropout or evidential learning could supplement our agreement-based "
    "reliability signal with explicit uncertainty bounds [32,33,34,35,36,37,50]. Ultimately, the goal is not to replace "
    "the clinician but to build transparent, auditable systems in which high-confidence decisions are "
    "automated and the remainder are escalated to human review [39,40,49]."
))

# Conclusion
add_heading(doc, 'Conclusion', level=1)
add_para(doc, (
    "A multi-representation fusion framework that aligns deep waveform features with signal-derived "
    "morphological knowledge improves discrimination and supplies actionable confidence estimates for "
    "multi-label ECG classification. It offers a principled path toward trustworthy automated ECG "
    "analysis in which high-confidence cases can be automatically passed and uncertain or high-stakes cases "
    "are routed to expert review."
))

# References (preserve original numbering so in-text citation markers remain valid)
doc.add_page_break()
add_heading(doc, 'References', level=1)
for ref in references:
    m = re.match(r'^\s*(\d+)\.\s*(.*)', ref)
    if m:
        add_para(doc, m.group(2), style='List Number')
    else:
        add_para(doc, ref, style='List Number')

# Save main manuscript
main_path = os.path.join(JOURNAL, 'manuscript_main.docx')
try:
    doc.save(main_path)
    print('Saved main manuscript:', main_path)
except PermissionError:
    fallback = os.path.join(JOURNAL, 'manuscript_main_new.docx')
    doc.save(fallback)
    print('WARNING: Could not overwrite', main_path, '(file may be open in Word).')
    print('Saved fallback manuscript:', fallback)
    main_path = fallback

# The clinical-emphasis patch is disabled because its overrides no longer align with the corrected
# methodology (it reintroduced "official benchmark", "screening", and preoperative framing).
# patch_path = os.path.join(os.path.dirname(__file__), 'patch_clinical_emphasis.py')
# if os.path.exists(patch_path):
#     import subprocess
#     import sys
#     subprocess.run([sys.executable, patch_path, main_path], check=True)
#     print('Applied clinical emphasis patch:', patch_path, 'to', main_path)

# ===================== SUPPLEMENTARY =====================
sup = Document()
add_heading(sup, 'Supplementary information', level=1)

add_heading(sup, 'Supplementary Methods', level=2)
add_para(sup, (
    "Label construction. For each PTB-XL record, the SCP-ECG diagnostic statements were parsed into a "
    "dictionary of {code: likelihood}. Any code present in the superclass mapping was used to set the "
    "corresponding superclass label to 1, regardless of its likelihood value. A likelihood of 0 denotes "
    "'unknown/not provided' and was not treated as a negative label and was not used to filter or exclude "
    "records. Records containing only unmapped SCP-ECG statements (e.g., paced rhythm, atrial fibrillation "
    "without a co-occurring superclass) were excluded. This yielded a five-dimensional binary label for "
    "each retained record. The patient-level stratified folds were used for train/validation/test splitting."
))

add_heading(sup, 'Supplementary Figures', level=2)
add_figure(sup, os.path.join(FIG_DST, 'Supplementary', 'SupplementaryFigure1.png'),
           'Supplementary Figure 1 | Calibration analysis. a, Reliability curves (all classes pooled) for CNN1D_v2, hand88 and stacking fusion. b, Per-class reliability diagram for the stacking fusion model.')
add_figure(sup, os.path.join(FIG_DST, 'Supplementary', 'SupplementaryFigure2.png'),
           'Supplementary Figure 2 | Fusion ablation and per-class confusion matrices. a, Fusion ablation heatmap showing macro AUROC, AUPRC and F1 for all single-source and fusion combinations. b–f, Binary confusion matrices for the stacking fusion model at threshold 0.5 for each superclass.')

add_heading(sup, 'Supplementary Tables', level=2)
# Table S1: per-class metrics with CIs
rows = []
for m in ['CNN1D_v2', 'hand88', 'hand131', 'stacking']:
    for sc in SUPERCLASSES:
        p = cis[m]['point'][sc]
        c = cis[m]['ci'][sc]
        rows.append([m, sc, fmt_ci(p['auroc'], c['auroc'][0], c['auroc'][1]),
                     f"{p['auprc']:.3f}", f"{p['f1']:.3f}"])
add_table(sup, ['Model', 'Class', 'AUROC (95% CI)', 'AUPRC', 'F1'], rows, kind='sup')
add_para(sup, 'Supplementary Table 1 | Per-class test-set performance with 95% CIs.', align=WD_ALIGN_PARAGRAPH.LEFT)

# Table S2: fusion ablation
rows = []
for name, vals in fusion_summary.items():
    rows.append([name, f"{vals['auroc']:.3f}", f"{vals['auprc']:.3f}", f"{vals['f1']:.3f}"])
add_table(sup, ['Fusion', 'Macro AUROC', 'Macro AUPRC', 'Macro F1'], rows, kind='sup')
add_para(sup, (
    'Supplementary Table 2 | Fusion ablation results. Each row reports a per-class logistic regression trained '
    'on the indicated probability inputs on the validation fold and evaluated on the test fold. '
    '"deep_only" uses only CNN1D_v2 probabilities as input and therefore represents a recalibrated deep-only fusion; '
    'it is not the raw CNN1D_v2 model reported in Table 1. '
    'hand88 and hand131 denote the two hand-crafted feature sets.'
), align=WD_ALIGN_PARAGRAPH.LEFT)

# Table S3: full bilateral thresholds
rows = []
for _, r in thresh.iterrows():
    rows.append([
        r['Class'],
        f"{r['Precision target']:.0%}",
        f"{r['NPV target']:.0%}",
        f"{r['Positive threshold']:.3f}",
        f"{r['Negative threshold']:.3f}",
        f"{r['Positive-call rate']:.1%}",
        f"{r['Positive-call accuracy']:.1%}",
    ])
add_table(sup, ['Class', 'Precision target', 'NPV target', 'Positive threshold', 'Negative threshold',
                'Positive-call rate', 'Positive-call precision'], rows, kind='sup')
add_para(sup, (
    'Supplementary Table 3 | Full per-class confidence thresholds at 85%, 90% and 95% precision/NPV targets. '
    'Positive thresholds were selected on the validation set to achieve at least the target precision; '
    'negative thresholds were selected to achieve at least the target NPV. Positive-call rate and precision '
    'are observed on the held-out test set.'
), align=WD_ALIGN_PARAGRAPH.LEFT)

# Table S4: paired bootstrap comparisons
rows = []
for _, r in pb.iterrows():
    rows.append([
        r['Comparison'].replace('stacking_vs_', 'stacking vs '),
        f"{r['Delta macro AUROC']:.4f}",
        f"{r['95% CI low']:.4f}",
        f"{r['95% CI high']:.4f}",
        f"{r['p-value']:.4f}",
    ])
add_table(sup, ['Comparison', 'Δ macro AUROC', '95% CI low', '95% CI high', 'p-value'], rows, kind='sup')
add_para(sup, (
    'Supplementary Table 4 | Paired bootstrap comparisons of stacking fusion against each single representation. '
    'Positive Δ macro AUROC favours stacking.'
), align=WD_ALIGN_PARAGRAPH.LEFT)

sup_path = os.path.join(JOURNAL, 'manuscript_supplementary.docx')
try:
    sup.save(sup_path)
    print('Saved supplementary manuscript:', sup_path)
except PermissionError:
    fallback = os.path.join(JOURNAL, 'manuscript_supplementary_new.docx')
    sup.save(fallback)
    print('WARNING: Could not overwrite', sup_path, '(file may be open in Word).')
    print('Saved fallback supplementary manuscript:', fallback)
