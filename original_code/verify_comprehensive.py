"""Comprehensive verification of manuscript, results, and reproducibility."""
import os
import re
import json
from docx import Document
import pandas as pd
import numpy as np

MAIN = 'D:/5.Data/12.ECG/topic20_data/Draft/Journal/manuscript_main.docx'
SUP = 'D:/5.Data/12.ECG/topic20_data/Draft/Journal/manuscript_supplementary.docx'
OUT = 'D:/5.Data/12.ECG/topic20_data/results/exp30_multilabel'
JOURNAL = 'D:/5.Data/12.ECG/topic20_data/Draft/Journal'
CODE = 'D:/5.Data/12.ECG/topic20_data/Draft/Journal/Code'

issues = []

def check(cond, msg):
    if not cond:
        issues.append(msg)

# Load documents
main = Document(MAIN)
sup = Document(SUP)
main_text = '\n'.join([p.text for p in main.paragraphs])
sup_text = '\n'.join([p.text for p in sup.paragraphs])

# Load data
with open(os.path.join(OUT, 'bootstrap_cis.json')) as f:
    cis = json.load(f)
with open(os.path.join(OUT, 'alignment_metrics.json')) as f:
    align = json.load(f)
with open(os.path.join(OUT, 'fusion', 'summary.json')) as f:
    fusion = json.load(f)
with open(os.path.join(OUT, 'data_summary.json')) as f:
    data_summary = json.load(f)
cal = pd.read_csv(os.path.join(OUT, 'calibration_metrics.csv'))
thresh = pd.read_csv(os.path.join(OUT, 'per_class_thresholds.csv'))
agree = pd.read_csv(os.path.join(OUT, 'agreement_analysis.csv'))
meta = pd.read_csv(os.path.join(OUT, 'multilabel_metadata.csv'))

# 1. MAIN MANUSCRIPT CONSISTENCY
# Abstract
m = re.search(r'macro AUROC of ([\d.]+)', main_text)
if m:
    check(abs(float(m.group(1)) - cis['stacking']['point']['macro']['auroc']) < 0.001, 'Abstract stacking AUROC')
m = re.search(r'macro AUPRC of ([\d.]+)', main_text)
if m:
    check(abs(float(m.group(1)) - cis['stacking']['point']['macro']['auprc']) < 0.001, 'Abstract stacking AUPRC')
m = re.search(r'macro F1 of ([\d.]+)', main_text)
if m:
    check(abs(float(m.group(1)) - cis['stacking']['point']['macro']['f1']) < 0.001, 'Abstract stacking F1')

m = re.search(r'when deep and hand-crafted models agreed, per-class accuracy ranged from ([\d.]+) to ([\d.]+), compared with ([\d.]+)[–-]([\d.]+)', main_text)
if m:
    a_lo, a_hi, d_lo, d_hi = [float(x) for x in m.groups()]
    check(abs(a_lo - agree['Accuracy when agree'].min()) < 0.01, 'Abstract agree min')
    check(abs(a_hi - agree['Accuracy when agree'].max()) < 0.01, 'Abstract agree max')
    check(abs(d_lo - agree['Accuracy when disagree'].min()) < 0.01, 'Abstract disagree min')
    check(abs(d_hi - agree['Accuracy when disagree'].max()) < 0.01, 'Abstract disagree max')

m = re.search(r'CKA and CCA between deep embeddings and hand features \(([\d.]+) and ([\d.]+)', main_text)
if m:
    check(abs(float(m.group(1)) - align['CKA']) < 0.001, 'Abstract CKA')
    check(abs(float(m.group(2)) - align['CCA_mean_top10']) < 0.001, 'Abstract CCA')

m = re.search(r'([\d.]+)[–-]([\d.]+)% of predictions to be auto-passed at 90%', main_text)
if m:
    t90 = thresh[thresh['Precision target'] == 0.90]
    check(abs(float(m.group(1)) - t90['Positive-call rate'].min()*100) < 0.5, 'Abstract auto-pass min')
    check(abs(float(m.group(2)) - t90['Positive-call rate'].max()*100) < 0.5, 'Abstract auto-pass max')

# Dataset
m = re.search(r'leaving ([\d,]+) records from ([\d,]+) unique patients', main_text)
if m:
    check(int(m.group(1).replace(',', '')) == data_summary['n_records'], 'Records count')
    check(int(m.group(2).replace(',', '')) == data_summary['n_patients'], 'Patients count')

m = re.search(r'train/validation/test = ([\d,]+)/([\d,]+)/([\d,]+)', main_text)
if m:
    tr, va, te = [int(x.replace(',', '')) for x in m.groups()]
    counts = meta['split'].value_counts()
    check(abs(tr - counts.get('train', 0)) < 10, 'Train count')
    check(abs(va - counts.get('val', 0)) < 10, 'Val count')
    check(abs(te - counts.get('test', 0)) < 10, 'Test count')

m = re.search(r'class prevalences ranging from ([\d.]+)% to ([\d.]+)%', main_text)
if m:
    prevs = [v*100 for v in data_summary['class_prevalence'].values()]
    check(abs(float(m.group(1)) - min(prevs)) < 0.2, 'Prevalence min')
    check(abs(float(m.group(2)) - max(prevs)) < 0.2, 'Prevalence max')

m = re.search(r'([\d.]+)% of records carried more than one superclass label', main_text)
if m:
    check(abs(float(m.group(1)) - data_summary['multilabel_fraction']*100) < 0.2, 'Multilabel fraction')

# Main tables
if len(main.tables) >= 1:
    t1 = main.tables[0]
    models = ['CNN1D_v2', 'hand88', 'hand131', 'stacking']
    for i, m in enumerate(models, start=1):
        cells = [c.text.strip() for c in t1.rows[i].cells]
        check(abs(float(cells[1].split(' ')[0]) - cis[m]['point']['macro']['auroc']) < 0.001, f'Table1 {m} AUROC')
        check(abs(float(cells[2]) - cis[m]['point']['macro']['auprc']) < 0.001, f'Table1 {m} AUPRC')
        check(abs(float(cells[3]) - cis[m]['point']['macro']['f1']) < 0.001, f'Table1 {m} F1')

if len(main.tables) >= 2:
    t2 = main.tables[1]
    check(abs(float(t2.rows[1].cells[1].text.strip()) - align['CKA']) < 0.0001, 'Table2 CKA')
    check(abs(float(t2.rows[2].cells[1].text.strip()) - align['CCA_mean_top10']) < 0.0001, 'Table2 CCA')

if len(main.tables) >= 3:
    t3 = main.tables[2]
    for i in range(1, len(t3.rows)):
        cells = [c.text.strip() for c in t3.rows[i].cells]
        actual = cal[cal['Model'] == cells[0]].iloc[0]
        check(abs(float(cells[1]) - actual['Mean Brier']) < 0.0001, f'Table3 {cells[0]} Brier')
        check(abs(float(cells[2]) - actual['Mean NLL']) < 0.0001, f'Table3 {cells[0]} NLL')
        check(abs(float(cells[3]) - actual['ECE (15 bins)']) < 0.0001, f'Table3 {cells[0]} ECE')

if len(main.tables) >= 4:
    t4 = main.tables[3]
    t90 = thresh[thresh['Precision target'] == 0.90].set_index('Class')
    for i in range(1, len(t4.rows)):
        cells = [c.text.strip() for c in t4.rows[i].cells]
        cls = cells[0]
        if cls in t90.index:
            actual = t90.loc[cls]
            check(abs(float(cells[1]) - actual['Positive threshold']) < 0.01, f'Table4 {cls} pos threshold')
            check(abs(float(cells[2]) - actual['Negative threshold']) < 0.01, f'Table4 {cls} neg threshold')
            check(abs(float(cells[3].replace('%','')) - actual['Positive-call rate']*100) < 0.1, f'Table4 {cls} rate')
            check(abs(float(cells[4].replace('%','')) - actual['Positive-call accuracy']*100) < 0.1, f'Table4 {cls} acc')

# Citations
for group in re.findall(r'\[(\d+(?:,\s*\d+)*)\]', main_text):
    for n in group.split(','):
        num = int(n.strip())
        check(1 <= num <= 60, f'Citation out of range: {num}')

# 2. SUPPLEMENTARY MANUSCRIPT
# Supplementary Table 1: per-class metrics
sup_cis = cis
if len(sup.tables) >= 1:
    st1 = sup.tables[0]
    for i in range(1, len(st1.rows)):
        cells = [c.text.strip() for c in st1.rows[i].cells]
        model, cls = cells[0], cells[1]
        if model in sup_cis and cls in sup_cis[model]['point']:
            actual = sup_cis[model]['point'][cls]
            auroc_text = cells[2].split(' ')[0]
            check(abs(float(auroc_text) - actual['auroc']) < 0.001, f'SuppTable1 {model}-{cls} AUROC')
            check(abs(float(cells[3]) - actual['auprc']) < 0.001, f'SuppTable1 {model}-{cls} AUPRC')
            check(abs(float(cells[4]) - actual['f1']) < 0.001, f'SuppTable1 {model}-{cls} F1')

# Supplementary Table 2: fusion ablation
if len(sup.tables) >= 2:
    st2 = sup.tables[1]
    for i in range(1, len(st2.rows)):
        cells = [c.text.strip() for c in st2.rows[i].cells]
        name = cells[0]
        if name in fusion:
            actual = fusion[name]
            check(abs(float(cells[1]) - actual['auroc']) < 0.001, f'SuppTable2 {name} AUROC')
            check(abs(float(cells[2]) - actual['auprc']) < 0.001, f'SuppTable2 {name} AUPRC')
            check(abs(float(cells[3]) - actual['f1']) < 0.001, f'SuppTable2 {name} F1')

# Supplementary Table 3: full thresholds
if len(sup.tables) >= 3:
    st3 = sup.tables[2]
    for i in range(1, len(st3.rows)):
        cells = [c.text.strip() for c in st3.rows[i].cells]
        cls, prec_target, npv_target = cells[0], float(cells[1].replace('%',''))/100, float(cells[2].replace('%',''))/100
        row = thresh[(thresh['Class'] == cls) & (abs(thresh['Precision target'] - prec_target) < 0.001) & (abs(thresh['NPV target'] - npv_target) < 0.001)]
        if len(row) == 1:
            actual = row.iloc[0]
            check(abs(float(cells[3]) - actual['Positive threshold']) < 0.01, f'SuppTable3 {cls}-{prec_target} pos threshold')
            check(abs(float(cells[4]) - actual['Negative threshold']) < 0.01, f'SuppTable3 {cls}-{prec_target} neg threshold')
            check(abs(float(cells[5].replace('%','')) - actual['Positive-call rate']*100) < 0.1, f'SuppTable3 {cls}-{prec_target} rate')
            check(abs(float(cells[6].replace('%','')) - actual['Positive-call accuracy']*100) < 0.1, f'SuppTable3 {cls}-{prec_target} acc')

# 3. FORMATTING
title = main.paragraphs[0]
check(title.alignment == 1, 'Title centered')
if title.runs:
    check(title.runs[0].bold == True, 'Title bold')
    check(abs(title.runs[0].font.size - 203200) < 1000, 'Title 16pt')

for cap in [p for p in main.paragraphs if p.text.startswith('Figure ') and '|' in p.text]:
    check(cap.alignment == 0, 'Figure caption left')
for cap in [p for p in main.paragraphs if p.text.startswith('Table ') and '|' in p.text]:
    check(cap.alignment == 0, 'Table caption left')

headings = [p.text for p in main.paragraphs if p.style.name.startswith('Heading')]
for h in ['Abstract', 'Introduction', 'Methods', 'Results', 'Discussion', 'Conclusion', 'References']:
    check(any(h in x for x in headings), f'Heading {h}')

# References count
ref_start = False
ref_count = 0
for p in main.paragraphs:
    if p.text.strip().lower().startswith('references'):
        ref_start = True
        continue
    if ref_start and p.text.strip():
        ref_count += 1
check(ref_count == 60, f'Reference count {ref_count}')

# 4. FIGURE FILES
expected_figs = {
    'Main': ['Figure1.png', 'Figure2.png', 'Figure3.png', 'Figure4.png'],
    'Supplementary': ['SupplementaryFigure1.png', 'SupplementaryFigure2.png']
}
for subdir, figs in expected_figs.items():
    for fig in figs:
        path = os.path.join(JOURNAL, 'Figures', subdir, fig)
        check(os.path.exists(path), f'Missing figure: {path}')

# 5. REPRODUCIBILITY: key scripts and data files exist
required_scripts = [
    'build_multilabel_data.py',
    'train_deep_multilabel.py',
    'train_hand_multilabel.py',
    'train_fusion_multilabel.py',
    'evaluate_multilabel.py',
    'compute_alignment_multilabel.py',
    'compute_bootstrap_cis.py',
    'figures_multilabel_v2.py',
    'redraw_workflow_figure.py',
    'build_manuscript_multilabel.py',
    'verify_comprehensive.py',
]
for script in required_scripts:
    check(os.path.exists(os.path.join(CODE, script)), f'Missing script: {script}')

required_data_files = [
    'bootstrap_cis.json',
    'alignment_metrics.json',
    'calibration_metrics.csv',
    'per_class_thresholds.csv',
    'agreement_analysis.csv',
    'data_summary.json',
    'multilabel_metadata.csv',
]
for f in required_data_files:
    check(os.path.exists(os.path.join(OUT, f)), f'Missing data file: {f}')

# 6. Write report
with open(os.path.join(JOURNAL, 'comprehensive_verification_report.txt'), 'w', encoding='utf-8') as f:
    f.write(f'Total issues: {len(issues)}\n')
    for i, issue in enumerate(issues, 1):
        f.write(f'{i}. {issue}\n')
    if not issues:
        f.write('No discrepancies detected. Manuscript, supplementary, figures, and reproducibility artifacts are consistent.\n')

print(f'Comprehensive verification complete. Issues: {len(issues)}')
if issues:
    for issue in issues:
        print(' -', issue)
