"""
Redraw Figure 1 as a clean, unpanelled workflow with orthogonal arrows only.
Bottom row is spaced out to avoid text-box overlap.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
RESULTS_FIG = os.path.join(BASE, 'results', 'exp30_multilabel', 'figures')
JOURNAL_FIG = os.path.join(BASE, 'Draft', 'Journal', 'Figures', 'Main')
os.makedirs(RESULTS_FIG, exist_ok=True)
os.makedirs(JOURNAL_FIG, exist_ok=True)

COLORS = {
    'grey': ('#F2F2F2', '#7F7F7F'),
    'teal': ('#E8F6F3', '#117864'),
    'amber': ('#FDEBD0', '#B7950B'),
    'blue': ('#D6EAF8', '#2874A6'),
    'green': ('#D5F5E3', '#1E8449'),
    'purple': ('#E8DAEF', '#7D3C98'),
    'pink': ('#FADBD8', '#C0392B'),
    'yellow': ('#FCF3CF', '#B7950B'),
}

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 12,
})

fig, ax = plt.subplots(figsize=(12.0, 6.0), dpi=300)
ax.set_xlim(0, 12.0)
ax.set_ylim(0, 6.0)
ax.axis('off')

def textbox(ax, name, x, y, text, color_key, fontsize=12, bold=False):
    fill, border = COLORS[color_key]
    weight = 'bold' if bold else 'normal'
    t = ax.text(x, y, text, ha='center', va='center', fontsize=fontsize,
                fontweight=weight, color='black', clip_on=False,
                bbox=dict(boxstyle=f'round,pad={0.28 if fontsize >= 12 else 0.35},rounding_size=0.15',
                          facecolor=fill, edgecolor=border, linewidth=1.3))
    return name, t

def bbox_extent(text_obj, renderer):
    return text_obj.get_window_extent(renderer=renderer).transformed(ax.transData.inverted())

def center(b):
    return ((b.x0 + b.x1) / 2, (b.y0 + b.y1) / 2)

def edge_point(b, side):
    cx, cy = center(b)
    if side == 'top':
        return (cx, b.y1)
    if side == 'bottom':
        return (cx, b.y0)
    if side == 'left':
        return (b.x0, cy)
    if side == 'right':
        return (b.x1, cy)

def draw_arrow(ax, p1, p2, color='#4A4A4A', lw=1.5, ms=14):
    ax.annotate('', xy=p2, xytext=p1,
                arrowprops=dict(arrowstyle='-|>', color=color, lw=lw, mutation_scale=ms))

def connect_vertical(ax, b1, b2, color='#4A4A4A', lw=1.4):
    draw_arrow(ax, edge_point(b1, 'bottom'), edge_point(b2, 'top'), color, lw)

def connect_L_right_up(ax, start, end, color='#4A4A4A', lw=1.4):
    """Go UP first, then RIGHT."""
    x1, y1 = start
    x2, y2 = end
    ax.plot([x1, x1], [y1, y2], color=color, lw=lw, zorder=1)
    ax.plot([x1, x2], [y2, y2], color=color, lw=lw, zorder=1)
    draw_arrow(ax, (x1, y2), (x2, y2), color, lw)

def tree_down(ax, parent_bbox, child_bboxes, color='#4A4A4A', lw=1.5):
    px, py_bottom = edge_point(parent_bbox, 'bottom')
    stem_y = py_bottom - 0.30
    child_xs = [center(b)[0] for b in child_bboxes]
    child_ys = [edge_point(b, 'top')[1] for b in child_bboxes]
    min_x, max_x = min(child_xs), max(child_xs)
    ax.plot([px, px], [py_bottom, stem_y], color=color, lw=lw, zorder=1)
    ax.plot([min_x, max_x], [stem_y, stem_y], color=color, lw=lw, zorder=1)
    for cx, cy in zip(child_xs, child_ys):
        ax.plot([cx, cx], [stem_y, cy], color=color, lw=lw, zorder=1)
        draw_arrow(ax, (cx, stem_y), (cx, cy), color, lw)

def merge_down(ax, parent_bbox, child_bboxes, color='#4A4A4A', lw=1.4):
    """Children above parent; arrows point downward into parent."""
    px, py_top = edge_point(parent_bbox, 'top')
    stem_y = py_top + 0.18
    child_xs = [center(b)[0] for b in child_bboxes]
    child_ys = [edge_point(b, 'bottom')[1] for b in child_bboxes]
    min_x, max_x = min(child_xs), max(child_xs)
    ax.plot([px, px], [py_top, stem_y], color=color, lw=lw, zorder=1)
    ax.plot([min_x, max_x], [stem_y, stem_y], color=color, lw=lw, zorder=1)
    for cx, cy in zip(child_xs, child_ys):
        ax.plot([cx, cx], [stem_y, cy - 0.02], color=color, lw=lw, zorder=1)
        draw_arrow(ax, (cx, cy), (cx, stem_y), color, lw)

def tree_down_from_point(ax, start_point, child_bboxes, color='#4A4A4A', lw=1.5):
    """Like tree_down but from an arbitrary start point (used for decision -> outputs)."""
    px, py_bottom = start_point
    stem_y = py_bottom - 0.22
    child_xs = [center(b)[0] for b in child_bboxes]
    child_ys = [edge_point(b, 'top')[1] for b in child_bboxes]
    min_x, max_x = min(child_xs), max(child_xs)
    ax.plot([px, px], [py_bottom, stem_y], color=color, lw=lw, zorder=1)
    ax.plot([min_x, max_x], [stem_y, stem_y], color=color, lw=lw, zorder=1)
    for cx, cy in zip(child_xs, child_ys):
        ax.plot([cx, cx], [stem_y, cy], color=color, lw=lw, zorder=1)
        draw_arrow(ax, (cx, stem_y), (cx, cy), color, lw)

boxes = []
# Top data row
boxes.append(textbox(ax, 'data', 1.8, 5.75, 'PTB-XL\n21,799 records\n18,869 patients\n→ 21,388 mapped records\n18,617 patients', 'grey', fontsize=11, bold=True))
boxes.append(textbox(ax, 'split', 6.4, 5.75, 'Patient-level split\nfolds 1–8 / 9 / 10', 'amber', fontsize=12, bold=True))
# Left task column
boxes.append(textbox(ax, 'task', 1.8, 4.65, '5-class multi-label task\nNORM / MI / STTC / CD / HYP', 'teal', fontsize=12, bold=True))

# Branches
boxes.append(textbox(ax, 'deep_top', 4.5, 4.55, 'Deep waveform\nCNN1D_v2', 'blue', fontsize=12, bold=True))
boxes.append(textbox(ax, 'deep_mid', 4.5, 3.55, 'Embedding +\nsigmoid head', 'blue', fontsize=11))
boxes.append(textbox(ax, 'deep_prob', 4.5, 2.65, 'Deep\nprobabilities', 'blue', fontsize=11))

boxes.append(textbox(ax, 'hand88_top', 6.4, 4.55, 'Hand-crafted\n88-d features', 'green', fontsize=12, bold=True))
boxes.append(textbox(ax, 'hand88_mid', 6.4, 3.55, 'One-vs-rest\nXGBoost', 'green', fontsize=11))
boxes.append(textbox(ax, 'hand88_prob', 6.4, 2.65, 'hand88\nprobabilities', 'green', fontsize=11))

boxes.append(textbox(ax, 'hand131_top', 8.3, 4.55, 'Hand-crafted\n131-d features', 'green', fontsize=12, bold=True))
boxes.append(textbox(ax, 'hand131_mid', 8.3, 3.55, 'One-vs-rest\nXGBoost', 'green', fontsize=11))
boxes.append(textbox(ax, 'hand131_prob', 8.3, 2.65, 'hand131\nprobabilities', 'green', fontsize=11))

# Bottom row: fusion centered under probabilities, decision/trust side-by-side, outputs below decision
boxes.append(textbox(ax, 'fusion', 6.4, 1.65, 'Stacking fusion\n(per-class LR)', 'purple', fontsize=12, bold=True))
boxes.append(textbox(ax, 'decision', 8.3, 1.65, 'Confidence-aware\ndecision', 'pink', fontsize=12, bold=True))
boxes.append(textbox(ax, 'trust', 10.3, 1.65, 'Trustworthiness\nCKA / CCA / Brier / ECE', 'yellow', fontsize=11))
boxes.append(textbox(ax, 'autopass', 7.3, 0.55, 'High-confidence\n(auto-pass)', 'green', fontsize=12, bold=True))
boxes.append(textbox(ax, 'expert', 9.3, 0.55, 'Expert review\n(uncertain)', 'pink', fontsize=12, bold=True))

texts = {name: t for name, t in boxes}
fig.canvas.draw()
renderer = fig.canvas.get_renderer()
bboxes = {name: bbox_extent(t, renderer) for name, t in texts.items()}

# Arrows
connect_vertical(ax, bboxes['data'], bboxes['task'])
# PTB-XL -> split: clean horizontal arrow at the top
draw_arrow(ax, edge_point(bboxes['data'], 'right'), edge_point(bboxes['split'], 'left'))
tree_down(ax, bboxes['split'], [bboxes['deep_top'], bboxes['hand88_top'], bboxes['hand131_top']])

for branch in ['deep', 'hand88', 'hand131']:
    connect_vertical(ax, bboxes[f'{branch}_top'], bboxes[f'{branch}_mid'])
    connect_vertical(ax, bboxes[f'{branch}_mid'], bboxes[f'{branch}_prob'])

# Three probabilities converge orthogonally into centered fusion
fusion_top_y = edge_point(bboxes['fusion'], 'top')[1]

# Center column: straight down
connect_vertical(ax, bboxes['hand88_prob'], bboxes['fusion'])

# Left column: down -> right -> down, ending at fusion top-left
deep_prob_bottom = edge_point(bboxes['deep_prob'], 'bottom')
mid_y = (deep_prob_bottom[1] + fusion_top_y) / 2
fusion_left_x = bboxes['fusion'].x0
ax.plot([deep_prob_bottom[0], deep_prob_bottom[0]], [deep_prob_bottom[1], mid_y],
        color='#4A4A4A', lw=1.5, zorder=1)
ax.plot([deep_prob_bottom[0], fusion_left_x], [mid_y, mid_y],
        color='#4A4A4A', lw=1.5, zorder=1)
draw_arrow(ax, (fusion_left_x, mid_y), (fusion_left_x, fusion_top_y))

# Right column: down -> left -> down, ending at fusion top-right
hand131_prob_bottom = edge_point(bboxes['hand131_prob'], 'bottom')
fusion_right_x = bboxes['fusion'].x1
ax.plot([hand131_prob_bottom[0], hand131_prob_bottom[0]], [hand131_prob_bottom[1], mid_y],
        color='#4A4A4A', lw=1.5, zorder=1)
ax.plot([hand131_prob_bottom[0], fusion_right_x], [mid_y, mid_y],
        color='#4A4A4A', lw=1.5, zorder=1)
draw_arrow(ax, (fusion_right_x, mid_y), (fusion_right_x, fusion_top_y))

# Fusion -> decision
draw_arrow(ax, edge_point(bboxes['fusion'], 'right'), edge_point(bboxes['decision'], 'left'))
# Trust -> decision (horizontal from right)
draw_arrow(ax, edge_point(bboxes['trust'], 'left'), edge_point(bboxes['decision'], 'right'), color='#B7950B')
# Decision -> outputs (small tree)
tree_down_from_point(ax, edge_point(bboxes['decision'], 'bottom'),
                     [bboxes['autopass'], bboxes['expert']])

plt.tight_layout()

for folder in [RESULTS_FIG, JOURNAL_FIG]:
    png = os.path.join(folder, 'Figure1.png')
    tiff = os.path.join(folder, 'Figure1.tiff')
    fig.savefig(png, dpi=300, bbox_inches='tight', facecolor='white', pad_inches=0.08)
    fig.savefig(tiff, dpi=300, bbox_inches='tight', facecolor='white', format='tiff', pad_inches=0.08)
    print('Saved', png, tiff)

plt.close(fig)
print('Workflow figure redrawn.')
