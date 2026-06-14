"""
- Grouped-subplot version
- 2x2 layout, one treatment group per subplot
- Three timepoints: scatter + same-mouse lines + mean line + SEM
"""

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# =============================================
# User settings
# =============================================
INPUT_FILE = r""   # Set the input Excel path, e.g. r"D:\your\path\data.xlsx"
OUTPUT_FILE = r""  # Set the output SVG path, e.g. r"D:\your\path\DotPlot_4panels.svg"
# =============================================

# Group settings
GROUP_ORDER = ['Iso', 'ICIs', 'Sor', 'Combo']
GROUP_COLORS = {
    'Iso':   '#B0B0B0',
    'ICIs':  '#6C90B9',
    'Sor':   '#6FA896',
    'Combo': '#D2876D',
}
TP_ORDER = ['TP0', 'TP1', 'TP2']

# =============================================
# Connecting-line parameters
# =============================================
LINE_ALPHA = 0.15        # Line opacity (0=fully transparent, 1=opaque)
LINE_WIDTH = 1.5          # Line width (pt)

# =============================================
# Scatter parameters
# =============================================
DOT_SIZE = 50
JITTER = 0.03            # Random horizontal jitter amplitude for points

# =============================================
# Mean line & SEM error-bar parameters
# =============================================
MEAN_LINE_WIDTH = 1.5     # Mean horizontal-line width
MEAN_LINE_LENGTH = 0.15   # Mean horizontal-line total length
SEM_LINE_WIDTH = 1.2      # SEM vertical-line width
SEM_CAP_SIZE = 0.08       # SEM cap total width

# =============================================
# Layout parameters
# =============================================
TP_SPACING = 1.0         # Spacing between timepoints
Y_MIN = None             # Y-axis lower limit (None = auto)
Y_MAX = None             # Y-axis upper limit (None = auto)
Y_TICK_STEP = None        # Y-axis tick interval (None = auto)


def main():
    print(f"Reading: {INPUT_FILE}")
    df = pd.read_excel(INPUT_FILE)
    print(f"{len(df)} rows, {df['Mouse_ID'].nunique()} mice")

    # Drop rows where ROI_Mean_Idml is empty
    df = df.dropna(subset=['ROI_Mean_Idml'])
    print(f"After dropping empty values: {len(df)} rows\n")

    # Base ID is the part of Mouse_ID before the underscore (e.g. "C1_0D" -> "C1")
    df['Base_ID'] = df['Mouse_ID'].str.split('_').str[0]

    # Timepoint -> x position
    tp_x = {tp: i * TP_SPACING for i, tp in enumerate(TP_ORDER)}

    # Global Y-axis range (shared across all four subplots)
    if Y_MIN is not None:
        global_ymin = Y_MIN
    else:
        global_ymin = df['ROI_Mean_Idml'].min()
    if Y_MAX is not None:
        global_ymax = Y_MAX
    else:
        global_ymax = df['ROI_Mean_Idml'].max()
    y_margin = (global_ymax - global_ymin) * 0.08
    global_ymin -= y_margin
    global_ymax += y_margin

    # Set random seed for reproducibility
    np.random.seed(42)

    # --- 2x2 subplots ---
    fig, axes = plt.subplots(2, 2, figsize=(8, 8))
    axes = axes.flatten()  # Flatten for index-based iteration

    for idx, treatment in enumerate(GROUP_ORDER):
        ax = axes[idx]
        group_df = df[df['Treatment'] == treatment]
        color = GROUP_COLORS[treatment]

        # --- Draw same-mouse connecting lines ---
        for base_id, mouse_group in group_df.groupby('Base_ID'):
            if len(mouse_group) < 2:
                continue
            mouse_group = mouse_group.sort_values('Timepoint', key=lambda s: s.map(tp_x))
            xs = [tp_x[tp] for tp in mouse_group['Timepoint']]
            ys = mouse_group['ROI_Mean_Idml'].values
            ax.plot(xs, ys, color=color, alpha=LINE_ALPHA, linewidth=LINE_WIDTH, zorder=1)

        # --- Draw scatter + mean line + SEM ---
        for tp in TP_ORDER:
            subset = group_df[group_df['Timepoint'] == tp]
            if subset.empty:
                continue

            x_center = tp_x[tp]
            jittered_x = x_center + np.random.uniform(-JITTER, JITTER, len(subset))

            ax.scatter(jittered_x, subset['ROI_Mean_Idml'],
                       s=DOT_SIZE, c=color, edgecolors='white',
                       linewidths=0.5, zorder=3)

            mean_val = subset['ROI_Mean_Idml'].mean()
            sem_val = subset['ROI_Mean_Idml'].sem()

            # Mean horizontal line
            ax.plot([x_center - MEAN_LINE_LENGTH / 2, x_center + MEAN_LINE_LENGTH / 2],
                    [mean_val, mean_val],
                    color=color, linewidth=MEAN_LINE_WIDTH, zorder=4)

            # SEM vertical line
            ax.plot([x_center, x_center],
                    [mean_val - sem_val, mean_val + sem_val],
                    color=color, linewidth=SEM_LINE_WIDTH, zorder=4)

            # SEM upper cap
            ax.plot([x_center - SEM_CAP_SIZE / 2, x_center + SEM_CAP_SIZE / 2],
                    [mean_val + sem_val, mean_val + sem_val],
                    color=color, linewidth=SEM_LINE_WIDTH, zorder=4)

            # SEM lower cap
            ax.plot([x_center - SEM_CAP_SIZE / 2, x_center + SEM_CAP_SIZE / 2],
                    [mean_val - sem_val, mean_val - sem_val],
                    color=color, linewidth=SEM_LINE_WIDTH, zorder=4)

        # --- Axis settings ---
        ax.set_xticks([i * TP_SPACING for i in range(len(TP_ORDER))])
        ax.set_xticklabels(TP_ORDER)
        ax.set_title(treatment, pad=10, backgroundcolor='none',
                     bbox=dict(facecolor='none', edgecolor='none'))
        ax.set_ylabel('%ID/ml')

        # Shared Y-axis range
        ax.set_ylim(bottom=global_ymin, top=global_ymax)

        # Y-axis tick interval
        if Y_TICK_STEP is not None:
            from matplotlib.ticker import MultipleLocator
            ax.yaxis.set_major_locator(MultipleLocator(Y_TICK_STEP))

        # Remove background grid lines
        ax.grid(False)

        # Remove top and right spines
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        # Transparent subplot background
        ax.set_facecolor('none')

    # Transparent overall figure background
    fig.patch.set_facecolor('none')

    plt.tight_layout()
    plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches='tight', transparent=True)
    print(f"Saved: {OUTPUT_FILE}")
    print("Done!")


if __name__ == "__main__":
    if not INPUT_FILE or not OUTPUT_FILE:
        print("Please set INPUT_FILE and OUTPUT_FILE paths first!")
        print("Find these lines and modify:")
        print('INPUT_FILE = r"your_input_excel_path"')
        print('OUTPUT_FILE = r"your_output_svg_path"')
    else:
        main()