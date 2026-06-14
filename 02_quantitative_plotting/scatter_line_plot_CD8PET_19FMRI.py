"""
CD8 PET ROI Mean Grouped Dot Plot
- Four groups side by side at each timepoint
- Same mouse connected across timepoints with light lines
- Group mean marked with a short horizontal line + SEM error bar
"""

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib
import numpy as np

# =============================================
# User settings
# =============================================
INPUT_FILE = r""   # Set the input Excel path, e.g. r"D:\your\path\ROI_Mean_Merged.xlsx"
OUTPUT_FILE = r""  # Set the output SVG path, e.g. r"D:\your\path\CD8PET_ROI_Mean_DotPlot.svg"
# =============================================

# Group settings
GROUP_ORDER = ['Iso', 'ICIs', 'Sor', 'Combo']
GROUP_COLORS = {
    'Iso':   '#B0B0B0',
    'ICIs':  '#6C90B9',
    'Sor':   '#6FA896',
    'Combo': '#D2876D',
}
TP_ORDER = ['24h', '48h', '96h', '8d']    # or 'TP0', 'TP1', 'TP2'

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
GROUP_WIDTH = 0.22       # Center-to-center distance between adjacent groups within a timepoint
TP_SPACING = 1.0         # Spacing between timepoints
Y_MIN = None             # Y-axis lower limit (None = auto)
Y_MAX = None             # Y-axis upper limit (None = auto)
Y_TICK_STEP = None       # Y-axis tick interval (None = auto)


def main():
    print(f"Reading: {INPUT_FILE}")
    df = pd.read_excel(INPUT_FILE)
    print(f"{len(df)} rows, {df['Mouse_ID'].nunique()} mice\n")

    # Extract each mouse's base ID (strip the time suffix) for cross-timepoint lines.
    # Base ID is the mouse identifier without the trailing time-suffix.
    df['Base_ID'] = df['Mouse_ID'].str.extract(r'(K\d{4}M\d)')

    # Timepoint -> x position
    tp_x = {tp: i * TP_SPACING for i, tp in enumerate(TP_ORDER)}

    # Group -> within-group offset
    n_groups = len(GROUP_ORDER)
    offsets = {}
    for i, g in enumerate(GROUP_ORDER):
        offsets[g] = (i - (n_groups - 1) / 2) * GROUP_WIDTH

    # Set random seed for reproducibility
    np.random.seed(42)

    fig, ax = plt.subplots(figsize=(10, 6))

    # --- Draw same-mouse connecting lines ---
    for treatment in GROUP_ORDER:
        group_df = df[df['Treatment'] == treatment]
        color = GROUP_COLORS[treatment]

        for base_id, mouse_group in group_df.groupby('Base_ID'):
            if len(mouse_group) < 2:
                continue
            mouse_group = mouse_group.sort_values('Timepoint', key=lambda s: s.map(tp_x))
            xs = [tp_x[tp] + offsets[treatment] for tp in mouse_group['Timepoint']]
            ys = mouse_group['ROI_Mean_IDML'].values
            ax.plot(xs, ys, color=color, alpha=LINE_ALPHA, linewidth=LINE_WIDTH, zorder=1)

    # --- Draw scatter + mean line + SEM ---
    for treatment in GROUP_ORDER:
        group_df = df[df['Treatment'] == treatment]
        color = GROUP_COLORS[treatment]

        for tp in TP_ORDER:
            subset = group_df[group_df['Timepoint'] == tp]
            if subset.empty:
                continue

            x_center = tp_x[tp] + offsets[treatment]
            jittered_x = x_center + np.random.uniform(-JITTER, JITTER, len(subset))

            ax.scatter(jittered_x, subset['ROI_Mean_IDML'],
                       s=DOT_SIZE, c=color, edgecolors='white',
                       linewidths=0.5, zorder=3)

            mean_val = subset['ROI_Mean_IDML'].mean()
            sem_val = subset['ROI_Mean_IDML'].sem()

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
    ax.set_ylabel('ROI Mean IDML (%ID/ml)')
    ax.set_title('CD8 immunoPET uptake')

    # Y-axis range
    if Y_MIN is not None or Y_MAX is not None:
        ax.set_ylim(bottom=Y_MIN, top=Y_MAX)

    # Y-axis tick interval
    if Y_TICK_STEP is not None:
        from matplotlib.ticker import MultipleLocator
        ax.yaxis.set_major_locator(MultipleLocator(Y_TICK_STEP))

    # Remove background grid lines
    ax.grid(False)

    # Remove top and right spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    # Legend
    from matplotlib.lines import Line2D
    legend_elements = [Line2D([0], [0], marker='o', color='w', markerfacecolor=GROUP_COLORS[g],
                              markersize=8, label=g) for g in GROUP_ORDER]
    ax.legend(handles=legend_elements, loc='upper left', frameon=False)

    plt.tight_layout()
    plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches='tight')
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