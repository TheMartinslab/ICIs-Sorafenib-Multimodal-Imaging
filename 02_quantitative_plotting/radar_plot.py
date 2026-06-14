"""
7-dimension radar plot
Composite variables: each sub-variable z-scored independently -> group mean ->
50/50 weighting at the group level. MouseID matching is not required.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
import os

# ===== Parameter settings =====
INPUT_PATH = r''   # Set the input Excel path, e.g. r"D:\your\path\Data_all.xlsx"
OUTPUT_PATH = r''  # Set the output folder, e.g. r"D:\your\path\Radar_plot"
DPI = 300
FIGSIZE_COMBINED = (8, 8)
FIGSIZE_SEPARATE = (12, 12)

COLORS = {
    'Iso': '#B0B0B0',
    'ICIs': '#6C90B9',
    'Sor': '#6FA896',
    'Combo': '#D2876D'
}

DIMENSIONS = [
    'Vascular Normalization',
    'CD8 PET Signal',
    'CD8 Central Enrichment',
    '19F Phagocyte Signal',
    'TAM Phenotype Shift',
    'FDG Uptake',
    'Lac/Pyr Ratio'
]

TREATMENT_ORDER = ['Iso', 'ICIs', 'Sor', 'Combo']

# ===== Composite-variable definitions =====
# Each composite variable: (sub-variable 1, negate?, sub-variable 2, negate?)
COMPOSITE_VARS = {
    'Vascular Normalization': ('CD31_count', True, 'Maturity_ratio', False),
    'CD8 Central Enrichment': ('CD8PET_distribution', False, 'CD8IHC_distribution', False),
    'TAM Phenotype Shift': ('CD206IHC', True, 'M1/M2_ratio', False),
}

# Single-variable definitions: (variable name in Excel -> display name)
SINGLE_VARS = {
    'CD8_PET': 'CD8 PET Signal',
    'MRI_19F': '19F Phagocyte Signal',
    'FDG_PET': 'FDG Uptake',
    'HP_MRS': 'Lac/Pyr Ratio',
}


# ===== Helper: z-score a single variable, return group mean and sem =====
def zscore_var(df, var_name, negate=False):
    """Z-score a single variable; return a DataFrame keeping Treatment."""
    data = df[df['Variable'] == var_name].copy()
    if negate:
        data['Value'] = data['Value'] * -1
    scaler = StandardScaler()
    data['Value'] = scaler.fit_transform(data[['Value']])
    return data


def main():
    # ===== Read data =====
    df = pd.read_excel(INPUT_PATH)

    # ===== Process single variables =====
    single_results = []
    for var_name, dim_label in SINGLE_VARS.items():
        zdata = zscore_var(df, var_name)
        group_stats = zdata.groupby('Treatment')['Value'].agg(['mean', 'sem']).reset_index()
        group_stats['Variable'] = dim_label
        single_results.append(group_stats)

    single_stats = pd.concat(single_results, ignore_index=True)

    # ===== Process composite variables (50/50 weighting at group level) =====
    composite_results = []
    for dim_label, (var1, neg1, var2, neg2) in COMPOSITE_VARS.items():
        # Z-score each
        z1 = zscore_var(df, var1, negate=neg1)
        z2 = zscore_var(df, var2, negate=neg2)

        # Group mean and sem for each
        g1 = z1.groupby('Treatment')['Value'].agg(['mean', 'sem']).reset_index()
        g2 = z2.groupby('Treatment')['Value'].agg(['mean', 'sem']).reset_index()

        # 50/50 weighting at the group level
        merged = g1.merge(g2, on='Treatment', suffixes=('_1', '_2'))
        merged['mean'] = 0.5 * merged['mean_1'] + 0.5 * merged['mean_2']
        # SEM propagation: sqrt((0.5*sem1)^2 + (0.5*sem2)^2)
        merged['sem'] = np.sqrt((0.5 * merged['sem_1'])**2 + (0.5 * merged['sem_2'])**2)
        merged['Variable'] = dim_label

        composite_results.append(merged[['Treatment', 'Variable', 'mean', 'sem']])

    composite_stats = pd.concat(composite_results, ignore_index=True)

    # ===== Merge all stats =====
    summary_stats = pd.concat([single_stats, composite_stats], ignore_index=True)

    # ===== Build pivot for plotting =====
    summary_pivot = summary_stats.pivot(index='Treatment', columns='Variable', values='mean')
    summary_pivot = summary_pivot[DIMENSIONS]

    # ===== Output statistics table =====
    stats_table = []
    for treatment in TREATMENT_ORDER:
        row = {'Treatment': treatment}
        for dim in DIMENSIONS:
            mask = (summary_stats['Treatment'] == treatment) & (summary_stats['Variable'] == dim)
            mean_val = summary_stats.loc[mask, 'mean'].values[0]
            sem_val = summary_stats.loc[mask, 'sem'].values[0]
            row[dim] = f"{mean_val:.3f}±{sem_val:.3f}"
        stats_table.append(row)

    stats_df = pd.DataFrame(stats_table)
    stats_output = os.path.join(OUTPUT_PATH, 'radar_statistics.csv')
    stats_df.to_csv(stats_output, index=False, encoding='utf-8-sig')
    print(f"Statistics saved: {stats_output}")
    print(stats_df)

    # ===== Set angles =====
    angles = np.linspace(0, 2 * np.pi, len(DIMENSIONS), endpoint=False).tolist()
    angles += angles[:1]

    all_means = summary_pivot.values.flatten()
    y_min = all_means.min()
    y_max = all_means.max()

    # ===== Figure 1: all 4 groups overlaid =====
    fig1, ax1 = plt.subplots(figsize=FIGSIZE_COMBINED, subplot_kw=dict(projection='polar'))

    for treatment in TREATMENT_ORDER:
        values = summary_pivot.loc[treatment].tolist()
        values += values[:1]
        ax1.plot(angles, values, 'o-', linewidth=2,
                label=treatment, color=COLORS[treatment])
        ax1.fill(angles, values, alpha=0.15, color=COLORS[treatment])

    ax1.set_ylim(y_min, y_max)
    ax1.set_xticks(angles[:-1])
    ax1.set_xticklabels(DIMENSIONS, size=10)
    ax1.grid(True, linestyle='--', alpha=0.7)
    ax1.legend(loc='upper right', bbox_to_anchor=(1.3, 1.1))

    plt.tight_layout()
    combined_svg = os.path.join(OUTPUT_PATH, 'radar_plot_combined.svg')
    plt.savefig(combined_svg, format='svg', bbox_inches='tight',
                facecolor='white', edgecolor='none')
    print(f"Combined plot saved: {combined_svg}")
    plt.close()

    # ===== Figure 2: 4 groups separated (2x2 grid) =====
    fig2, axes = plt.subplots(2, 2, figsize=FIGSIZE_SEPARATE,
                              subplot_kw=dict(projection='polar'))
    axes = axes.flatten()

    for idx, treatment in enumerate(TREATMENT_ORDER):
        ax = axes[idx]
        values = summary_pivot.loc[treatment].tolist()
        values += values[:1]
        ax.plot(angles, values, 'o-', linewidth=2.5,
                color=COLORS[treatment])
        ax.fill(angles, values, alpha=0.25, color=COLORS[treatment])
        ax.set_ylim(y_min, y_max)
        ax.set_xticks(angles[:-1])
        ax.set_xticklabels(DIMENSIONS, size=9)
        ax.grid(True, linestyle='--', alpha=0.7)
        ax.set_title(treatment, size=14, weight='bold', pad=20)

    plt.tight_layout()
    separate_svg = os.path.join(OUTPUT_PATH, 'radar_plot_separate.svg')
    plt.savefig(separate_svg, format='svg', bbox_inches='tight',
                facecolor='white', edgecolor='none')
    print(f"Separate plot saved: {separate_svg}")
    plt.close()

    print("\nAll done!")


if __name__ == "__main__":
    if not INPUT_PATH or not OUTPUT_PATH:
        print("Please set INPUT_PATH and OUTPUT_PATH first!")
        print("Find these lines and modify:")
        print('INPUT_PATH = r"your_input_excel_path"')
        print('OUTPUT_PATH = r"your_output_folder_path"')
    else:
        main()