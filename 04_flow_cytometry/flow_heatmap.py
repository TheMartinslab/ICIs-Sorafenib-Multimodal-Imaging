#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Flow cytometry heatmap generator

Function: generate a flow-cytometry heatmap from Excel, with group labels and a top color bar.
Uses a per-row gap and TwoSlopeNorm for the colormap.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import pdist
import matplotlib.patches as patches
import matplotlib.colors as mcolors
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

# ===== User settings =====

# File paths
input_file = r''    # Set the input Excel path, e.g. r"D:\your\path\data.xlsx"
output_folder = r''  # Set the output folder, e.g. r"D:\your\path"

# Data column range (e.g. 'C:K')
data_columns = 'C:J'

# Group colors
group_color_mapping = {
    'Iso': '#B0B0B0',
    'ICIs': '#6C90B9',
    'Sor': '#6FA896',
    'Combo': '#D2876D',
}

# === Heatmap colormap colors (do not change) ===
cmap_colors = [
    '#486A9A',  # dark blue
    '#AFC8DD',  # light blue
    '#E8EDF2',  # cool white
    '#F5F5F5',  # mid white
    '#F3ECE6',  # warm white
    '#EFC6B3',  # light orange
    '#D2876D',  # dark orange
]
cmap_vmin = -1.5
cmap_vmax = 1.5
cmap_vcenter = 0  # Data value anchored to the white/middle color

# === Row-gap settings ===
# Insert a white gap after row N (0-indexed).
# Row 0 is the first data column, row 1 the second, etc.; a gap between them -> gap_after_rows = [0]
gap_after_rows = [0]
gap_width = 0.1

# ===== Nothing below needs editing =====

class FlowHeatmapGenerator:
    def __init__(self, input_file, output_folder, data_columns=None):
        self.input_file = Path(input_file)
        self.output_folder = Path(output_folder)
        self.output_folder.mkdir(exist_ok=True)
        self.data_columns = data_columns

        self.fig_width = 12
        self.fig_height = 8
        self.dpi = 600

        self.group_colors = group_color_mapping

        self.data = None
        self.heatmap_data = None
        self.group_info = None

    def read_data(self):
        print(f"Reading file: {self.input_file}")
        df = pd.read_excel(self.input_file)

        if 'Mouse_ID' not in df.columns or 'Group' not in df.columns:
            raise ValueError("Excel file must contain 'Mouse_ID' and 'Group' columns")

        if self.data_columns:
            excel_cols = df.columns.tolist()
            selected_cols = ['Mouse_ID', 'Group']

            # Parse column spec: supports 'C:K' slice syntax or a ['C','D',...] list
            if isinstance(self.data_columns, str) and ':' in self.data_columns:
                start, end = self.data_columns.split(':')
                start_idx = ord(start.upper()) - ord('A')
                end_idx = ord(end.upper()) - ord('A')
                col_indices = range(start_idx, end_idx + 1)
            else:
                col_indices = [ord(c.upper()) - ord('A') for c in self.data_columns]

            for col_idx in col_indices:
                if col_idx < len(excel_cols):
                    selected_cols.append(excel_cols[col_idx])
                else:
                    print(f"Warning: column index {col_idx} out of range, skipping")

            df = df[selected_cols]
        else:
            data_cols = df.columns[2:].tolist()
            df = df[['Mouse_ID', 'Group'] + data_cols]

        print(f"Data read: {df.shape[1]-2} cell types, {df.shape[0]} mice")

        unique_groups = df['Group'].unique()
        for group in unique_groups:
            if group not in self.group_colors:
                print(f"Warning: group '{group}' has no color mapping")

        self.data = df
        return df

    def prepare_heatmap_data(self):
        data_cols = self.data.columns[2:]
        heatmap_data = self.data[data_cols].T
        heatmap_data.columns = self.data['Mouse_ID']
        group_info = self.data[['Mouse_ID', 'Group']].set_index('Mouse_ID')
        self.heatmap_data = heatmap_data
        self.group_info = group_info
        return heatmap_data, group_info

    def cluster_rows(self, data):
        """Keep the original Excel row order."""
        return list(range(len(data.index)))

    def arrange_columns_by_group(self, data, group_info):
        ordered_columns = []
        group_order = ['Iso', 'ICIs', 'Sor', 'Combo']

        for group in group_order:
            group_mice = group_info[group_info['Group'] == group].index.tolist()
            if len(group_mice) > 1:
                group_data = data[group_mice]
                try:
                    col_distances = pdist(group_data.T, metric='euclidean')
                    col_linkage = linkage(col_distances, method='ward')
                    dendro = dendrogram(col_linkage, no_plot=True)
                    group_order_idx = dendro['leaves']
                    ordered_group_mice = [group_mice[i] for i in group_order_idx]
                except:
                    ordered_group_mice = group_mice
            else:
                ordered_group_mice = group_mice
            ordered_columns.extend(ordered_group_mice)

        return ordered_columns

    def create_heatmap(self):
        data, group_info = self.prepare_heatmap_data()
        row_order = self.cluster_rows(data)
        col_order = self.arrange_columns_by_group(data, group_info)
        data_ordered = data.iloc[row_order, :][col_order]

        n_rows, n_cols = data_ordered.shape

        # Compute Z-score
        data_array = data_ordered.values.astype(float)
        data_zscore = np.zeros_like(data_array)
        for i in range(data_array.shape[0]):
            row = data_array[i, :]
            mean_val = np.mean(row)
            std_val = np.std(row, ddof=1)
            if std_val > 0:
                data_zscore[i, :] = (row - mean_val) / std_val
            else:
                data_zscore[i, :] = 0

        # Build row-coordinate mapping with gaps
        y_positions = []
        current_y = 0
        for i in range(n_rows):
            y_positions.append(current_y)
            if i in gap_after_rows:
                current_y += 1 + gap_width
            else:
                current_y += 1
        total_height = current_y

        # Figure size
        aspect_ratio = n_cols / total_height
        if aspect_ratio > 1:
            fig_width = self.fig_width
            fig_height = self.fig_width / aspect_ratio
        else:
            fig_height = self.fig_height
            fig_width = self.fig_height * aspect_ratio

        fig, ax = plt.subplots(figsize=(fig_width, fig_height), facecolor='white')

        # colormap + norm
        cmap = LinearSegmentedColormap.from_list('custom', cmap_colors, N=256)
        norm = TwoSlopeNorm(vcenter=cmap_vcenter, vmin=cmap_vmin, vmax=cmap_vmax)

        # Draw the heatmap row by row
        for i in range(n_rows):
            y = y_positions[i]
            row_data = data_zscore[i:i+1, :]
            extent = [-0.5, n_cols - 0.5, y + 0.5, y - 0.5]
            ax.imshow(row_data, cmap=cmap, aspect='auto', norm=norm,
                      extent=extent, interpolation='nearest')

        # White cell grid lines
        for i in range(n_rows):
            y = y_positions[i]
            ax.plot([-0.5, n_cols - 0.5], [y - 0.5, y - 0.5], color='white', linewidth=0.5)
            ax.plot([-0.5, n_cols - 0.5], [y + 0.5, y + 0.5], color='white', linewidth=0.5)

        for j in range(n_cols + 1):
            x_pos = j - 0.5
            for i in range(n_rows):
                y = y_positions[i]
                ax.plot([x_pos, x_pos], [y - 0.5, y + 0.5], color='white', linewidth=0.5)

        # Remove spines
        for spine in ax.spines.values():
            spine.set_visible(False)

        # Axis limits
        ax.set_xlim(-0.5, n_cols - 0.5)
        ax.set_ylim(total_height - 0.5, -1.7)

        # No x ticks
        ax.set_xticks([])
        ax.set_xticklabels([])
        ax.tick_params(axis='x', which='both', length=0)

        # Place y labels at the actual positions
        ax.set_yticks(y_positions)
        ax.set_yticklabels(data_ordered.index, fontsize=10)

        # colorbar
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cbar = plt.colorbar(sm, ax=ax, shrink=0.6, aspect=15, pad=0.02)
        cbar.set_label('Z-score', fontsize=12, fontweight='bold')
        cbar.outline.set_visible(False)

        # Group color bar (top)
        self.add_group_color_bar(ax, col_order, group_info, n_cols)

        # Labels
        ax.set_xlabel('Mice (grouped by treatment)', fontsize=14, fontweight='bold')
        ax.set_ylabel('Cell Types', fontsize=14, fontweight='bold')

        plt.tight_layout()

        print(f"Heatmap size: {n_rows} rows x {n_cols} cols")
        print(f"Gap position: after row {gap_after_rows}")

        return fig, ax, data_ordered

    def add_group_color_bar(self, ax, col_order, group_info, n_cols):
        group_ranges = {}
        for i, mouse_id in enumerate(col_order):
            group = group_info.loc[mouse_id, 'Group']
            if group not in group_ranges:
                group_ranges[group] = []
            group_ranges[group].append(i)

        for group, positions in group_ranges.items():
            if len(positions) > 0:
                start_pos = min(positions) - 0.5
                end_pos = max(positions) + 0.5
                width = end_pos - start_pos

                bar_bottom = -1.1
                bar_height = 0.6
                color = self.group_colors.get(group, '#808080')

                rect = patches.Rectangle(
                    (start_pos, bar_bottom), width, bar_height,
                    facecolor=color, edgecolor='none',
                    clip_on=False
                )
                ax.add_patch(rect)

                center_pos = (start_pos + end_pos) / 2
                ax.text(center_pos, bar_bottom + bar_height / 2, group,
                        ha='center', va='center', fontsize=11, fontweight='bold',
                        color='black', clip_on=False)

    def save_figure(self, fig, suffix='heatmap'):
        base_name = self.input_file.stem

        svg_file = self.output_folder / f"{base_name}_{suffix}.svg"
        fig.savefig(svg_file, format='svg', dpi=self.dpi,
                    bbox_inches='tight', pad_inches=0,
                    facecolor='white', edgecolor='none')
        print(f"Vector saved: {svg_file}")

        tiff_file = self.output_folder / f"{base_name}_{suffix}.tiff"
        fig.savefig(tiff_file, format='tiff', dpi=self.dpi,
                    bbox_inches='tight', pad_inches=0,
                    facecolor='white', edgecolor='none',
                    pil_kwargs={'compression': 'tiff_lzw'})
        print(f"Raster saved: {tiff_file}")

        return svg_file, tiff_file

    def generate_heatmap(self):
        print("=== Generating flow-cytometry heatmap ===")
        self.read_data()
        fig, ax, data_ordered = self.create_heatmap()
        svg_file, tiff_file = self.save_figure(fig, 'heatmap')

        print(f"\n=== Done ===")
        print(f"Data dimensions: {data_ordered.shape[1]} mice x {data_ordered.shape[0]} cell types")
        print(f"Output files:")
        print(f"  - Vector: {svg_file.name}")
        print(f"  - Raster: {tiff_file.name}")

        plt.show()
        return fig, ax


if __name__ == "__main__":
    if not input_file or not output_folder:
        print("Please set input_file and output_folder first!")
        print("Find these lines and modify:")
        print("input_file = r'your_input_excel_path'")
        print("output_folder = r'your_output_folder_path'")
    else:
        try:
            generator = FlowHeatmapGenerator(
                input_file=input_file,
                output_folder=output_folder,
                data_columns=data_columns
            )
            fig, ax = generator.generate_heatmap()
            print("\nHeatmap generated successfully!")
        except Exception as e:
            print(f"\nGeneration failed: {e}")
            import traceback
            traceback.print_exc()