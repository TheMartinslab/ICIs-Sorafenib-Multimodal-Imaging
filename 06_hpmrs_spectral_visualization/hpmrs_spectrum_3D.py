#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
3D waterfall / ribbon plot generator - Python version

Function: generate high-quality 3D waterfall plots from jMRUI txt files, with layered saving.

Output (all written to the output folder, base name = input file stem):
  1. {base}_complete.tiff  - full raster image with labels and Lac/Pyr ratio text (600 DPI)
  2. {base}_axes.svg / {base}_axes.eps - axes-only vector files (for overlaying)
  3. {base}_ribbon.tiff     - ribbon surface only, no axes (600 DPI)
All outputs share the same size and view angle, so they overlay perfectly in a vector editor.

All user-adjustable settings are in the USER SETTINGS block right below.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import matplotlib.colors as mcolors
import re
import os
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

# =====================================================================
# ============================ USER SETTINGS ==========================
# =====================================================================

# --- File paths ---
INPUT_FILE = r''     # Input txt file, e.g. r"D:\your\path\Results\sample_D12.txt"
OUTPUT_FOLDER = r''  # Output folder, e.g. r"D:\your\path\Ribbon_plot"

# --- Data / peak-mapping parameters (kept identical to the MATLAB version) ---
USER_POINTS_IN_DATASET = 1024
PYRUVATE_POINT_INDEX = 412
LACTATE_POINT_INDEX = 723
PYRUVATE_PPM = 171
LACTATE_PPM = 183

# --- Display range ---
PPM_RANGE_MIN = 160
PPM_RANGE_MAX = 195

# --- Baseline ---
BASELINE_MULTIPLIER = 1.1

# --- Colormap (ice blue): light blue -> deep blue, RGB 0-255 ---
COLOR_LIGHT = [180, 220, 255]  # ice blue
COLOR_DARK = [0, 60, 160]      # ocean blue

# --- Figure parameters ---
FIG_SIZE = (12, 9)
VIEW_ANGLE = (20, -60)  # elev=20, azim=-60, fixed angle
DPI = 600

# =====================================================================
# ====================== Nothing below needs editing ==================
# =====================================================================

class RibbonPlot3D:
    def __init__(self, input_file, output_folder=None):
        """
        Initialize the 3D waterfall plot generator.

        Parameters
        ----------
        input_file : str
            Path to the jMRUI txt file.
        output_folder : str, optional
            Output folder; defaults to the same directory as the input file.
        """
        self.input_file = Path(input_file)
        self.output_folder = Path(output_folder) if output_folder else self.input_file.parent
        self.base_name = self.input_file.stem

        # User parameters (read from the USER SETTINGS block)
        self.user_points_in_dataset = USER_POINTS_IN_DATASET
        self.pyruvate_point_index = PYRUVATE_POINT_INDEX
        self.lactate_point_index = LACTATE_POINT_INDEX
        self.pyruvate_ppm = PYRUVATE_PPM
        self.lactate_ppm = LACTATE_PPM
        self.ppm_range_min = PPM_RANGE_MIN
        self.ppm_range_max = PPM_RANGE_MAX
        self.baseline_multiplier = BASELINE_MULTIPLIER

        # Figure parameters
        self.fig_size = FIG_SIZE
        self.view_angle = VIEW_ANGLE
        self.dpi = DPI

        # Data storage
        self.original_fft_data = None  # raw data, used for the L/P ratio
        self.fft_real_reshaped = None  # transformed data, used for plotting
        self.ppm_axis = None
        self.time_axis = None
        self.num_datasets = None
        self.lac_pyr_ratio = 0

    def read_jmrui_file(self):
        """Read a jMRUI txt file (mirrors the original MATLAB logic)."""
        print(f"Reading file: {self.input_file}")

        with open(self.input_file, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.readlines()

        L = self.user_points_in_dataset

        # Find the number of datasets
        num_datasets = None
        for line in content:
            if 'DatasetsInFile:' in line:
                numbers = re.findall(r'\d+', line)
                if numbers:
                    num_datasets = int(numbers[0])
                break

        # Find the data start line
        data_start_idx = None
        for i, line in enumerate(content):
            if 'sig(real)' in line:
                data_start_idx = i + 1
                break

        if data_start_idx is None:
            raise ValueError("Could not find the data start line")

        # Extract data
        data_lines = content[data_start_idx:]
        data = []

        for line in data_lines:
            line = line.strip()
            if line:
                # Extract numbers (including scientific notation)
                numbers = re.findall(r'-?\d+\.?\d*[Ee]?[+-]?\d*', line)
                if len(numbers) >= 4:
                    try:
                        row = [float(n) for n in numbers[:4]]
                        data.append(row)
                    except ValueError:
                        continue

        data = np.array(data)
        print(f"Read {len(data)} rows of data")

        # Process spectral data
        fft_real = data[:, 2]  # 3rd column (0-indexed)
        fft_imag = data[:, 3]  # 4th column

        if num_datasets is None:
            num_datasets = len(fft_real) // L

        self.num_datasets = int(num_datasets)
        expected_length = L * self.num_datasets

        # Adjust data length
        if len(fft_real) != expected_length:
            if len(fft_real) > expected_length:
                fft_real = fft_real[:expected_length]
                fft_imag = fft_imag[:expected_length]
            else:
                padding = expected_length - len(fft_real)
                fft_real = np.concatenate([fft_real, np.zeros(padding)])
                fft_imag = np.concatenate([fft_imag, np.zeros(padding)])

        # Reshape data
        fft_real_reshaped = fft_real.reshape(L, self.num_datasets, order='F')  # Fortran order like MATLAB

        # Take absolute value to remove negatives
        fft_real_reshaped = np.abs(fft_real_reshaped)

        print(f"Number of datasets: {self.num_datasets}")
        print(f"Points per dataset: {L}")
        print(f"Data shape: {fft_real_reshaped.shape}")

        # Keep the raw data for the L/P ratio
        self.original_fft_data = fft_real_reshaped

        return fft_real_reshaped

    def create_ppm_axis(self, fft_real_reshaped):
        """Create the ppm axis and resample (mirrors the original MATLAB logic)."""
        L = self.user_points_in_dataset

        # Compute the original ppm axis from the known points
        slope = (self.lactate_ppm - self.pyruvate_ppm) / (self.lactate_point_index - self.pyruvate_point_index)
        intercept = self.pyruvate_ppm - slope * self.pyruvate_point_index
        point_indices = np.arange(1, L + 1)  # MATLAB is 1-indexed
        original_ppm_axis = slope * point_indices + intercept

        # Create a fixed ppm axis: from 195 to 160 (left to right)
        ppm_axis = np.linspace(self.ppm_range_max, self.ppm_range_min, L)

        # Resample data onto the fixed ppm axis
        new_fft_real_reshaped = np.zeros((L, self.num_datasets))

        for i in range(L):
            # Find the closest point
            closest_idx = np.argmin(np.abs(original_ppm_axis - ppm_axis[i]))
            new_fft_real_reshaped[i, :] = fft_real_reshaped[closest_idx, :]

        # Boundary fill
        original_min = np.min(original_ppm_axis)
        original_max = np.max(original_ppm_axis)

        for i in range(L):
            if ppm_axis[i] < original_min:
                min_idx = np.argmin(np.abs(original_ppm_axis - original_min))
                new_fft_real_reshaped[i, :] = fft_real_reshaped[min_idx, :]
            elif ppm_axis[i] > original_max:
                max_idx = np.argmin(np.abs(original_ppm_axis - original_max))
                new_fft_real_reshaped[i, :] = fft_real_reshaped[max_idx, :]

        print(f"Original PPM range: {original_min:.1f} - {original_max:.1f}")
        print(f"Fixed PPM range: {ppm_axis[-1]:.1f} - {ppm_axis[0]:.1f}")

        return new_fft_real_reshaped, ppm_axis

    def create_time_axis(self):
        """Create the time axis."""
        return np.linspace(0, 120, self.num_datasets)

    def calculate_baseline_and_ratio(self):
        """Compute the baseline and the Lac/Pyr ratio (uses the raw data for the ratio)."""
        # Baseline over the 162-168 ppm region - uses the transformed data
        baseline_indices = (self.ppm_axis >= 162) & (self.ppm_axis <= 168)
        if np.any(baseline_indices):
            baseline_values = self.fft_real_reshaped[baseline_indices, :]
            baseline_average = np.mean(baseline_values)
        else:
            baseline_average = np.percentile(self.fft_real_reshaped, 10)

        adjusted_baseline = baseline_average * self.baseline_multiplier

        print(f"Original baseline average: {baseline_average:.2f}")
        print(f"Adjusted baseline: {adjusted_baseline:.2f} (multiplier: {self.baseline_multiplier})")

        # Compute the Lac/Pyr ratio - using the raw data
        print(f"Computing L/P ratio from raw data...")
        print(f"Pyruvate peak position: point {self.pyruvate_point_index} (raw-data index)")
        print(f"Lactate peak position: point {self.lactate_point_index} (raw-data index)")

        # Extract signals from the raw data (MATLAB is 1-indexed)
        pyruvate_signals = self.original_fft_data[self.pyruvate_point_index - 1, :]
        lactate_signals = self.original_fft_data[self.lactate_point_index - 1, :]

        pyruvate_auc = np.sum(pyruvate_signals)
        lactate_auc = np.sum(lactate_signals)

        if pyruvate_auc > 0:
            self.lac_pyr_ratio = lactate_auc / pyruvate_auc
        else:
            self.lac_pyr_ratio = 0

        print(f"Lac/Pyr AUC ratio analysis (from raw data):")
        print(f"- Pyruvate AUC (point index {self.pyruvate_point_index}, {self.pyruvate_ppm} ppm): {pyruvate_auc:.2f}")
        print(f"- Lactate AUC (point index {self.lactate_point_index}, {self.lactate_ppm} ppm): {lactate_auc:.2f}")
        print(f"- Lac/Pyr ratio: {self.lac_pyr_ratio:.3f}")

        return baseline_average, adjusted_baseline

    def create_custom_colormap(self):
        """Create a custom ice-blue colormap (light blue to deep blue)."""
        color1 = np.array(COLOR_LIGHT) / 255
        color2 = np.array(COLOR_DARK) / 255

        # Create a 256-level gradient
        colors = np.zeros((256, 3))
        for i in range(3):  # RGB channels
            colors[:, i] = np.linspace(color1[i], color2[i], 256)

        custom_cmap = mcolors.ListedColormap(colors, name='ice_blue')
        return custom_cmap

    def process_color_data(self, data):
        """Log-compress the color data (mirrors the original MATLAB logic)."""
        color_data = data.T  # transpose to match surf requirements

        print(f"Raw data range: {np.min(color_data):.2f} - {np.max(color_data):.2f}")

        # Log compression: only for color mapping
        epsilon = np.max(color_data) * 0.001  # 0.1% of the max as offset
        log_data = np.log(color_data + epsilon)
        normalized_colors = (log_data - np.min(log_data)) / (np.max(log_data) - np.min(log_data))

        print(f"Color range after log compression: {np.min(normalized_colors):.3f} - {np.max(normalized_colors):.3f}")
        print(f"Median after log compression: {np.median(normalized_colors):.3f}")

        return color_data, normalized_colors

    def create_3d_plot(self, include_labels=True, include_ratio_text=True, save_axes_only=False):
        """Create the 3D waterfall plot."""
        # Set up the figure
        fig = plt.figure(figsize=self.fig_size, facecolor='white')
        ax = fig.add_subplot(111, projection='3d')

        if not save_axes_only:
            # Build the mesh
            X, Y = np.meshgrid(self.ppm_axis, self.time_axis)

            # Process color data
            Z, normalized_colors = self.process_color_data(self.fft_real_reshaped)

            # Draw row by row to avoid complex surface settings
            custom_cmap = self.create_custom_colormap()

            # Draw the wireframe row by row for better control
            for i in range(len(self.time_axis)):
                y_val = self.time_axis[i]
                z_line = Z[i, :]
                color_val = np.mean(normalized_colors[i, :])  # use the average color value
                color = custom_cmap(color_val)

                ax.plot(self.ppm_axis, [y_val] * len(self.ppm_axis), z_line,
                       color=color, linewidth=0.5, alpha=0.8)
        else:
            # Dummy data just for the axes
            X, Y = np.meshgrid(self.ppm_axis[[0, -1]], self.time_axis[[0, -1]])
            Z_dummy = np.array([[0, 0], [np.max(self.fft_real_reshaped), np.max(self.fft_real_reshaped)]])
            ax.plot_surface(X, Y, Z_dummy, alpha=0)  # invisible surface

        # Set axes - mirrors the MATLAB settings
        ax.view_init(*self.view_angle)
        ax.set_xlim(self.ppm_range_min, self.ppm_range_max)
        ax.invert_xaxis()  # invert X: 195 on the left, 160 on the right
        ax.set_ylim(0, 120)

        if not save_axes_only:
            ax.set_zlim(0, np.max(self.fft_real_reshaped))

        # Turn off grid and panes
        ax.grid(False)
        ax.xaxis.pane.set_visible(False)
        ax.yaxis.pane.set_visible(False)
        ax.zaxis.pane.set_visible(False)

        # Tick direction
        ax.tick_params(direction='out')

        if include_labels:
            # Axis labels - parallel orientation
            ax.set_xlabel('Chemical shift (ppm)', fontsize=14, fontweight='bold', rotation=0)
            ax.set_ylabel('Time (seconds)', fontsize=14, fontweight='bold', rotation=0)
            ax.set_zlabel('Signal Intensity', fontsize=14, fontweight='bold', rotation=90)

        if include_ratio_text and not save_axes_only:
            # Add the ratio text
            xlims = ax.get_xlim()
            ylims = ax.get_ylim()
            zlims = ax.get_zlim()

            text_x = xlims[0] + (xlims[1] - xlims[0]) * 0.15
            text_y = ylims[0] + (ylims[1] - ylims[0]) * 0.85
            text_z = zlims[0] + (zlims[1] - zlims[0]) * 0.6

            ratio_text = f'Lac/Pyr Ratio: {self.lac_pyr_ratio:.3f}'
            ax.text(text_x, text_y, text_z, ratio_text,
                   fontsize=12, fontweight='bold',
                   bbox=dict(boxstyle="round,pad=0.3", facecolor='white', edgecolor='black'),
                   horizontalalignment='left', verticalalignment='center')

        # Background
        fig.patch.set_facecolor('white')
        ax.set_facecolor('white')

        return fig, ax

    def save_figure(self, fig, suffix, format_type='tiff'):
        """Save the figure - high-quality output."""
        if format_type == 'tiff':
            filename = self.output_folder / f"{self.base_name}_{suffix}.tiff"
            fig.savefig(filename,
                       dpi=self.dpi,
                       format='tiff',
                       facecolor='white',
                       edgecolor='none',
                       bbox_inches='tight',
                       pad_inches=0.1,
                       pil_kwargs={'compression': 'tiff_lzw'})  # lossless compression
        elif format_type == 'svg':
            filename = self.output_folder / f"{self.base_name}_{suffix}.svg"
            fig.savefig(filename,
                       format='svg',
                       facecolor='white',
                       edgecolor='none',
                       bbox_inches='tight',
                       pad_inches=0.1)
        elif format_type == 'eps':
            filename = self.output_folder / f"{self.base_name}_{suffix}.eps"
            fig.savefig(filename,
                       format='eps',
                       facecolor='white',
                       edgecolor='none',
                       bbox_inches='tight',
                       pad_inches=0.1)

        print(f"Saved: {filename}")
        return filename

    def generate_all_plots(self):
        """Generate all figures with layered saving."""
        print("\n=== Processing data ===")

        # Read and process data
        fft_data = self.read_jmrui_file()
        self.fft_real_reshaped, self.ppm_axis = self.create_ppm_axis(fft_data)
        self.time_axis = self.create_time_axis()
        baseline_avg, baseline_adj = self.calculate_baseline_and_ratio()

        print(f"\n=== Generating figures ===")

        # Figure 1: full raster
        print("\n--- Figure 1: full raster ---")
        fig1, ax1 = self.create_3d_plot(include_labels=True, include_ratio_text=True)
        self.save_figure(fig1, 'complete', 'tiff')
        plt.close(fig1)

        # Figure 2: axes-only vector
        print("\n--- Figure 2: axes-only vector ---")
        fig2, ax2 = self.create_3d_plot(include_labels=True, include_ratio_text=False, save_axes_only=True)
        self.save_figure(fig2, 'axes', 'svg')
        self.save_figure(fig2, 'axes', 'eps')
        plt.close(fig2)

        # Figure 3: ribbon surface only, no axes
        print("\n--- Figure 3: ribbon surface only ---")
        fig3, ax3 = self.create_3d_plot(include_labels=False, include_ratio_text=False)
        # Hide axes
        ax3.set_axis_off()
        self.save_figure(fig3, 'ribbon', 'tiff')
        plt.close(fig3)

        # Preview
        print("\n--- Preview ---")
        fig_preview, ax_preview = self.create_3d_plot(include_labels=True, include_ratio_text=True)
        fig_preview.suptitle(f'3D Ribbon Plot Preview - {self.base_name}', fontsize=16, fontweight='bold')

        print(f"\n=== Layered saving complete ===")
        print(f"Generated files:")
        print(f"1. Full raster: {self.base_name}_complete.tiff (600 DPI)")
        print(f"2. Axes vector: {self.base_name}_axes.svg & {self.base_name}_axes.eps")
        print(f"3. Ribbon raster: {self.base_name}_ribbon.tiff (600 DPI)")
        print(f"\nData info:")
        print(f"- Point count: {self.user_points_in_dataset}")
        print(f"- Number of datasets: {self.num_datasets}")
        print(f"- PPM range: {self.ppm_range_min} - {self.ppm_range_max}")
        print(f"- Lac/Pyr ratio: {self.lac_pyr_ratio:.3f}")
        print(f"\nAll images share the same size and view angle and overlay cleanly in a vector editor.")

        plt.show()  # show the preview


if __name__ == "__main__":
    if not INPUT_FILE or not OUTPUT_FOLDER:
        print("Please set INPUT_FILE and OUTPUT_FOLDER in the USER SETTINGS block first!")
    else:
        plotter = RibbonPlot3D(INPUT_FILE, OUTPUT_FOLDER)
        try:
            plotter.generate_all_plots()
            print("\nDone! Python version generated successfully.")
        except Exception as e:
            print(f"\nGeneration failed: {e}")
            import traceback
            traceback.print_exc()