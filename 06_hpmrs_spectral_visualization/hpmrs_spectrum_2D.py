#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Multi-timepoint 2D spectral overlay generator - final version
Based on the original 3D waterfall code; extracts specific timepoints to make a 2D overlay.

Function: extract spectra at chosen timepoints from jMRUI txt files and overlay them in 2D.
Features: each line independently normalized, 165-190 ppm display range, 4:3 frame ratio.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import re
import os
from pathlib import Path
import warnings
import glob
from collections import OrderedDict
from scipy import signal
from scipy.ndimage import gaussian_filter1d
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
warnings.filterwarnings('ignore')

# =====================================================================
# ============================ USER SETTINGS ==========================
# =====================================================================

# --- File paths and mouse ID ---
MOUSE_ID = ''        # Your mouse ID, e.g. 'M1'
DATA_FOLDER = r''    # Data folder, e.g. r"D:\your\path\Results"
OUTPUT_FOLDER = r''  # Output folder, e.g. r"D:\your\path\Overlay_plot"

# --- Timepoint extraction: which second to extract, and the line color, per timepoint ---
TIME_EXTRACTION = {
    'D0': {'second': 9, 'color': '#1f77b4', 'label': 'D0'},        # blue
    'D8': {'second': 7, 'color': '#ff7f0e', 'label': 'D8'},        # orange
    'last': {'second': 10, 'color': '#2ca02c', 'label': 'last'}    # green
}

# --- PPM mapping parameters per timepoint (adjust if peak positions differ) ---
TIMEPOINT_PARAMS = {
    'D0': {
        'pyruvate_point_index': 408,  # D0 pyruvate peak index
        'lactate_point_index': 722,   # D0 lactate peak index
        'pyruvate_ppm': 171,          # D0 pyruvate peak ppm
        'lactate_ppm': 183            # D0 lactate peak ppm
    },
    'D8': {
        'pyruvate_point_index': 411,  # D8 pyruvate peak index
        'lactate_point_index': 724,   # D8 lactate peak index
        'pyruvate_ppm': 171,
        'lactate_ppm': 183
    },
    'last': {  # auto-detected as D12/D15/D16
        'pyruvate_point_index': 411,  # last pyruvate peak index
        'lactate_point_index': 724,   # last lactate peak index
        'pyruvate_ppm': 171,
        'lactate_ppm': 183
    }
}

# --- Peak-protection regions (ppm_min, ppm_max) ---
PEAK_PROTECTION_RANGES = [
    (170, 172),      # pyruvate: 171 +/- 1 ppm
    (175.5, 176.5),  # pyruvate-hydrate: 176 +/- 0.5 ppm
    (178, 179),      # alanine: 178 +/- 0.5 ppm
    (182, 184)       # lactate: 183 +/- 1 ppm
]

# --- Display range and figure layout ---
PPM_RANGE_MIN = 165      # display range min
PPM_RANGE_MAX = 190      # display range max
Y_AXIS_USAGE = 2/3       # fraction of Y-axis space used by the 3 lines
FIG_SIZE = (16, 12)      # figure size (4:3 ratio)
DPI = 600
USER_POINTS_IN_DATASET = None  # None = auto-detect 1024 or 2048

# =====================================================================
# ====================== Nothing below needs editing ==================
# =====================================================================

class MouseTimeSeriesPlot:
    def __init__(self):
        """Multi-timepoint 2D spectral overlay generator."""
        # Basic settings
        self.mouse_id = None
        self.data_folder = None
        self.output_folder = None
        self.found_files = {}
        self.last_timepoint = None

        # Timepoint extraction settings (from the USER SETTINGS block)
        self.time_extraction = {k: dict(v) for k, v in TIME_EXTRACTION.items()}

        # PPM mapping parameters (from the USER SETTINGS block)
        self.timepoint_params = {k: dict(v) for k, v in TIMEPOINT_PARAMS.items()}

        # Peak-protection regions (from the USER SETTINGS block)
        self.peak_protection_ranges = list(PEAK_PROTECTION_RANGES)

        # General parameters (from the USER SETTINGS block)
        self.user_points_in_dataset = USER_POINTS_IN_DATASET  # None = auto-detect 1024/2048
        self.ppm_range_min = PPM_RANGE_MIN
        self.ppm_range_max = PPM_RANGE_MAX
        self.fig_size = FIG_SIZE
        self.dpi = DPI
        self.y_axis_usage = Y_AXIS_USAGE

        # Data storage
        self.ppm_axes = {}
        self.extracted_spectra = {}
        self.smoothed_spectra = {}

    def setup(self, mouse_id, data_folder, output_folder=None):
        """Set the basic parameters."""
        self.mouse_id = mouse_id
        self.data_folder = Path(data_folder)
        self.output_folder = Path(output_folder) if output_folder else self.data_folder

        print(f"=== Setup complete ===")
        print(f"Mouse ID: {self.mouse_id}")
        print(f"Data folder: {self.data_folder}")
        print(f"Output folder: {self.output_folder}")

    def find_mouse_files(self):
        """Scan the folder for all timepoint files of this mouse."""
        print(f"\n=== Scanning files ===")

        d0_pattern = f"{self.mouse_id}_D0.txt"
        d8_pattern = f"{self.mouse_id}_D8.txt"

        d0_files = list(self.data_folder.glob(d0_pattern))
        d8_files = list(self.data_folder.glob(d8_pattern))

        if not d0_files:
            raise FileNotFoundError(f"D0 file not found: {d0_pattern}")
        if not d8_files:
            raise FileNotFoundError(f"D8 file not found: {d8_pattern}")

        self.found_files['D0'] = d0_files[0]
        self.found_files['D8'] = d8_files[0]

        last_file = None
        for day in ['D12', 'D15', 'D16']:
            pattern = f"{self.mouse_id}_{day}.txt"
            files = list(self.data_folder.glob(pattern))
            if files:
                last_file = files[0]
                self.last_timepoint = day
                break

        if not last_file:
            raise FileNotFoundError(f"Third timepoint file not found (D12/D15/D16): {self.mouse_id}_D*.txt")

        self.found_files['last'] = last_file
        self.time_extraction['last']['label'] = self.last_timepoint

        print(f"Files found:")
        for key, file_path in self.found_files.items():
            timepoint = key if key != 'last' else self.last_timepoint
            print(f"  {timepoint}: {file_path.name}")

        return self.found_files

    def read_jmrui_file(self, file_path):
        """Read a single jMRUI txt file - auto-detect the number of data points."""
        print(f"Reading: {file_path.name}")

        with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.readlines()

        # Find the number of datasets and points
        num_datasets = None
        points_per_dataset = None

        for line in content:
            if 'DatasetsInFile:' in line:
                numbers = re.findall(r'\d+', line)
                if numbers:
                    num_datasets = int(numbers[0])
            elif 'PointsInDataset:' in line:
                numbers = re.findall(r'\d+', line)
                if numbers:
                    points_per_dataset = int(numbers[0])

        data_start_idx = None
        for i, line in enumerate(content):
            if 'sig(real)' in line:
                data_start_idx = i + 1
                break

        if data_start_idx is None:
            raise ValueError(f"Could not find the data start line in {file_path.name}")

        data_lines = content[data_start_idx:]
        data = []

        for line in data_lines:
            line = line.strip()
            if line:
                numbers = re.findall(r'-?\d+\.?\d*[Ee]?[+-]?\d*', line)
                if len(numbers) >= 4:
                    try:
                        row = [float(n) for n in numbers[:4]]
                        data.append(row)
                    except ValueError:
                        continue

        data = np.array(data)

        # Auto-detect the number of points
        if points_per_dataset is None:
            total_points = len(data)
            if num_datasets:
                points_per_dataset = total_points // num_datasets
            else:
                if total_points % 2048 == 0:
                    points_per_dataset = 2048
                elif total_points % 1024 == 0:
                    points_per_dataset = 1024
                else:
                    raise ValueError(f"Could not detect the number of points, total: {total_points}")

        # Set the point count on the first read
        if self.user_points_in_dataset is None:
            self.user_points_in_dataset = points_per_dataset
            print(f"  Auto-detected point count: {points_per_dataset}")

        L = self.user_points_in_dataset

        fft_real = data[:, 2]
        fft_imag = data[:, 3]

        if num_datasets is None:
            num_datasets = len(fft_real) // L

        expected_length = L * int(num_datasets)

        if len(fft_real) != expected_length:
            if len(fft_real) > expected_length:
                fft_real = fft_real[:expected_length]
                fft_imag = fft_imag[:expected_length]
            else:
                padding = expected_length - len(fft_real)
                fft_real = np.concatenate([fft_real, np.zeros(padding)])
                fft_imag = np.concatenate([fft_imag, np.zeros(padding)])

        fft_real_reshaped = fft_real.reshape(L, int(num_datasets), order='F')
        fft_real_reshaped = np.abs(fft_real_reshaped)

        print(f"  Number of datasets: {int(num_datasets)}")
        print(f"  Points used: {L}")

        return fft_real_reshaped

    def create_ppm_axis(self, fft_real_reshaped, timepoint):
        """Create the ppm axis and resample."""
        L = self.user_points_in_dataset

        params = self.timepoint_params[timepoint]
        pyruvate_point_index = params['pyruvate_point_index']
        lactate_point_index = params['lactate_point_index']
        pyruvate_ppm = params['pyruvate_ppm']
        lactate_ppm = params['lactate_ppm']

        print(f"      Params: Pyr point {pyruvate_point_index} ({pyruvate_ppm} ppm), Lac point {lactate_point_index} ({lactate_ppm} ppm)")

        slope = (lactate_ppm - pyruvate_ppm) / (lactate_point_index - pyruvate_point_index)
        intercept = pyruvate_ppm - slope * pyruvate_point_index
        point_indices = np.arange(1, L + 1)
        original_ppm_axis = slope * point_indices + intercept

        ppm_axis = np.linspace(self.ppm_range_max, self.ppm_range_min, L)

        num_datasets = fft_real_reshaped.shape[1]
        new_fft_real_reshaped = np.zeros((L, num_datasets))

        for i in range(L):
            closest_idx = np.argmin(np.abs(original_ppm_axis - ppm_axis[i]))
            new_fft_real_reshaped[i, :] = fft_real_reshaped[closest_idx, :]

        original_min = np.min(original_ppm_axis)
        original_max = np.max(original_ppm_axis)

        for i in range(L):
            if ppm_axis[i] < original_min:
                min_idx = np.argmin(np.abs(original_ppm_axis - original_min))
                new_fft_real_reshaped[i, :] = fft_real_reshaped[min_idx, :]
            elif ppm_axis[i] > original_max:
                max_idx = np.argmin(np.abs(original_ppm_axis - original_max))
                new_fft_real_reshaped[i, :] = fft_real_reshaped[max_idx, :]

        print(f"      Original PPM range: {original_min:.1f} - {original_max:.1f}")
        print(f"      Resampled to fixed range: {ppm_axis[-1]:.1f} - {ppm_axis[0]:.1f}")

        return new_fft_real_reshaped, ppm_axis

    def extract_spectrum_at_timepoint(self, fft_data, target_second):
        """Extract the spectrum at a given second from the 120-second data."""
        num_datasets = fft_data.shape[1]
        time_axis = np.linspace(0, 120, num_datasets)
        time_idx = np.argmin(np.abs(time_axis - target_second))
        actual_time = time_axis[time_idx]

        print(f"    Target time: {target_second}s, actual extracted: {actual_time:.1f}s (index: {time_idx})")

        spectrum = fft_data[:, time_idx]
        return spectrum

    def whittaker_baseline(self, y, lam=1e6, p=0.01, niter=10):
        """Whittaker baseline correction."""
        L = len(y)
        D = diags([1, -2, 1], [0, -1, -2], shape=(L, L-2))
        D = lam * D.dot(D.transpose())

        w = np.ones(L)
        W = diags(w, 0, shape=(L, L))

        for i in range(niter):
            W.setdiag(w)
            Z = W + D
            z = spsolve(Z, w * y)
            w = p * (y > z) + (1 - p) * (y < z)

        return z

    def apply_selective_smoothing(self, spectrum, ppm_axis):
        """Selective smoothing: light smoothing in peak regions, heavy smoothing elsewhere."""
        print(f"    Applying selective smoothing...")

        # Build the protection-region mask
        protect_mask = np.zeros(len(ppm_axis), dtype=bool)

        for ppm_min, ppm_max in self.peak_protection_ranges:
            mask = (ppm_axis >= ppm_min) & (ppm_axis <= ppm_max)
            protect_mask |= mask
            peak_count = np.sum(mask)
            print(f"      Protected region {ppm_min}-{ppm_max} ppm: {peak_count} points")

        protected_count = np.sum(protect_mask)
        other_count = len(spectrum) - protected_count
        print(f"    Total protected: {protected_count} points")
        print(f"    Heavy-smoothing region: {other_count} points")

        # Copy the original data
        result = spectrum.copy()

        # === Protected regions: light smoothing ===
        protected_indices = np.where(protect_mask)[0]
        if len(protected_indices) > 0:
            print(f"    Processing protected regions...")

            # Light Savitzky-Golay
            if len(protected_indices) >= 5:
                # Handle each protected region separately
                for ppm_min, ppm_max in self.peak_protection_ranges:
                    region_mask = (ppm_axis >= ppm_min) & (ppm_axis <= ppm_max)
                    region_indices = np.where(region_mask)[0]

                    if len(region_indices) >= 5:
                        region_data = spectrum[region_indices]
                        window = min(7, len(region_indices)//2*2+1)  # small window
                        if window >= 5:
                            smoothed_region = signal.savgol_filter(region_data, window, 2)
                            result[region_indices] = smoothed_region
                            print(f"      Protected region {ppm_min}-{ppm_max} ppm: light smoothing done (window: {window})")

        # === Other regions: heavy smoothing ===
        other_indices = np.where(~protect_mask)[0]
        if len(other_indices) > 10:
            print(f"    Processing other regions - heavy smoothing...")

            other_data = spectrum[other_indices]

            # Step 1: large-window Savitzky-Golay
            window1 = min(31, len(other_data)//10*2+1)
            if window1 >= 5:
                smooth1 = signal.savgol_filter(other_data, window1, 2)
                print(f"      Step 1 - large-window SG filter (window: {window1}): done")
            else:
                smooth1 = other_data

            # Step 2: baseline correction
            baseline = self.whittaker_baseline(smooth1, lam=1e6, p=0.01)  # medium strength
            smooth2 = smooth1 - baseline
            smooth2[smooth2 < 0] = 0
            print(f"      Step 2 - baseline correction: done")

            # Step 3: Gaussian filter
            sigma = len(other_data) / 150  # moderate sigma
            smooth3 = gaussian_filter1d(smooth2, sigma=sigma)
            print(f"      Step 3 - Gaussian filter (sigma: {sigma:.1f}): done")

            # Step 4: moving average
            window_size = max(3, len(other_data) // 150)
            kernel = np.ones(window_size) / window_size
            smooth4 = np.convolve(smooth3, kernel, mode='same')
            print(f"      Step 4 - moving average (window: {window_size}): done")

            # Update the other-region data
            result[other_indices] = smooth4

        # Finally apply a light connective smoothing to avoid seams between regions
        final_window = min(9, len(spectrum)//50*2+1)
        if final_window >= 5:
            result = signal.savgol_filter(result, final_window, 2)
            print(f"    Final connective smoothing (window: {final_window}): done")

        # Statistics
        original_std = np.std(spectrum)
        smooth_std = np.std(result)
        reduction = (1 - smooth_std/original_std) * 100

        print(f"    Smoothing effect: noise reduced {reduction:.1f}%")
        print(f"    Original std: {original_std:.2f} -> smoothed: {smooth_std:.2f}")

        return result

    def process_all_files(self):
        """Process all found files and extract the spectra at the chosen timepoints."""
        print(f"\n=== Processing data ===")

        for timepoint in ['D0', 'D8', 'last']:
            file_path = self.found_files[timepoint]
            target_second = self.time_extraction[timepoint]['second']

            print(f"\nProcessing {self.time_extraction[timepoint]['label']} (file: {file_path.name})")

            # Read data
            fft_data = self.read_jmrui_file(file_path)

            # Create ppm axis
            fft_data_resampled, ppm_axis = self.create_ppm_axis(fft_data, timepoint)
            self.ppm_axes[timepoint] = ppm_axis

            # Extract the spectrum at the chosen timepoint
            spectrum = self.extract_spectrum_at_timepoint(fft_data_resampled, target_second)

            # Store the raw spectrum
            self.extracted_spectra[timepoint] = spectrum

            # Apply selective smoothing
            smoothed_spectrum = self.apply_selective_smoothing(spectrum, ppm_axis)

            # 0-1 normalization: each line uses its own intensity range
            spectrum_min = np.min(smoothed_spectrum)
            spectrum_max = np.max(smoothed_spectrum)

            if spectrum_max > spectrum_min:
                normalized_spectrum = (smoothed_spectrum - spectrum_min) / (spectrum_max - spectrum_min)
                print(f"    0-1 normalization: {spectrum_min:.2f}-{spectrum_max:.2f} -> 0.0-1.0")
            else:
                normalized_spectrum = smoothed_spectrum
                print(f"    Skipped normalization: intensity range too small")

            self.smoothed_spectra[timepoint] = normalized_spectrum

            print(f"    Original intensity range: {np.min(spectrum):.2f} - {np.max(spectrum):.2f}")
            print(f"    Normalized range: {np.min(normalized_spectrum):.3f} - {np.max(normalized_spectrum):.3f}")

        print(f"\nData processing complete! Each line is 0-1 normalized")

    def create_2d_overlay_plot(self):
        """Create the 2D layered spectral plot - 165-190 ppm, 4:3 ratio, no Y-axis values."""
        print(f"\n=== Generating 2D layered plot ===")

        fig, ax = plt.subplots(figsize=self.fig_size, facecolor='white')

        # With 0-1 normalization, each line's dynamic range is 1
        single_range = 1.0

        # Make the 3 lines occupy 2/3 of the Y axis
        y_axis_usage = getattr(self, 'y_axis_usage', 2/3)
        total_spacing = single_range * 3 * y_axis_usage
        line_spacing = total_spacing / 2

        print(f"    Y-axis layout: 3 lines occupy {y_axis_usage*100:.0f}% of space, line spacing {line_spacing:.2f}")

        # Draw each spectrum
        legend_labels = []
        timepoints = ['D0', 'D8', 'last']

        for i, timepoint in enumerate(timepoints):
            normalized_spectrum = self.smoothed_spectra[timepoint]
            ppm_axis = self.ppm_axes[timepoint]
            config = self.time_extraction[timepoint]

            # Y-axis offset
            y_offset = i * line_spacing
            spectrum_shifted = normalized_spectrum + y_offset

            # Draw the spectrum
            ax.plot(ppm_axis, spectrum_shifted,
                   color=config['color'],
                   linewidth=3.0,
                   alpha=0.9,
                   label=config['label'])

            legend_labels.append(config['label'])

            print(f"    Drawing {config['label']}: Y offset {y_offset:.2f}")

        # Set X axis: 165-190 ppm
        ax.set_xlim(self.ppm_range_max, self.ppm_range_min)
        ax.set_xlabel('Chemical shift (ppm)', fontsize=14, fontweight='bold')

        # Set Y axis - hide tick values
        ax.set_ylabel('Signal Intensity', fontsize=14, fontweight='bold')
        ax.set_yticks([])  # Hide Y-axis ticks and values

        # Legend
        ax.legend(legend_labels, loc='center left', bbox_to_anchor=(1, 0.5),
                 fontsize=12, frameon=True, fancybox=True, shadow=True)

        # Clean background
        ax.set_facecolor('white')
        fig.patch.set_facecolor('white')

        plt.tight_layout()

        print(f"    Figure setup complete: 165-190 ppm + 4:3 ratio + no Y-axis values")

        return fig, ax

    def save_figure(self, fig, format_type='svg'):
        """Save the figure."""
        print(f"\n=== Saving figure ===")

        base_filename = f"{self.mouse_id}_multi_y_overlay"

        if format_type == 'svg':
            filename = self.output_folder / f"{base_filename}.svg"
            fig.savefig(filename, format='svg', facecolor='white', edgecolor='none', bbox_inches='tight', pad_inches=0.1)
        elif format_type == 'eps':
            filename = self.output_folder / f"{base_filename}.eps"
            fig.savefig(filename, format='eps', facecolor='white', edgecolor='none', bbox_inches='tight', pad_inches=0.1)

        print(f"Saved: {filename}")
        return filename

    def generate_plot(self):
        """Main routine: generate the complete 2D overlay plot."""
        try:
            self.find_mouse_files()
            self.process_all_files()
            fig, ax = self.create_2d_overlay_plot()
            svg_file = self.save_figure(fig, 'svg')
            eps_file = self.save_figure(fig, 'eps')
            plt.show()

            print(f"\n=== Done! ===")
            print(f"Generated the multi-Y overlay plot for {self.mouse_id}")
            print(f"Display range: {self.ppm_range_max}-{self.ppm_range_min} ppm")
            print(f"Frame ratio: 4:3")
            print(f"Point count: {self.user_points_in_dataset}")
            print(f"Output files: {svg_file.name}, {eps_file.name}")

        except Exception as e:
            print(f"\nError: {e}")
            import traceback
            traceback.print_exc()



# ==================== Run ====================
if __name__ == "__main__":
    # All settings are in the USER SETTINGS block at the top of the file.
    if not MOUSE_ID or not DATA_FOLDER:
        print("Please set MOUSE_ID, DATA_FOLDER, and OUTPUT_FOLDER in the USER SETTINGS block first!")
    else:
        plotter = MouseTimeSeriesPlot()
        plotter.setup(
            mouse_id=MOUSE_ID,
            data_folder=DATA_FOLDER,
            output_folder=OUTPUT_FOLDER
        )

        # Generate the figure
        plotter.generate_plot()

        print(f"\n=== Usage notes ===")
        print(f"Display range: {plotter.ppm_range_max}-{plotter.ppm_range_min} ppm")
        print(f"Frame ratio: 4:3")
        print(f"Y-axis: each line independently 0-1 normalized, tick values hidden")
        print(f"Layout: 3 lines occupy {plotter.y_axis_usage*100:.0f}% of the Y axis")
        print(f"Timepoint settings:")
        print(f"   - D0: second {plotter.time_extraction['D0']['second']}")
        print(f"   - D8: second {plotter.time_extraction['D8']['second']}")
        print(f"   - last: second {plotter.time_extraction['last']['second']}")