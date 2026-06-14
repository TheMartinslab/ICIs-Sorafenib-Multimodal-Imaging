"""
CD8 PET voxel summary script (runs locally, no Slicer needed).
Iterates over all voxel-extraction output xlsx files in a folder and builds a summary.

Output:
  - Summary.xlsx, containing the following sheets:
    1. Mouse_Info: basic per-mouse info (sanity check)
    2. Radial_Profile: per-mouse mean/std/voxel count for 10 bins (equal-width)
    3. Center_Margin: per-mouse center/margin mean IDML and ratio
"""

import os
import glob
import numpy as np
import pandas as pd

# =============================================
# User settings
# =============================================
INPUT_DIR = r""   # Set the input folder, e.g. r"D:\your\path\VoxelData"
OUTPUT_FILE = os.path.join(INPUT_DIR, "Summary.xlsx") if INPUT_DIR else ""
N_BINS = 10
# =============================================


def process_one_mouse(filepath):
    """Process a single xlsx; return basic info, radial profile, center/margin."""
    filename = os.path.basename(filepath)
    mouse_id = filename.replace("_voxels.xlsx", "")

    df = pd.read_excel(filepath, sheet_name='All_Voxels')

    # --- Basic info ---
    spacing_info = None
    try:
        stats_df = pd.read_excel(filepath, sheet_name='Stats')
        spacing_info = stats_df['Spacing_mm'].iloc[0] if 'Spacing_mm' in stats_df.columns else None
    except Exception:
        pass

    n_voxels = len(df)
    max_dist = df['Distance_mm'].max()
    mean_idml = df['IDML'].mean()
    std_idml = df['IDML'].std()
    median_idml = df['IDML'].median()

    mouse_info = {
        'Mouse_ID': mouse_id,
        'N_Voxels': n_voxels,
        'Max_Distance_mm': round(max_dist, 4),
        'Mean_IDML': round(mean_idml, 6),
        'Std_IDML': round(std_idml, 6),
        'Median_IDML': round(median_idml, 6),
        'Spacing_mm': spacing_info,
    }

    # --- Radial Profile (10 bins, equal-width) ---
    # bin 1: 0-0.1 (margin), bin 10: 0.9-1.0 (center)
    bin_edges = np.linspace(0, 1, N_BINS + 1)
    bin_labels = np.digitize(df['Normalized_Distance'], bin_edges, right=False)
    # digitize is 1-indexed; a distance of exactly 1.0 becomes N_BINS+1, so clip it into the last bin
    bin_labels = np.clip(bin_labels, 1, N_BINS)

    radial_rows = []
    for b in range(1, N_BINS + 1):
        mask = bin_labels == b
        bin_low = bin_edges[b - 1]
        bin_high = bin_edges[b]
        count = mask.sum()

        if count > 0:
            bin_mean = df.loc[mask, 'IDML'].mean()
            bin_std = df.loc[mask, 'IDML'].std()
            bin_median = df.loc[mask, 'IDML'].median()
        else:
            bin_mean = np.nan
            bin_std = np.nan
            bin_median = np.nan

        radial_rows.append({
            'Mouse_ID': mouse_id,
            'Bin': b,
            'Bin_Range': f"{bin_low:.1f}-{bin_high:.1f}",
            'N_Voxels': count,
            'Mean_IDML': round(bin_mean, 6) if not np.isnan(bin_mean) else np.nan,
            'Std_IDML': round(bin_std, 6) if not np.isnan(bin_std) else np.nan,
            'Median_IDML': round(bin_median, 6) if not np.isnan(bin_median) else np.nan,
        })

    # --- Center / Margin ---
    # Split by the median of Normalized_Distance: >= median is center, < median is margin
    dist_median = df['Normalized_Distance'].median()
    center_mask = df['Normalized_Distance'] >= dist_median
    margin_mask = ~center_mask

    center_mean = df.loc[center_mask, 'IDML'].mean()
    margin_mean = df.loc[margin_mask, 'IDML'].mean()
    cm_ratio = center_mean / margin_mean if margin_mean != 0 else np.nan

    center_margin = {
        'Mouse_ID': mouse_id,
        'Distance_Median': round(dist_median, 4),
        'Center_N_Voxels': center_mask.sum(),
        'Margin_N_Voxels': margin_mask.sum(),
        'Center_Mean_IDML': round(center_mean, 6),
        'Margin_Mean_IDML': round(margin_mean, 6),
        'Center_Margin_Ratio': round(cm_ratio, 4),
    }

    return mouse_info, radial_rows, center_margin


def main():
    print(f"Scanning folder: {INPUT_DIR}")
    files = sorted(glob.glob(os.path.join(INPUT_DIR, "*_voxels.xlsx")))

    if not files:
        print("No *_voxels.xlsx files found")
        return

    print(f"Found {len(files)} files\n")

    all_mouse_info = []
    all_radial = []
    all_cm = []

    for f in files:
        fname = os.path.basename(f)
        print(f"Processing: {fname}")
        try:
            info, radial, cm = process_one_mouse(f)
            all_mouse_info.append(info)
            all_radial.extend(radial)
            all_cm.append(cm)
        except Exception as e:
            print(f"  Error: {e}")
            continue

    # Assemble DataFrames
    info_df = pd.DataFrame(all_mouse_info)
    radial_df = pd.DataFrame(all_radial)
    cm_df = pd.DataFrame(all_cm)

    # Save
    print(f"\nSaving summary: {OUTPUT_FILE}")
    with pd.ExcelWriter(OUTPUT_FILE, engine='openpyxl') as writer:
        info_df.to_excel(writer, sheet_name='Mouse_Info', index=False)
        radial_df.to_excel(writer, sheet_name='Radial_Profile', index=False)
        cm_df.to_excel(writer, sheet_name='Center_Margin', index=False)

    # Print preview
    print(f"\n{'=' * 60}")
    print("Mouse Info:")
    print(info_df.to_string(index=False))
    print(f"\nCenter/Margin Ratio:")
    print(cm_df[['Mouse_ID', 'Center_Mean_IDML', 'Margin_Mean_IDML', 'Center_Margin_Ratio']].to_string(index=False))
    print(f"\nRadial Profile (voxel count per bin per mouse):")
    pivot = radial_df.pivot(index='Mouse_ID', columns='Bin', values='N_Voxels')
    print(pivot.to_string())
    print(f"\n{'=' * 60}")
    print("Done!")


if __name__ == "__main__":
    if not INPUT_DIR:
        print("Please set INPUT_DIR first!")
        print("Find this line and modify:")
        print('INPUT_DIR = r"your_input_folder_path"')
    else:
        main()