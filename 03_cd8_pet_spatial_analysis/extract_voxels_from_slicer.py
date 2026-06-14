"""
CD8 PET Voxel Extraction (run inside 3D Slicer)
Paste and run after the tumor-mask labelmap is ready.

Functions:
  1. Auto-detect the PET volume and extract mouseID from its file name.
  2. Match against InjDose.xlsx and convert bq/ml to %ID/ml.
  3. Use SignedMaurerDistanceMap to compute each voxel's Euclidean distance to the tumor boundary.
  4. Export Excel: %ID/ml, absolute/normalized distance, and absolute/relative coords for every voxel.

Prerequisites:
  - PET volume already loaded in the scene (via DICOM import)
  - A LabelMapVolumeNode already present in the scene (your tumor mask)

Naming convention:
  PET file name must contain a K####M#_##h pattern (e.g. K0000M0_48h)
  MouseID format in Excel: K0000M0_48h
"""

import os
import re
import numpy as np
import pandas as pd
import slicer
import sitkUtils
import SimpleITK as sitk

# =============================================
# User settings (edit these each time)
# =============================================
EXCEL_PATH = r""   # Set the injection-dose Excel path, e.g. r"D:\your\path\CD8_InjDose.xlsx"
OUTPUT_DIR = r""   # Set the output folder, e.g. r"D:\your\path\VoxelData"
# =============================================

os.makedirs(OUTPUT_DIR, exist_ok=True)


# =============================================================
# 1. Node detection
# =============================================================

def extract_mouse_id(pet_name):
    """Extract the mouseID (K####M#_##h pattern) from the PET file name."""
    # Match K####M# followed by a time suffix such as _<digits>h or _D<digits>
    pattern = r"(K\d{4}M\d)_(\d{1,2}[hHdD]|[DdHh]\d{1,2})"
    match = re.search(pattern, pet_name)
    if match:
        mouse_id = f"{match.group(1)}_{match.group(2)}"
        print(f"  Extracted mouseID: {mouse_id}")
        return mouse_id
    print(f"  Warning: could not extract mouseID from '{pet_name}'")
    return None


def find_pet_node():
    """Find the PET volume in the scene."""
    all_volumes = slicer.util.getNodesByClass("vtkMRMLScalarVolumeNode")

    # Preferred: DICOM modality == PT
    for node in all_volumes:
        if node.GetAttribute("DICOM.modality") == "PT":
            print(f"  Found PET node (DICOM): {node.GetName()}")
            return node

    # Next: name contains pet/pt
    for node in all_volumes:
        name_lower = node.GetName().lower()
        if "pet" in name_lower or "pt" in name_lower:
            print(f"  Found PET node (by name): {node.GetName()}")
            return node

    # Fallback: the single non-T2/N4/mask node
    candidates = [n for n in all_volumes
                  if not any(kw in n.GetName().lower() for kw in ["t2", "n4", "mask", "bias"])]
    if len(candidates) == 1:
        print(f"  Assuming the only candidate is PET: {candidates[0].GetName()}")
        return candidates[0]

    raise RuntimeError("PET node not found; please make sure a PET volume is loaded in the scene")


def find_label_node():
    """Find the LabelMapVolumeNode in the scene."""
    labelmap_nodes = slicer.util.getNodesByClass("vtkMRMLLabelMapVolumeNode")

    if not labelmap_nodes:
        raise RuntimeError("LabelMapVolumeNode not found; please convert the segmentation to a labelmap first")

    # If there are several, prefer the one containing 'Segment' (the one you drew)
    for node in labelmap_nodes:
        name = node.GetName()
        if "Segment" in name and "label" in name:
            print(f"  Found labelmap: {node.GetName()}")
            return node

    # Otherwise take the first one
    print(f"  Found labelmap: {labelmap_nodes[0].GetName()}")
    return labelmap_nodes[0]


# =============================================================
# 2. Injection dose and unit conversion
# =============================================================

def load_injection_doses():
    """Read the injection-dose Excel."""
    print(f"  Reading: {EXCEL_PATH}")
    df = pd.read_excel(EXCEL_PATH, header=None, dtype={0: str})
    df.columns = ["MouseID", "InjectionDose_MBq"]
    print(f"  {len(df)} records")
    return df


def convert_to_idml(pet_node, injection_dose_mbq):
    """
    bq/ml -> %ID/ml, vectorized with numpy (much faster than the original triple loop).
    Returns a new ScalarVolumeNode.
    """
    print(f"  Unit conversion: {injection_dose_mbq} MBq")

    pet_sitk = sitkUtils.PullVolumeFromSlicer(pet_node)
    pet_array = sitk.GetArrayFromImage(pet_sitk).astype(np.float64)

    injection_dose_bq = injection_dose_mbq * 1e6
    idml_array = (pet_array / injection_dose_bq) * 100.0

    # Write back to a SimpleITK image
    idml_sitk = sitk.GetImageFromArray(idml_array)
    idml_sitk.CopyInformation(pet_sitk)

    # Push back to Slicer
    mouse_id = extract_mouse_id(pet_node.GetName())
    node_name = f"{mouse_id}_IDML" if mouse_id else f"{pet_node.GetName()}_IDML"
    idml_node = slicer.mrmlScene.AddNewNodeByClass("vtkMRMLScalarVolumeNode", node_name)
    sitkUtils.PushVolumeToSlicer(idml_sitk, idml_node)

    print(f"  Created %ID/ml node: {idml_node.GetName()}")
    return idml_node


# =============================================================
# 3. Core voxel extraction
# =============================================================

def extract_all_voxels(idml_node, label_node):
    """
    For every voxel inside the ROI, extract:
      - %ID/ml
      - absolute Euclidean distance to the boundary (mm)
      - normalized distance (0-1)
      - absolute coordinates (image space)
      - relative coordinates (relative to the ROI bounding box, integer, 1 voxel = 1)
    """
    print("  Extracting voxel data...")

    # Pull into SimpleITK
    pet_sitk = sitkUtils.PullVolumeFromSlicer(idml_node)
    label_sitk = sitkUtils.PullVolumeFromSlicer(label_node)

    pet_array = sitk.GetArrayFromImage(pet_sitk)
    label_array = sitk.GetArrayFromImage(label_sitk)

    # Binarize mask
    roi_binary = label_sitk > 0

    # 3D Euclidean distance transform (distance to boundary, in mm)
    print("  Computing 3D Euclidean distance transform...")
    distance_map = sitk.SignedMaurerDistanceMap(
        roi_binary,
        insideIsPositive=True,
        squaredDistance=False,
        useImageSpacing=True
    )
    distance_array = sitk.GetArrayFromImage(distance_map)

    # Image info
    spacing = roi_binary.GetSpacing()
    size = roi_binary.GetSize()
    print(f"  Image size: {size}, spacing: {spacing}")

    # Indices of all voxels inside the ROI (z, y, x order, numpy convention)
    roi_indices = np.where(sitk.GetArrayFromImage(roi_binary) > 0)
    num_voxels = len(roi_indices[0])
    print(f"  {num_voxels} voxels inside the ROI")

    # Extract values
    idml_values = pet_array[roi_indices]
    distances = distance_array[roi_indices]

    # Normalized distance
    max_dist = np.max(distances)
    print(f"  Distance range: {np.min(distances):.4f} ~ {max_dist:.4f} mm")
    normalized_distances = distances / max_dist if max_dist > 0 else distances

    # Coordinates
    abs_z, abs_y, abs_x = roi_indices[0], roi_indices[1], roi_indices[2]
    roi_min_x, roi_min_y, roi_min_z = abs_x.min(), abs_y.min(), abs_z.min()
    rel_x = abs_x - roi_min_x
    rel_y = abs_y - roi_min_y
    rel_z = abs_z - roi_min_z

    # Assemble DataFrame
    df = pd.DataFrame({
        'Abs_X': abs_x.astype(int),
        'Abs_Y': abs_y.astype(int),
        'Abs_Z': abs_z.astype(int),
        'Rel_X': rel_x.astype(int),
        'Rel_Y': rel_y.astype(int),
        'Rel_Z': rel_z.astype(int),
        'IDML': idml_values,
        'Distance_mm': distances,
        'Normalized_Distance': normalized_distances,
    })

    # Summary stats (kept in a separate sheet for a quick sanity check)
    stats = {
        'Total_Voxels': num_voxels,
        'Image_Size': f"{size[0]}x{size[1]}x{size[2]}",
        'Spacing_mm': f"{spacing[0]:.4f}x{spacing[1]:.4f}x{spacing[2]:.4f}",
        'ROI_BBox': f"X[{abs_x.min()}:{abs_x.max()}] Y[{abs_y.min()}:{abs_y.max()}] Z[{abs_z.min()}:{abs_z.max()}]",
        'Max_Distance_mm': max_dist,
        'IDML_Mean': np.mean(idml_values),
        'IDML_Std': np.std(idml_values),
        'IDML_Median': np.median(idml_values),
        'IDML_Min': np.min(idml_values),
        'IDML_Max': np.max(idml_values),
        'Distance_Mean_mm': np.mean(distances),
        'Distance_Median_mm': np.median(distances),
    }

    return df, stats


# =============================================================
# Main
# =============================================================

def main():
    print("=" * 60)
    print("CD8 PET Voxel Extraction")
    print("=" * 60)

    # 1. Find PET node
    print("\n[1/5] Finding PET node...")
    pet_node = find_pet_node()

    # 2. Extract mouseID
    print("\n[2/5] Extracting mouseID...")
    mouse_id = extract_mouse_id(pet_node.GetName())
    if not mouse_id:
        raise RuntimeError("Could not extract mouseID; please check the PET file name format")

    # 3. Match injection dose & unit conversion
    print("\n[3/5] Injection-dose matching and unit conversion...")
    dose_df = load_injection_doses()
    row = dose_df[dose_df['MouseID'] == mouse_id]
    if row.empty:
        print(f"  Available MouseIDs in Excel:")
        for mid in dose_df['MouseID']:
            print(f"    {mid}")
        raise RuntimeError(f"No match found: {mouse_id}")

    injection_dose = row['InjectionDose_MBq'].iloc[0]
    print(f"  Match found: {mouse_id} -> {injection_dose} MBq")
    idml_node = convert_to_idml(pet_node, injection_dose)

    # 4. Find labelmap
    print("\n[4/5] Finding tumor mask...")
    label_node = find_label_node()

    # 5. Extract all voxels
    print("\n[5/5] Voxel extraction and distance computation...")
    voxel_df, stats = extract_all_voxels(idml_node, label_node)

    # 6. Save
    output_file = os.path.join(OUTPUT_DIR, f"{mouse_id}_voxels.xlsx")
    print(f"\nSaving to: {output_file}")

    with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
        # Sheet 1: all voxel data (sorted by normalized distance for later center/margin splitting)
        voxel_df_sorted = voxel_df.sort_values('Normalized_Distance', ascending=False)
        voxel_df_sorted.to_excel(writer, sheet_name='All_Voxels', index=False)

        # Sheet 2: summary stats
        stats_df = pd.DataFrame([stats])
        stats_df.to_excel(writer, sheet_name='Stats', index=False)

    print(f"\n{'=' * 60}")
    print(f"Done!")
    print(f"  Mouse: {mouse_id}")
    print(f"  Voxel count: {stats['Total_Voxels']}")
    print(f"  IDML mean: {stats['IDML_Mean']:.4f}")
    print(f"  Max distance: {stats['Max_Distance_mm']:.4f} mm")
    print(f"  Output: {output_file}")
    print(f"{'=' * 60}")


if __name__ == "__main__":
    main()