"""
FDG PET MTV/TLG analysis script (3D Slicer Python Console)
Functions:
  1. Read PET (Bq/ml), match injection dose and body weight.
  2. Convert the whole volume to %ID/ml and compute SUV.
  3. Read the labelmap ROI, compute MTV and TLG (30% & 40% of max threshold).
  4. Export xlsx: Sheet1 = summary, Sheet2 = XYZ coords + %ID/ml + SUV for every ROI voxel.
"""

import os
import re
import numpy as np
import pandas as pd
import slicer
import vtk
import time

# ============================================================
# ==================== User config ===========================
# ============================================================

# Input: injection dose + body weight table
EXCEL_INPUT = r""   # Set the input Excel path, e.g. r"D:\your\path\InjDose.xlsx"

# Output folder
OUTPUT_DIR = r""    # Set the output folder, e.g. r"D:\your\path\MTV_TLG"

# MTV thresholds (percentage of max); multiple allowed
MTV_THRESHOLD_LIST = [0.30, 0.40]  # 30% and 40%

# ============================================================
# ==================== Nothing below needs editing ===========
# ============================================================

def load_injection_data(excel_path):
    """Read the excel; return a DataFrame with columns: MouseID, InjDose_bq, Weight."""
    df = pd.read_excel(excel_path, header=0, dtype={"MouseID": str})
    print(f"Read injection-dose table, {len(df)} records")
    return df


def extract_mouse_id(pet_name):
    """
    Extract the MouseID from the PET node name.
    Pattern A: K####M#(#)_D#(#) - 'D' case and position are flexible
    Pattern B: [CST]#(#)_D#(#)  - same as above
    Returns a normalized MouseID, e.g. K####M##_D## or [CST]##_D##
    """
    pet_name_str = str(pet_name)

    # Pattern A: starts with K
    match_a = re.search(r"(K\d{4}M\d{1,2})", pet_name_str, re.IGNORECASE)
    if match_a:
        base = match_a.group(1).upper()
        # Keep the rest as-is, just make sure K is uppercase
        base = "K" + base[1:]
        # Extract day number: matches _D##, _##D, _d##, _##d, etc.
        day_match = re.search(r"[_-]([Dd]?\d{1,2}[Dd]?)", pet_name_str[match_a.end():])
        if not day_match:
            day_match = re.search(r"[_-]([Dd]?\d{1,2}[Dd]?)", pet_name_str)
        if day_match:
            day_part = day_match.group(1)
            day_number = ''.join(filter(str.isdigit, day_part))
            mouse_id = f"{base}_D{day_number}"
            return mouse_id

    # Pattern B: starts with C/S/T
    match_b = re.search(r"([CSTcst]\d{1,2})", pet_name_str)
    if match_b:
        base = match_b.group(1).upper()
        # Extract day number
        day_match = re.search(r"[_-]([Dd]?\d{1,2}[Dd]?)", pet_name_str[match_b.end():])
        if not day_match:
            day_match = re.search(r"[_-]([Dd]?\d{1,2}[Dd]?)", pet_name_str)
        if day_match:
            day_part = day_match.group(1)
            day_number = ''.join(filter(str.isdigit, day_part))
            mouse_id = f"{base}_D{day_number}"
            return mouse_id

    return None


def match_mouse_id(extracted_id, df):
    """
    Match the MouseID against the DataFrame.
    extracted_id is normalized to the X_D## format.
    MouseID in the xlsx is also in a standard format, e.g. K0000M0_D0
    """
    if extracted_id is None:
        return None, None, None

    for idx, row in df.iterrows():
        excel_id = str(row["MouseID"]).strip()
        # Normalize the excel ID for comparison
        excel_base = re.search(r"(K\d+M\d+|[CST]\d+)", excel_id, re.IGNORECASE)
        excel_day = re.search(r"[_-][Dd]?(\d+)[Dd]?", excel_id)
        ext_base = re.search(r"(K\d+M\d+|[CST]\d+)", extracted_id, re.IGNORECASE)
        ext_day = re.search(r"[_-][Dd]?(\d+)[Dd]?", extracted_id)

        if excel_base and ext_base and excel_day and ext_day:
            if (excel_base.group(1).upper() == ext_base.group(1).upper() and
                    excel_day.group(1) == ext_day.group(1)):
                return excel_id, row["InjDose_bq"], row["Weight"]

    return None, None, None


def get_pet_node():
    """Get the PET-modality node."""
    for node in slicer.util.getNodesByClass("vtkMRMLScalarVolumeNode"):
        if node.GetAttribute("DICOM.modality") == "PT":
            print(f"Found PET node: {node.GetName()}")
            return node
    # fallback: search by name
    for node in slicer.util.getNodesByClass("vtkMRMLScalarVolumeNode"):
        if "pet" in node.GetName().lower() or "pt" in node.GetName().lower():
            print(f"Found PET node by name: {node.GetName()}")
            return node
    print("PET node not found!")
    return None


def get_label_node():
    """Get the single labelmap node."""
    labels = slicer.util.getNodesByClass("vtkMRMLLabelMapVolumeNode")
    if len(labels) == 0:
        print("Labelmap not found! Please draw the ROI first.")
        return None
    if len(labels) > 1:
        print(f"Found {len(labels)} labelmaps, using the first: {labels[0].GetName()}")
    else:
        print(f"Found labelmap: {labels[0].GetName()}")
    return labels[0]


def convert_to_idml_volume(pet_node, dose_bq):
    """
    Convert PET (Bq/ml) to %ID/ml and create a new volume node.
    %ID/ml = (Bq_value / dose_bq) * 100
    """
    print("Converting PET to %ID/ml...")
    pet_array = slicer.util.arrayFromVolume(pet_node)  # shape: (Z, Y, X)
    idml_array = (pet_array.astype(np.float64) / dose_bq) * 100.0

    # Create a new node
    idml_node = slicer.mrmlScene.AddNewNodeByClass("vtkMRMLScalarVolumeNode")
    idml_node.SetName(pet_node.GetName() + "_IDML")
    idml_node.CopyOrientation(pet_node)

    # Write data
    slicer.util.updateVolumeFromArray(idml_node, idml_array.astype(np.float32))

    # Copy spatial information
    ijkToRAS = vtk.vtkMatrix4x4()
    pet_node.GetIJKToRASMatrix(ijkToRAS)
    idml_node.SetIJKToRASMatrix(ijkToRAS)

    # Set PET modality and display
    idml_node.SetAttribute('DICOM.modality', 'PT')
    original_display = pet_node.GetDisplayNode()
    if original_display:
        display_class = original_display.GetClassName()
        new_display = slicer.mrmlScene.AddNewNodeByClass(display_class)
        if original_display.GetColorNodeID():
            new_display.SetAndObserveColorNodeID(original_display.GetColorNodeID())
        new_display.AutoWindowLevelOn()
        idml_node.SetAndObserveDisplayNodeID(new_display.GetID())

    print(f"%ID/ml node created: {idml_node.GetName()}")
    return idml_node, idml_array


def compute_mtv_tlg(idml_array, suv_array, label_array, voxel_volume_ml, threshold_list):
    """
    Compute MTV and TLG inside the ROI, supporting multiple thresholds.
    Returns the list of summary rows and the voxel-level data list.
    """
    # ROI mask
    roi_mask = label_array > 0
    roi_idml = idml_array[roi_mask]
    roi_suv = suv_array[roi_mask]

    if roi_idml.size == 0:
        print("No voxels inside the ROI!")
        return None, None

    # Basic statistics (threshold-independent, computed once)
    max_idml = np.max(roi_idml)
    max_suv = np.max(roi_suv)
    mean_idml = np.mean(roi_idml)
    mean_suv = np.mean(roi_suv)

    # Summary rows: common info first
    summary_rows = [
        ["ROI_total_voxels", int(np.sum(roi_mask))],
        ["Voxel_volume_ml", round(float(voxel_volume_ml), 8)],
        ["ROI_mean_%ID/ml", round(float(mean_idml), 6)],
        ["ROI_max_%ID/ml", round(float(max_idml), 6)],
        ["ROI_mean_SUV", round(float(mean_suv), 6)],
        ["ROI_max_SUV", round(float(max_suv), 6)],
    ]

    # Compute MTV/TLG for each threshold
    for threshold_pct in threshold_list:
        tag = f"{int(threshold_pct * 100)}%"
        threshold_idml = max_idml * threshold_pct
        threshold_suv = max_suv * threshold_pct

        above_mask_roi = roi_idml >= threshold_idml
        n_above = int(np.sum(above_mask_roi))
        mtv = n_above * voxel_volume_ml
        tlg_idml = np.sum(roi_idml[above_mask_roi]) * voxel_volume_ml
        tlg_suv = np.sum(roi_suv[above_mask_roi]) * voxel_volume_ml
        mean_above_idml = float(np.mean(roi_idml[above_mask_roi])) if n_above > 0 else 0
        mean_above_suv = float(np.mean(roi_suv[above_mask_roi])) if n_above > 0 else 0

        summary_rows.append(["", ""])  # blank separator row
        summary_rows.append([f"--- Threshold {tag} ---", ""])
        summary_rows.append([f"Threshold_%ID/ml ({tag})", round(float(threshold_idml), 6)])
        summary_rows.append([f"Threshold_SUV ({tag})", round(float(threshold_suv), 6)])
        summary_rows.append([f"Above_threshold_voxels ({tag})", n_above])
        summary_rows.append([f"MTV_ml ({tag})", round(float(mtv), 6)])
        summary_rows.append([f"TLG_%ID ({tag})", round(float(tlg_idml), 6)])
        summary_rows.append([f"TLG_SUV ({tag})", round(float(tlg_suv), 6)])
        summary_rows.append([f"Above_threshold_mean_%ID/ml ({tag})", round(float(mean_above_idml), 6)])
        summary_rows.append([f"Above_threshold_mean_SUV ({tag})", round(float(mean_above_suv), 6)])

    # Voxel-level data: X, Y, Z, %ID/ml, SUV for every ROI voxel
    voxel_coords = np.argwhere(label_array > 0)  # shape (N, 3), column order is (Z, Y, X) in numpy
    voxel_data = []
    for i in range(voxel_coords.shape[0]):
        z, y, x = voxel_coords[i]
        voxel_data.append({
            "X": int(x),
            "Y": int(y),
            "Z": int(z),
            "%ID/ml": float(idml_array[z, y, x]),
            "SUV": float(suv_array[z, y, x]),
        })

    return summary_rows, voxel_data


def save_results(output_dir, mouse_id, mouse_id_excel, dose_bq, weight_g, summary_rows, voxel_data):
    """Save the results to xlsx with two sheets."""
    os.makedirs(output_dir, exist_ok=True)
    filename = f"{mouse_id_excel}_MTV_TLG.xlsx"
    filepath = os.path.join(output_dir, filename)

    # Sheet 1: summary - prepend basic info
    all_rows = [
        ["MouseID", mouse_id_excel],
        ["InjDose_Bq", dose_bq],
        ["Weight_g", weight_g],
        ["", ""],
    ] + summary_rows

    df_summary = pd.DataFrame(all_rows, columns=["Parameter", "Value"])

    # Sheet 2: voxel data
    df_voxels = pd.DataFrame(voxel_data)

    with pd.ExcelWriter(filepath, engine="openpyxl") as writer:
        df_summary.to_excel(writer, sheet_name="Summary", index=False)
        df_voxels.to_excel(writer, sheet_name="Voxel_Data", index=False)

    print(f"Results saved: {filepath}")
    return filepath


# ============================================================
# ======================== Main ==============================
# ============================================================

def main():
    start_time = time.time()
    print("\n===== FDG PET MTV/TLG analysis started =====\n")

    # 1. Read injection-dose table
    df = load_injection_data(EXCEL_INPUT)

    # 2. Get PET node
    pet_node = get_pet_node()
    if not pet_node:
        return

    pet_name = pet_node.GetName()
    print(f"PET node name: {pet_name}")

    # 3. Extract MouseID and match
    extracted_id = extract_mouse_id(pet_name)
    print(f"MouseID extracted from PET name: {extracted_id}")

    mouse_id_excel, dose_bq, weight_g = match_mouse_id(extracted_id, df)
    if mouse_id_excel is None:
        print(f"Match failed! Could not find the MouseID in the table.")
        print(f"PET name: {pet_name}")
        print(f"Extracted ID: {extracted_id}")
        print(f"MouseID list in the table:")
        for mid in df["MouseID"]:
            print(f"  {mid}")
        return

    print(f"Match found: {mouse_id_excel}, Dose={dose_bq} Bq, Weight={weight_g} g")

    # 4. Get labelmap
    label_node = get_label_node()
    if not label_node:
        return

    # 5. Convert to %ID/ml
    idml_node, idml_array = convert_to_idml_volume(pet_node, dose_bq)

    # 6. Compute SUV array
    # SUV = Bq/ml / (InjDose_Bq / Weight_g)
    pet_array = slicer.util.arrayFromVolume(pet_node).astype(np.float64)
    suv_array = pet_array / (dose_bq / weight_g)

    # 7. Get label array
    label_array = slicer.util.arrayFromVolume(label_node)

    # Check shape match
    if idml_array.shape != label_array.shape:
        print(f"Shape mismatch! PET: {idml_array.shape}, Label: {label_array.shape}")
        print("Please make sure the labelmap and PET have the same dimensions.")
        return

    # 8. Compute voxel volume (mm^3 -> ml)
    spacing = pet_node.GetSpacing()  # (x, y, z) in mm
    voxel_volume_mm3 = spacing[0] * spacing[1] * spacing[2]
    voxel_volume_ml = voxel_volume_mm3 / 1000.0  # 1 ml = 1000 mm^3
    print(f"Voxel size: {spacing[0]:.3f} x {spacing[1]:.3f} x {spacing[2]:.3f} mm")
    print(f"Voxel volume: {voxel_volume_mm3:.4f} mm^3 = {voxel_volume_ml:.7f} ml")

    # 9. Compute MTV and TLG (both 30% and 40%)
    summary_rows, voxel_data = compute_mtv_tlg(
        idml_array, suv_array, label_array, voxel_volume_ml, MTV_THRESHOLD_LIST
    )

    if summary_rows is None:
        return

    # Print summary
    print("\n----- Analysis summary -----")
    for row in summary_rows:
        if row[0] and row[1] != "":
            print(f"  {row[0]}: {row[1]}")

    # 10. Save
    filepath = save_results(OUTPUT_DIR, extracted_id, mouse_id_excel, dose_bq, weight_g, summary_rows, voxel_data)

    # 11. Display the %ID/ml volume
    selectionNode = slicer.app.applicationLogic().GetSelectionNode()
    selectionNode.SetActiveVolumeID(idml_node.GetID())
    slicer.app.applicationLogic().PropagateVolumeSelection(0)

    elapsed = time.time() - start_time
    print(f"\nAnalysis complete! Elapsed: {elapsed:.2f} s")
    print("===== FDG PET MTV/TLG analysis finished =====\n")


# Run
if not EXCEL_INPUT or not OUTPUT_DIR:
    print("Please set EXCEL_INPUT and OUTPUT_DIR first!")
    print("Find these lines and modify:")
    print('EXCEL_INPUT = r"your_input_excel_path"')
    print('OUTPUT_DIR = r"your_output_folder_path"')
else:
    main()