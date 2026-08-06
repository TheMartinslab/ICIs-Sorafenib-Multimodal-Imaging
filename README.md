# Multimodal Imaging Assessment of Combined ICI and Sorafenib Therapy in TNBC

This repository contains custom scripts used for image analysis, histological quantification, flow cytometry processing, spatial analysis, and figure generation for the associated manuscript.

## Software Versions

The scripts were developed using:

- Python 3.12.9
- 3D Slicer 5.8.1 (embedded Python 3.9.10)
- QuPath 0.6.0
- R 4.5.1

## Repository Structure

### 01_histology_processing

Scripts for histological image processing and quantification.

Contents include:

- CD31/SMA double-positive area quantification (QuPath Groovy)
- Batch extraction of Iba1- or CD206-positive areas (QuPath Groovy)
- Histology image registration and screenshot generation (Python)

### 02_quantitative_plotting

Scripts for quantitative figure generation.

Contents include:

- Longitudinal scatter-line plots
- Radar plot generation

### 03_cd8_pet_spatial_analysis

Scripts for spatial analysis of CD8 PET data.

Contents include:

- Voxel extraction from 3D Slicer
- Radial bin calculation

### 04_flow_cytometry

Scripts for flow cytometry processing and visualization.

Contents include:

- flowCore-based repair of acquisition time channels in FCS files with interrupted acquisitions, enabling subsequent quality-control analysis using FlowAI (R)
- Heatmap generation (Python)

### 05_fdg_pet_mtv_tlg

Scripts for FDG PET analysis.

Contents include:

- MTV and TLG calculation

### 06_hpmrs_spectral_visualization

Scripts for hyperpolarized MRS spectral visualization.

Contents include:

- 2D spectrum visualization
- 3D spectrum visualization

## Data Availability

Processed data will be deposited in a public repository upon publication.

Raw imaging, histology, and flow cytometry files are not included in this repository.

## Contact

For questions regarding the analysis workflow, please contact the corresponding author.
