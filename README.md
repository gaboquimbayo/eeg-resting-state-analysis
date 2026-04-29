# EEG Resting State Analysis - Script Organization

This folder was reorganized by objective to separate preprocessing, spectral analysis, source reconstruction, asymmetry metrics, overlap analysis, statistics, visualization, and data I/O.

## Folder map

- `00_docs/`: Legacy documentation files (`.rtf`).
- `01_preprocessing/`: EEGLAB preprocessing and epoch cleanup scripts.
- `02_frequency_analysis/`: Frequency analysis and spectral power scripts.
- `03_source_reconstruction/`: FieldTrip source modeling and aggregation scripts.
- `04_asymmetry_metrics/`: Scripts to compute asymmetry metrics.
- `05_overlap_analysis/`: Scripts for overlap/comparison between metrics.
- `06_statistics/`: Statistical comparison scripts.
- `07_visualization/`: Figure generation and plotting scripts.
- `08_data_io/`: Data loading and saving helpers.
- `*.py`: Python scripts remain at root as requested.

## Standard header added to MATLAB scripts

All `.m` scripts now include a standardized header with:

- Objective of the script category.
- Signature lines:
  - `Developed by Gabriel Quimbayo`
  - `Reviewed by Dr. Leidy Cubillos-Pinilla`
