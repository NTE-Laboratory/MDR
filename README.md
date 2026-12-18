# Microglia Data Refinement (MDR)

MATLAB-based pipeline for automated microglia segmentation, morphology feature extraction, and optional quality control from confocal microscopy images.

Given a DAPI image and an IBA1 image, the pipeline extracts individual microglia cells, detects each soma and process skeleton, computes 18 morphological features per cell, and validates the output masks.

## Overview

| Stage | Function | What it does |
|-------|----------|--------------|
| 1. Cell extraction | `extractMicroglia.m` | DAPI nucleus detection, IBA1 segmentation, snippet extraction and alignment, duplicate removal |
| 2. Feature extraction | `microgliaFeatureEngineering.m` (calls `processMicroglia.m`) | Soma detection, process skeleton extraction, 18 morphological measurements, overlap handling |
| 3. Quality control (optional) | `batchQualityCheckAlignedOutputs.m` (calls `qualityCheckAlignedOutputs.m`) | 10 mask-validity checks per cell, reports, optional failure images |

## Requirements

- MATLAB R2019b or newer
- Image Processing Toolbox
- Statistics and Machine Learning Toolbox
- Parallel Computing Toolbox (only needed for the `parfor` loop in `run_scriptsBatch.m`; replace with `for` to run without it)
- Input: confocal microscopy images with a DAPI channel and an IBA1 channel, saved as **separate single-channel TIFF files**
- The pixel-to-micron conversion factor (`pix2um`) for your imaging setup

## Installation

1. Clone or download this repository.
2. In MATLAB, add it to the path and subfolders:
   ```matlab
   addpath(genpath('/path/to/this/repository'));
   savepath;
   ```
3. (Optional) If you want histogram matching across images, create the reference CSVs first. See [Histogram matching](#histogram-matching-optional).

## Repository layout

```
.
├── README.md
├── run_scripts.m                 # Example: process a single image through Stages 1-2
├── run_scriptsBatch.m            # Example: organize files and process a whole folder (uses parfor)
├── run_scriptsBatch_TissueArea.m # Example: batch tissue/probe area calculation
├── histmatching_files.m          # Creates the histogram-matching reference CSVs
├── Histology_ex.zip              # Compressed folder of raw image files
└── additional_scripts/
    ├── extractMicroglia.m                  # Stage 1
    ├── microgliaFeatureEngineering.m       # Stage 2 (batch wrapper)
    ├── processMicroglia.m                  # Stage 2 (per-cell processing; contains the local
    │                                       #   functions isolateCellBody, skeletonizeProcesses,
    │                                       #   extractMeasurements)
    ├── batchQualityCheckAlignedOutputs.m   # Stage 3 (batch QC and reports)
    ├── qualityCheckAlignedOutputs.m        # Stage 3 (per-cell QC checks)
    ├── visualizeQCFailures.m               # Stage 3 (failure PNGs)
    ├── homocorOIS.m                        # Homomorphic flat-field correction
    ├── shollMasks1.m                       # Sholl ring analysis helper
    ├── readOIS.m, readOIS3.m, tiffread2.m, # Image reading and display utilities
    │   imwlevel.m, show.m, ellipse.m
    └── figure_generation/                  # Scripts used to make figures for the methods paper
        ├── calculateProbeArea.m
        ├── makeClusterImages.m
        ├── saveMasks_MicrogliaMethods.m
        └── python_postProcessing/          # rename_folders.py, training-data notebook
```

## Quick start

1. Open `run_scripts.m` (single image) or `run_scriptsBatch.m` (folder of images).
2. Update the hard-coded paths (for example `"/sample_image"`) to match your file locations.
3. Run the script.

Academic datasets often have inconsistent file names. Use MATLAB or Python (see `additional_scripts/figure_generation/python_postProcessing/rename_folders.py`) to rename files to one consistent convention before batch processing. This will save a lot of time.

### Stage 1: Extract microglia snippets

```matlab
image_directory = '/path/to/Analysis/SampleName';             % Folder for this sample
microglia_path  = fullfile(image_directory, 'sample_ch1_IBA1.tif');   % IBA1 image (full path)
dapi_path       = fullfile(image_directory, 'sample_ch0_DAPI.tif');   % DAPI image (full path)
fname           = 'SampleName';                               % Sample ID used to name outputs
pix2um          = 0.621;                                      % Microns per pixel

% Default parameters
extractMicroglia(image_directory, microglia_path, dapi_path, fname, pix2um);

% Or with custom parameters
extractMicroglia(image_directory, microglia_path, dapi_path, fname, pix2um, ...
    'iba1Thr', 0.1, ...
    'dapiThr', 0.5, ...
    'edgeMarginMicrons', 15, ...
    'maxSomaEccen', 0.95, ...
    'outputSize', 200, ...
    'optimMode', false);
```

> **Warning:** `extractMicroglia` deletes and recreates the `Microglia/` subfolder in `image_directory` every time it runs. Move or back up any earlier results first.

> **Multi-channel images:** `extractMicroglia` reads only the first channel of each file it is given. If your TIFFs contain several channels, split them first. `run_scripts.m` and `run_scriptsBatch.m` show how.

### Stage 2: Process cells and extract features

```matlab
% Default parameters
microgliaFeatureEngineering(image_directory, pix2um);

% Or with custom parameters (passed through to processMicroglia)
microgliaFeatureEngineering(image_directory, pix2um, ...
    'minSomaAreaMicrons', 20, ...
    'processThr', 0.4, ...
    'phagoSomaCirc', 0.5, ...
    'optimMode', false);
```

### Stage 3: Quality control (optional)

```matlab
analysisDir = '/path/to/Analysis';   % Folder containing one subfolder per sample
[reportTable, summaryStats] = batchQualityCheckAlignedOutputs(analysisDir, ...
    'outputDir', analysisDir, ...
    'visualizeFailures', true);

disp(summaryStats);
```

`batchQualityCheckAlignedOutputs` looks for `<analysisDir>/<SampleName>/Microglia/*_alignedOutputAll.tif`, so each sample must be a direct subfolder of `analysisDir`.

## Input data and file naming

- **Images:** one single-channel TIFF for DAPI and one for IBA1 per field of view. 8-bit or 16-bit grayscale is recommended.
- **Pixel size:** typical value is 0.621 µm/pixel (20x, 1024x1024).
- **Batch naming convention** (required by `run_scriptsBatch.m`): file names must contain `_ch#_` or `_C00#_`, with everything before it treated as the sample ID. The DAPI file must end in `_DAPI.tif` and the IBA1 file must contain `_IBA1.tif`. For example:
  ```
  SampleA_ch0_DAPI.tif
  SampleA_ch1_IBA1.tif
  ```
  The script creates one subfolder per sample ID and copies the matching files into it.

## Histogram matching (optional)

Histogram matching makes intensity distributions comparable across images. To use it:

1. Pick a representative reference image.
2. Edit the paths in `histmatching_files.m` and run it. It writes four CSVs:
   `histmatchIBA1_raw.csv`, `histmatchIBA1_flattened.csv`, `histmatchDAPI_raw.csv`, `histmatchDAPI_flattened.csv`.
3. Pass `'useHistMatch', true, 'histMatchDir', '/folder/with/the/csvs'` to `extractMicroglia`.

The flattening value in `histmatching_files.m` (16) should match `flatNum` in `extractMicroglia`.

## Function reference

### `extractMicroglia`

Detects nuclei in the DAPI channel and extracts snippets centered on each nucleus, with IBA1-based cell segmentation. Cells are aligned to their centroid, and duplicate detections (IoU > 0.90) are removed.

```matlab
extractMicroglia(image_directory, microglia_path, dapi_path, fname, pix2um, varargin)
```

| Argument | Description |
|----------|-------------|
| `image_directory` | Sample folder. The `Microglia/` output folder is created here. |
| `microglia_path` | Full path to the IBA1 image |
| `dapi_path` | Full path to the DAPI image |
| `fname` | Sample ID used to name outputs |
| `pix2um` | Microns per pixel |

**Optional parameters (name-value):**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `iba1Thr` | 0.1 | IBA1 adaptive threshold sensitivity |
| `minIba1Obj` | 2.5 | IBA1 minimum object size (µm²) for potential cell parts |
| `iba1SomaThr` | 0.13 | IBA1 intensity threshold for somas |
| `dapiThr` | 0.5 | DAPI adaptive threshold sensitivity |
| `minDapiObj` | 3 | DAPI minimum object size (µm²) for potential cell soma parts |
| `useHistMatch` | false | Apply histogram matching |
| `histMatchDir` | `''` | Folder containing the histogram-matching CSVs |
| `flatNum` | 16 | Flattening parameter passed to `homocorOIS` (lower is more aggressive) |
| `edgeMarginMicrons` | 15 | Minimum distance (µm) of a cell centroid from the image border |
| `minSomaObj` | 5 | Minimum segmented soma size (µm²) to qualify as a cell |
| `maxSomaEccen` | 1 | Maximum soma eccentricity |
| `outputSize` | 200 | Output snippet size (pixels) |
| `optimMode` | false | Show figures and pause so parameters can be tuned |

**Outputs** (in `<image_directory>/Microglia/`), per cell, named `<fname>_microgliaID<k>_Loc<x>_<y>`:

- `*_im.tif` - intensity snippet
- `*_alignedIm.tif` - intensity snippet, aligned
- `*_mask.tif` - binary mask of the cell
- `*_alignedMask.tif` - binary mask, aligned

Diagnostic images are also saved in `Microglia/`: `<fname>_nucleus_overIBA1.tif`, `<fname>_nucleus_overIBA1SomaMask.tif`, and `<fname>_soma_microglia_nucleiMasks.tif`.

### `microgliaFeatureEngineering`

Processes every `*_alignedMask.tif` in `<image_directory>/Microglia/`, calls `processMicroglia` for each cell, detects cells whose masks overlap in the full image and re-processes them, and writes the feature table.

```matlab
microgliaFeatureEngineering(image_directory, pix2um, varargin)
```

Extra name-value parameters are passed to `processMicroglia`:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `minSomaAreaMicrons` | 15 | Minimum soma area (µm²) for a cell to be considered valid |
| `gaussianSigmasMicrons` | [1.5 50] | Sigmas (µm) for smoothing noise and estimating background |
| `edgeMarginMicrons` | 15 | Minimum distance (µm) of the centroid from the snippet border |
| `brightCoreThr` | 0.2 | Normalized intensity threshold for a pixel to count as a soma-candidate core |
| `brightNeighborhoodThr` | 0.2 | Threshold on locally averaged intensity for soma candidates |
| `maxValidSomaArea` | 100 | Soma area (µm²) above which the soma mask is refined |
| `phagoSomaArea` | 95 | Soma area (µm²) that marks a large, phagocytic cell, triggering process-mask refinement |
| `processThr` | 0.4 | Process adaptive threshold sensitivity |
| `phagoSomaCirc` | 0.6 | Maximum soma circularity for a cell to be treated as amoeboid |
| `phagoMaxProcessLength` | 20 | Maximum branch length (µm) for large, phagocytic cells |
| `minTotalProcessArea` | 10 | Minimum total process area (µm²) required to compute branch statistics |
| `optimMode` | false | Show figures and pause so parameters can be tuned |
| `rerun` | false | Used internally to re-process cells with overlapping processes. Do not set manually. |

**Outputs:**

- `<image_directory>/microgliaFeatures.csv` - one row per cell (4 ID/location columns + 18 features)
- `<image_directory>/microgliaFeatures_final.mat` - full data structure (`mData`)
- `Microglia/*_alignedOutputAll.tif` - 3-channel mask image per cell

### `processMicroglia`

Called by `microgliaFeatureEngineering`. Detects the soma with multi-scale Difference/Laplacian-of-Gaussian filters, segments the cell body and processes, and extracts the process skeleton and measurements.

```matlab
[measurements, skeletonMask, somaMask, cellBodyMask, validationPass] = processMicroglia(im, mask, pix2um, varargin)
```

| Argument | Type | Description |
|----------|------|-------------|
| `im` | image | 200×200 aligned intensity image |
| `mask` | logical | 200×200 aligned binary cell mask |
| `pix2um` | double | Microns per pixel |

Returns the measurement struct, the three masks, and `validationPass` (true when the soma passes the `minSomaAreaMicrons` check and the other internal validations).

### `batchQualityCheckAlignedOutputs`

Scans every sample subfolder of the analysis directory, runs `qualityCheckAlignedOutputs` on each `*_alignedOutputAll.tif`, and writes reports.

```matlab
[reportTable, summaryStats] = batchQualityCheckAlignedOutputs(analysisDirectory, varargin)
```

| Parameter | Default | Description |
|-----------|---------|-------------|
| `outputDir` | `analysisDirectory` | Where reports are saved |
| `visualizeFailures` | false | Save a PNG for each failing cell |

**Returns:**

- `reportTable` - one row per cell: sample, filename, the 10 pass/fail columns plus `pass_overall`, pixel counts, centroid position, and failure reasons
- `summaryStats` - overall pass rate, per-check pass rates, most common failures

**Report files** (timestamped):

- `QualityCheck_Report_[timestamp].csv`
- `QualityCheck_Summary_[timestamp].txt`
- `QualityCheck_FailingCells_[timestamp].txt`
- Optional: `*_QC_FAIL_*.png`

**The 10 checks** (`qualityCheckAlignedOutputs.m`):

1. All 3 channels load and are 200×200
2. `somaMask` is not empty
3. `cellBodyMask` is not empty
4. `skeletonMask` is empty or connected (*currently not enforced: the failure condition is commented out in the code, so a fragmented skeleton still passes*)
5. `skeletonMask` touches `somaMask` (if a skeleton exists)
6. `somaMask` is a single connected component
7. `cellBodyMask` is a single connected component
8. `skeletonMask` lies within `cellBodyMask`
9. `somaMask` lies within `cellBodyMask`
10. `somaMask` centroid lies within pixels 50-150 in both x and y (the central 25%-75% of the 200×200 snippet)

## Output structure

```
/Analysis/SampleName/
├── SampleName_ch0_DAPI.tif                                   (input)
├── SampleName_ch1_IBA1.tif                                   (input)
├── Microglia/
│   ├── SampleName_microgliaID1_Loc100_100_im.tif
│   ├── SampleName_microgliaID1_Loc100_100_alignedIm.tif
│   ├── SampleName_microgliaID1_Loc100_100_mask.tif
│   ├── SampleName_microgliaID1_Loc100_100_alignedMask.tif
│   ├── SampleName_microgliaID1_Loc100_100_alignedOutputAll.tif   (3-channel)
│   ├── ... (repeated for each detected cell)
│   ├── SampleName_nucleus_overIBA1.tif                       (diagnostic)
│   ├── SampleName_nucleus_overIBA1SomaMask.tif               (diagnostic)
│   └── SampleName_soma_microglia_nucleiMasks.tif             (diagnostic)
├── microgliaFeatures.csv                                     (main output table)
└── microgliaFeatures_final.mat
```

**`*_alignedOutputAll.tif` channels:**

1. `skeletonMask` - process skeleton (binary)
2. `somaMask` - detected soma (binary)
3. `cellBodyMask` - full cell body boundary (binary)

## Features (`microgliaFeatures.csv`)

**ID and location (4 columns)**

| Column | Description |
|--------|-------------|
| `CellID` | Unique cell index within the sample |
| `MicrogliaID` | Microglia number assigned during extraction |
| `X`, `Y` | Cell location in the full image (pixels) |

**Morphological features (18 columns)**

| # | Column | Group | Description |
|---|--------|-------|-------------|
| 1 | `SomaArea` | Soma | Soma area (µm²) |
| 2 | `SomaCircularity` | Soma | Soma circularity (0-1, circle = 1) |
| 3 | `CellArea` | Cell body | Total cell area including processes (µm²) |
| 4 | `ConvexArea` | Cell body | Area of the convex hull of the cell (µm²) |
| 5 | `Eccentricity` | Cell body | Cell elongation (0-1, circle = 0) |
| 6 | `MajorAxisLength` | Cell body | Major axis length (µm) |
| 7 | `MinorAxisLength` | Cell body | Minor axis length (µm) |
| 8 | `AspectRatio` | Cell body | `MajorAxisLength / MinorAxisLength` |
| 9 | `CellCircularity` | Cell body | Cell circularity (0-1, circle = 1) |
| 10 | `AverageBranchDist` | Processes | Mean number of process intersections per Sholl ring |
| 11 | `maxBranchDist` | Processes | Sholl ring distance (µm) with the most intersections |
| 12 | `SeparateProcesses` | Processes | Number of distinct primary processes |
| 13 | `AllProcessLength` | Processes | Total skeleton length (µm) |
| 14 | `AverageBranchPerProcess` | Processes | Mean branch points per process |
| 15 | `TotalBranches` | Processes | Total number of branch points |
| 16 | `AverageProcessLength` | Processes | Mean length per process (µm) |
| 17 | `AverageDistalLength` | Processes | Mean length of terminal branches (µm) |
| 18 | `ProcessAngleVariance` | Processes | Spread of process angles (standard deviation of mean process angles), a measure of directional preference |


## Validation

1. **Extraction** (`extractMicroglia`)
   - Cells closer than `edgeMarginMicrons` (default 15 µm) to the image border are excluded
   - Soma eccentricity filtered by `maxSomaEccen`
   - Duplicate removal: IoU > 0.90
2. **Processing** (`microgliaFeatureEngineering` / `processMicroglia`)
   - Soma area must exceed `minSomaAreaMicrons` (default 15 µm²)
   - Cells with overlapping processes are detected and re-processed
   - Cells that fail validation are skipped
3. **Quality control** (`batchQualityCheckAlignedOutputs`)
   - The 10 checks listed above, with a CSV report for downstream filtering

## Troubleshooting

**Very few cells detected**
- Check DAPI image clarity and nucleus contrast.
- Adjust `dapiThr` in `extractMicroglia` (try 0.3-0.7), or lower `minDapiObj`.

**Soma detection failures**
- Check IBA1 channel quality and intensity.
- Adjust `iba1SomaThr` (default 0.13) in `extractMicroglia`, or `brightCoreThr` / `brightNeighborhoodThr` in `microgliaFeatureEngineering`.
- Set `'optimMode', true` to step through the intermediate figures.

**Processes extending beyond the cell boundary**
- Check the QC report column `pass_skeleton_in_cellbody`.
- Review the `optimMode` figures. This may indicate over-segmentation, so try raising `processThr`.

**Many cells failing quality checks**
- Read `QualityCheck_FailingCells_[timestamp].txt` for common failure patterns.
- Re-run QC with `'visualizeFailures', true` and inspect the PNGs.

**Uneven brightness across an image (for example near an injury site)**
- Lower (even integer) `flatNum` for more aggressive flattening, and consider histogram matching.

## License and citation
If you use MDR in your work, please cite:

Sharada L. Narayanan*, Anne K. Gormaley*, Collin Preszler, Alberto L. Vazquez, X. Tracy Cui. Microglia Data Refinement (MDR): An automated MATLAB pipeline for high dimensional microglia morphological analysis. Manuscript in preparation / submitted December 2026.

A formal citation and DOI will be added upon preprint release.
