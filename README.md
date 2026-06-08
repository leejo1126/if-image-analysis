# if-image-analysis

Segmentation and quantification of **fixed-cell immunofluorescence (IF)**
microscopy. Python scripts run [Cellpose](https://www.cellpose.org/) to segment
nuclei/cells from DAPI (and live SNAP/53BP1) images; MATLAB scripts take the
resulting masks and spot tables to quantify per-cell intensities, spot
densities, and condensate properties (e.g. the EP-ORCA / BRD4-condensate
project).

## Repository layout

```
python/
  ..._cellpose_dapi_Masks_for_ep_orca.py   Cellpose nuclear segmentation from
                                           DAPI, exports label masks for EP-ORCA
  ..._snap-53bp1_live_cellpose.py          Cellpose segmentation + spot/cell
                                           assignment for live SNAP-53BP1 data
matlab/
  S240710_cellposeMaskTest.m       Sanity-check Cellpose masks in MATLAB
  S241012_cellposeIntensityPlots.m Per-cell intensity plots from RegionProps CSVs
  S250710_showSpots.m              Overlay detected spots on a TIFF
  interactive_viewer.m             Scrollable 3D TIFF viewer with spot overlay
  ep-orca/                         EP-ORCA IF analysis (BRD4 condensates, DAPI)
    S250717_brd4_condensates.m
    S250721_analyzeIFImgsAllFOVS_v3.m   (latest all-FOV analysis)
    S250729_plotIFData.m
```

## Dependencies

### Python
Python 3.9+ with:

```
cellpose
numpy
scipy
scikit-image
opencv-python
tifffile
matplotlib
```

A CUDA-capable GPU is recommended (`models.CellposeModel(gpu=True, ...)`).
Install, e.g.:

```bash
pip install "cellpose[gui]" numpy scipy scikit-image opencv-python tifffile matplotlib
```

### MATLAB
- MATLAB R2023b+ with the Image Processing and Statistics toolboxes.
- [`matlab-imaging-utils`](../matlab-imaging-utils) for shared helpers
  (`loadIFDataset`, `findDensities`, `assignSpotToCell`,
  `createLabelMaskFromRegions`, `saveastiff`, …). Add its `functions/` and
  `third_party/` folders to the MATLAB path.

## Notes

- Input file paths are **hard-coded** to local data folders — edit the parameter
  block at the top of each script (`pixelSize = 0.108`, `diam_um = 15`, etc.).
- Raw images and CSV results are **not** included; this is analysis code only.

## License

MIT — see [LICENSE](LICENSE).
