# dce-motion-correction

Corrects patient movement in DCE-MRI series. We use it for head and neck cancer and prostate cancer.

Lars Svensen, Oslo University Hospital and University of Oslo, Norway.

## What it does

A DCE series is many 3D images (frames) taken over a few minutes. If the patient moves, the frames no longer line up, and the contrast curves mix different tissues.

This code lines the frames up again:

- All frames are aligned together at once. No frame is picked as the reference: each frame is moved to the average position.
- Each frame gets one rigid movement (shift and rotate).
- The movement is measured in a box around the tumour (16 × 16 cm, 9 cm from head to foot).
- Only tissue that takes up little contrast is used to measure it. The tumour and strongly enhancing tissue (vessels, glands) are left out, so contrast uptake is not mistaken for movement.
- Frames are rotated about the tumour centre, so the shift of a frame is how far the tumour moved.

The method is PCA-based groupwise registration (Huizinga et al. 2016), run with elastix.

## What you need

- MATLAB with the Image Processing Toolbox. Tested on Mac; should also work on Linux and Windows.
- elastix 5 (we used 5.2.0). See below.
- Your DCE series and a tumour outline, loaded in MATLAB.

## Install elastix

elastix is a free registration program. MATLAB runs it in the background.

1. Download elastix for your computer: [github.com/SuperElastix/elastix/releases](https://github.com/SuperElastix/elastix/releases)
2. Unzip it, for example to `/usr/local/elastix-5` (Mac) or `C:\elastix` (Windows).
3. In MATLAB, tell the code where it is:
   ```matlab
   setenv('ELASTIX_DIR', '/usr/local/elastix-5/bin')
   ```
4. Check that it works:
   ```matlab
   system(fullfile(getenv('ELASTIX_DIR'), 'elastix') + " --version")
   ```

Mac only: if the Mac blocks elastix, run this once in Terminal:
```
xattr -dr com.apple.quarantine /usr/local/elastix-5
```

## Prepare your data

| Input | What it is |
|---|---|
| `dce` | The DCE series as one array: rows × columns × slices × frames. Frames in time order, all on the same grid. |
| `voxelSize` | Voxel size in mm, `[x y z]`: between columns, between rows, between slices. |
| `tumour` | Tumour outline: a 0/1 array (rows × columns × slices) on the DCE grid. A rough outline is enough. |
| `nBaseline` | Number of frames before the contrast arrives. |

If the outline was drawn on another scan (for example T2 or DWI), move it to the DCE grid first.

## How to use

```matlab
addpath('matlab')
setenv('ELASTIX_DIR', '/usr/local/elastix-5/bin')

[corrected, motion] = dce_motion_correct(dce, [0.625 0.625 3], tumour, 2);
```

This takes under 10 minutes per series on a laptop (Apple M3, 8 cores).

## What you get

`corrected` is the corrected series, the same size as `dce`. Use it instead of `dce` in your analysis (for example Tofts maps).

`motion` is a table with one row per frame:

| Column | Meaning |
|---|---|
| `Shift_mm` | How far the tumour is from its average position in that frame |
| `ShiftX_mm`, `ShiftY_mm`, `ShiftZ_mm` | The same, along columns, rows and slices (for axial images: left–right, front–back, head–foot) |
| `RotX_deg`, `RotY_deg`, `RotZ_deg` | Rotation about the tumour centre |

To see the movement:
```matlab
plot(motion.Frame, motion.Shift_mm)
```

**Do you need the correction?** Most patients barely move. Shifts below about 0.5 mm are at the level of the measurement noise, and correcting them changes little. Larger shifts, such as a sudden jump in one frame or a slow drift, are what this fixes.

## Settings

| Option | Default | Meaning |
|---|---|---|
| `'BoxSize'` | `[160 90]` | Size of the box around the tumour in mm: across, and head to foot. Smaller boxes measure the movement worse. |
| `'Threads'` | all | Number of CPU threads elastix may use |
| `'ElastixDir'` | `ELASTIX_DIR` | Folder with elastix and transformix |
| `'KeepFiles'` | `false` | Keep the elastix files, for checking |

Example: `dce_motion_correct(dce, voxelSize, tumour, 2, 'BoxSize', [150 80])`

The elastix settings are in `parameters/dce_groupwise_rigid.txt`.

## Licence and citation

Free to use (MIT licence, see `LICENSE`). If you use it, please cite this repository, elastix and the method:

- Klein S, et al. elastix: a toolbox for intensity-based medical image registration. IEEE Trans Med Imaging 2010;29:196-205.
- Shamonin DP, et al. Fast parallel image registration on CPU and GPU for diagnostic classification of Alzheimer's disease. Front Neuroinform 2014;7:50.
- Huizinga W, et al. PCA-based groupwise image registration for quantitative MRI. Med Image Anal 2016;29:65-78.
