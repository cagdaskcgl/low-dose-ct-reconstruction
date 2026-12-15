# Module B - Filtered backprojection and filter design

EEE 495/496 Senior Design Project. Student simulation only; not a medical device and not for diagnosis.

## Layout

| Path | Content |
|---|---|
| `run_moduleB.m` | Runner: stages week6, week7, week8, week9, filters, smoke |
| `core/design_custom_filter.m` | Team-written band-limited Ram-Lak plus Shepp-Logan, Cosine and Hann windows |
| `core/reconstruct_fbp_custom.m` | FFT filtering with the custom filter, then `iradon(...,'none')` backprojection |
| `core/reconstruct_fbp_library.m` | Library FBP (`iradon`) for validation |
| `core/simulate_lowdose_sinogram.m` | Beer-Lambert + Poisson dose model (pixel units, `mu_scale = 0.02`) |
| `core/compute_image_metrics.m` | PSNR, SSIM, CNR |
| `core/measure_resolution_overshoot.m` | Edge width, LSF FWHM, MTF50, overshoot |
| `core/` (others) | Phantom, forward projection, DICOM reader, helpers |

## Run

Open `ModuleB/` as MATLAB's Current Folder (Image Processing Toolbox required).

```matlab
run_moduleB('smoke')   % fast self-check, writes no files
run_moduleB('week9')   % multi-dose filter comparison
run_moduleB            % all stages; output in results/
```

DICOM slices are looked up in `ModuleB/data/`, then in the project-level `data/` folder (one or two levels up), then in `../ModuleA/data/`.

## Superseded scripts

The earlier single-file scripts (`FBP.m`, `module_b_fbp_main.m`, `CT_modules_Consolidated.m`) were removed from the repository root; they remain in the git history. `core/` and `run_moduleB.m` reproduce them without changing the computations.

## Open items

1. Dose definition: this module uses pixel-unit attenuation (`mu_scale = 0.02`); Module A uses `dx * radon` in mm^-1. Choose one definition for the final report and state it.
2. Week 13: FBP chapter text. Week 10 (`week10_noise_analysis.m`) and Weeks 11-12 (`week12_sparse_view_analysis.m`) are done; results are in `results/`.
3. Semester II: weighted fan-beam FBP, rebinning, short-scan weighting, profiling, confidence intervals (multiple seeds).

## Provenance

Code in `core/` and `run_moduleB.m` was split from `CT_modules_Consolidated.m` without changing function bodies. Exceptions: the runner calls `addpath('core')`, and `pick_dicom_file` also searches `../ModuleA/data`. The split version has been run in MATLAB (`run_moduleB('smoke')` and all stages pass).
