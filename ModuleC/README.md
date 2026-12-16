# Module C - Iterative reconstruction and evaluation

EEE 495/496 Senior Design Project. Student simulation only; not a medical device and not for diagnosis.

| Path | Content |
|---|---|
| `run_tests.m` | Runs every test |
| `REQUIREMENTS.md` | Measurable requirements and their status |
| `core/evaluate_pair.m` | MSE, PSNR, SSIM and CNR of one reconstruction against its reference |
| `core/phantom_rois.m` | Fixed CNR regions on the phantom |
| `core/system_matrix.m` | Sparse parallel-beam system matrix A, so that the sinogram is `dx * A * mu(:)` |
| `core/check_system_matrix.m` | Error of A against the exact Module A sinogram |
| `core/sirt.m` | SIRT solver for `A*x = b` with relaxation, iteration count and optional non-negativity |
| `core/reconstruct_sirt.m` | SIRT image in mm^-1 from a Module A sinogram structure |
| `core/select_sirt_settings.m` | Written rule that picks lambda and the iteration count |
| `core/sirt_settings.m` | Returns the frozen settings; use these in every sweep |
| `studies/study_iterations.m` | Quality against iteration and lambda on the phantom (about 14 minutes) |
| `studies/plot_iterations.m` | Redraws the study figures from the saved tables |
| `core/evaluate_inside.m` | PSNR and SSIM inside the object only |
| `core/object_mask.m` | Object region taken from the reference |
| `core/read_ct_reference.m` | CT slice as a 256 x 256 reference with its body mask |
| `core/run_sweep.m` | 4 view counts x 4 doses on one image |
| `core/sweep_methods.m` | Metrics of the ten compared methods on one sinogram |
| `core/summarise_sweep.m` | Means, standard deviations and SIRT gains from the single runs |
| `studies/sweep_dose_views.m` | One command: 4 view counts x 4 doses, tables and two figures (about 7 minutes) |
| `studies/sweep_ct_slice.m` | The same sweep on one CT slice (about 9 minutes, needs the DICOM file) |
| `studies/plot_ct_images.m` | Body mask, and reference / best FBP / SIRT at 45 views and 1e4 photons |
| `studies/photon_check.m` | Expected photon counts at 1e3 photons, phantom and CT slice |
| `studies/ct_peak_check.m` | SSIM on the CT slice with a lower full scale |
| `studies/plot_sweep.m` | Redraws the summary figures from the saved tables |
| `studies/check_sweep_repeats.m` | Runs the sweep again and compares the tables byte for byte |
| `demos/demo_sirt.m` | First SIRT images next to FBP, 45 views without noise |
| `demos/demo_system_matrix.m` | Accuracy, memory and speed of A |
| `tests/` | Known-pair and unit tests for the metrics, hand checks and accuracy gate for A, agreement with Module B, regression against the saved Week 6 table |
| `demos/demo_metrics.m` | Four defects with the same PSNR; shows why one metric is not enough |
| `week6/` | Week 6 evaluation: 4 view counts x 6 FBP cases on the noiseless phantom |
| `results/week6/metrics.csv` | Week 6 table from the MATLAB R2026a run of 1 November 2026 |

## Run

Open `ModuleC/` as MATLAB's Current Folder (Image Processing Toolbox required).

```matlab
run_tests                 % all checks
addpath('week6')
demo_week6_visible        % Week 6 evaluation with figures
```

New runs are written to `results/runs/`, which is not tracked.

## Metrics

Image and reference must use the same unit. PSNR and SSIM use the largest reference value as full scale, so [0, 1] and mm^-1 give the same result. On [0, 1] images the values equal Module B's `compute_image_metrics`. CNR is left undefined (NaN) when the regions contain no variation beyond rounding error.

## System matrix

Each weight is the area a pixel shares with a one-pixel-wide beam. Against the exact ellipse sinogram the error is 1.76% overall and 2.61% at the worst view (N = 257, 180 views); Module A's `radon` model gives 1.81% overall. For N = 256 and 180 views the matrix uses about 408 MB.

The weights do not come from `radon`, but the two models differ by only 0.37%. Using A to reconstruct `radon` data therefore reduces the inverse crime only slightly; data from the exact phantom sinogram avoids it.

## SIRT solver

`x <- x + lambda * C * A' * R * (b - A*x)`, where R and C are the inverse row and column sums of A. The solver converges for 0 < lambda < 2. By default negative pixels are set to zero after each iteration, because attenuation cannot be negative.

At 45 noiseless views on the phantom, most of the gain over FBP comes from that rule: with it, 200 iterations give SSIM 0.90; without it, 0.48, about the same as FBP with the Hann filter (0.47). Setting negatives to zero after FBP does not help SSIM. See `results/tables/sirt_first_images.csv`.

## Frozen settings

lambda = 1.9 and 200 iterations, for every dose, view count and image. They were chosen on the noisy phantom only (45 and 180 views; 1e5, 1e4 and 1e3 photons; 3 noise realisations) by the rule in `select_sirt_settings.m`: smallest average PSNR loss against the best setting of each condition, then the fewest iterations within 0.05 dB. `test_sirt_settings` checks that the saved study still leads to these values.

One fixed setting is a compromise. It is too many iterations at 1e3 photons (best near 60 to 80) and too few at 1e5 (PSNR still rises at 500). Choosing by SSIM would give 40 iterations.

## Dose and view sweep

`sweep_dose_views` compares SIRT with four FBP filters on the phantom at 180, 90, 45 and 30 views and at Inf, 1e5, 1e4 and 1e3 photons, as in Module A. Noisy conditions use 10 seeds that were not used to choose the settings. The gain is SIRT minus the best FBP filter of that condition, chosen separately for each metric.

Only 49% of the phantom image is object. Every metric is therefore given twice: over the whole image, and inside the object (mask from the reference, holes filled, same full scale). Conditions in which SIRT beats the best FBP filter:

| | Whole image | Inside the object |
|---|---|---|
| PSNR | 14 of 16 (-0.82 to +7.82 dB) | 13 of 16 (-2.49 to +1.59 dB) |
| SSIM | 16 of 16 (+0.004 to +0.512) | **7 of 16** (-0.188 to +0.130) |

- Much of the whole-image gain comes from the empty background, which the non-negativity rule sets to zero.
- At 30 views SIRT is better in every dose and by both measures.
- **At 90 and 180 views SIRT loses SSIM inside the object at every dose**, and at 45 views with 1e4 photons.
- **At 1e3 photons SIRT loses PSNR:** whole image at 180 and 90 views (-0.82, -0.79 dB); inside the object at 180, 90 and 45 views (-2.25, -2.49, -1.04 dB), in all 10 seeds.

The settings were chosen on the same phantom, by whole-image PSNR. The sinograms come from `radon`.

Tables: `results/tables/sweep_gains.csv`, `sweep_summary.csv`, `sweep_runs.csv`. Figures: `results/figures/sweep_summary.png` and `sweep_summary_inside.png`; read them together.

## One CT slice

`sweep_ct_slice` repeats the comparison on one slice of LIDC-IDRI-0001 (upper abdomen, `818a63e8-9c8b-43f8-af68-5222f55f48c3.dcm`), read as in Module A, with 10 new seeds and unchanged SIRT settings. The body mask is everything above -500 HU, largest piece, holes filled (43.8% of the image, `ct_body_mask.png`). Put the file into `ModuleC/data/`; it is not distributed.

| SIRT beats the best FBP | Whole image | Inside the body |
|---|---|---|
| PSNR | 12 of 16 (-4.97 to +5.74 dB) | **8 of 16** (-6.71 to +1.78 dB) |
| SSIM | 14 of 16 (-0.065 to +0.404) | **7 of 16** (-0.311 to +0.074) |

- At 30 views SIRT is better at every dose, inside the body by 1.0 to 1.8 dB.
- **With noise and 90 or 180 views SIRT loses inside the body in every condition**, by 1.0 to 6.7 dB; at 45 views it loses at 1e4 and 1e3 photons (-0.96, -1.21 dB), and slightly in SSIM at 1e5. FBP with the Hann filter is usually the better choice there.
- Whole image, SIRT loses PSNR at 180 and 90 views with 1e4 and 1e3 photons, and SSIM at 180 views with 1e5 and 1e4.
- The same photon count is much noisier on CT: at 1e3 photons the median expected count behind the object is 454 for the phantom and 12 for the CT slice (`photon_check`).
- 200 iterations are probably too many for noisy CT data; this was not measured on CT and the settings were not changed.
- A metal clip (3071 HU) sets the full scale, so the dB values cannot be compared with the phantom. PSNR gains do not depend on the scale. With a full scale of 1000 HU (one seed) no winner inside the body changes; over the whole image one SSIM result does (180 views, 1e4).

One slice of one patient is not evidence for CT in general. Data: Armato III et al. (2015), LIDC-IDRI, The Cancer Imaging Archive, https://doi.org/10.7937/K9/TCIA.2015.LO9QL9SX, CC BY 3.0.

## Next

More CT slices. Total-variation regularisation and fan-beam follow in Semester II.
