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
| `core/sweep_methods.m` | PSNR and SSIM of the ten compared methods on one sinogram |
| `core/summarise_sweep.m` | Means, standard deviations and SIRT gains from the single runs |
| `studies/sweep_dose_views.m` | One command: 4 view counts x 4 doses, tables and summary figure (about 7 minutes) |
| `studies/plot_sweep.m` | Redraws the summary figure from the saved table |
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

`sweep_dose_views` compares SIRT with four FBP filters on the phantom at 180, 90, 45 and 30 views and at Inf, 1e5, 1e4 and 1e3 photons, as in Module A. Noisy conditions use 10 seeds that were not used to choose the settings. The gain is SIRT minus the best FBP filter of that condition, chosen separately for PSNR and SSIM.

- SSIM: SIRT is higher in all 16 conditions, from +0.004 (180 views, 1e4) to +0.51 (30 views, no noise).
- PSNR: SIRT is higher in 14 of 16, by up to 7.8 dB.
- **SIRT loses PSNR at 1e3 photons with 180 views (-0.82 dB) and 90 views (-0.79 dB), in all 10 seeds.** Against FBP with negatives set to zero the losses are -1.16 and -1.37 dB.
- Without the non-negativity rule SIRT has a lower SSIM than the best FBP in 12 of 16 conditions. The rule, not iteration alone, gives most of the gain.

These are results on one phantom, whose zero background suits the non-negativity rule, and the settings were chosen on the same phantom. The sinograms come from `radon`.

Tables: `results/tables/sweep_gains.csv`, `sweep_summary.csv`, `sweep_runs.csv`. Figure: `results/figures/sweep_summary.png`.

## Next

The same comparison on a CT slice. Total-variation regularisation and fan-beam follow in Semester II.
