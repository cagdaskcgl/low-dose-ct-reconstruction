# Module C - Iterative reconstruction and evaluation

EEE 495/496 Senior Design Project. Student simulation only; not a medical device and not for diagnosis.

| Path | Content |
|---|---|
| `run_tests.m` | Runs every test |
| `REQUIREMENTS.md` | Measurable requirements and their status |
| `core/evaluate_pair.m` | MSE, PSNR, SSIM and CNR of one reconstruction against its reference |
| `core/phantom_rois.m` | Fixed CNR regions on the phantom |
| `tests/` | Known-pair and unit tests for the metrics, agreement with Module B, regression against the saved Week 6 table |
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

## Next

System matrix, SIRT solver, relaxation study and dose/view sweep. Total-variation regularisation and fan-beam follow in Semester II.
