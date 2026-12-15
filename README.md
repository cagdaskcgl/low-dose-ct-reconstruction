# Low-Dose CT: Tomographic Reconstruction and the Dose-Quality Trade-off

EEE 495 / EEE 496 Senior Design Project, Department of Electrical and Electronics Engineering.
Tool: MATLAB (Image Processing Toolbox).

> Student project. This work is not a medical device and may not be used for diagnosis.

## Folder layout

| Folder | Content |
|---|---|
| `docs/` | Project plan and progress reports (kept locally, not in the repository) |
| `data/lidc_idri/` | LIDC-IDRI DICOM slices (TCIA, CC BY 3.0). Kept locally, not in the repository |
| `ModuleA/` | Forward projection and dose modelling (sinograms, Poisson noise, sparse view, phantom validation) |
| `ModuleB/` | Filtered backprojection and filter design (custom Ram-Lak, Shepp-Logan, Cosine, Hann; noise, resolution, streak analysis) |
| `ModuleC/` | Iterative reconstruction and evaluation (to be added) |

## Module B quick start

Open `ModuleB/` as MATLAB's Current Folder.

```matlab
run_moduleB('smoke')            % fast self-check
run_moduleB                     % Weeks 6-9: baseline, custom filter, resolution, dose sweep
week10_noise_analysis           % Week 10: noise vs dose, 20 realisations, threshold doses
week12_sparse_view_analysis     % Weeks 11-12: view count, streak artefacts, fixed dose budget
```

Tables and figures are written to `ModuleB/results/`. DICOM slices are read from `data/` at the project root.

## Module A quick start

See `ModuleA/README.md`. The phantom demo runs without any data: `cd ModuleA; [R,out] = demo_AB;`.
The full CT run expects the 30 slices listed in `ModuleA/manifest.csv` in `ModuleA/data/`.

## Open items

- Agree on one dose definition across modules (Module B uses pixel units with `mu_scale = 0.02`; Module A uses `dx * radon` in mm^-1).
- Build the shared test set of at least 30 slices; Module B results so far use one CT slice.
