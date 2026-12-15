# Module A · Low-dose CT acquisition

EEE 495 · Weeks 1–12 · Parallel-beam simulation in MATLAB

Module A generates clean, sparse-view and photon-limited sinograms from a Modified Shepp–Logan phantom or a CT slice. An independent ellipse projection checks the forward model. The integration demo passes the same saved measurement to four Module B filters.

[Turkish setup](README_TR.md) · [Forward model report](docs/ModuleA_W01-12.pdf) · [Dataset setup](data/README.md) · [Octave results](results/octave/A_B_Octave.csv)

## Run without downloading CT data

Open this **ModuleA** directory as MATLAB's Current Folder. Install Image Processing Toolbox and Statistics and Machine Learning Toolbox. No Python or AI services are needed.

```matlab
[R,out] = demo_AB;
```

This runs the unit tests, checks the analytical model at three sizes, saves 16 variants and displays a 257 × 257 phantom with 180 views and 10,000 incident photons per ray. Each execution writes a new local run folder. For a non-graphical run use `[R,out] = demo_AB(false);`.

```matlab
scores = test_AB(out);
addpath('integration')
R45 = run_A_to_B(out,'phantom_v45_I1000.mat');
```

For just the forward model, use `out = run_module_A('phantom');`. For a full run, follow the [dataset instructions](data/README.md) first.

## Sinogram interface

```matlab
D = load(fullfile(out,'gate.mat'));
Q = load(fullfile(out,'phantom_v45_I1000.mat'));
S = Q.S;
X = iradon(S.p/S.dx,S.theta,'linear','Ram-Lak',1,S.N);
```

| Field | Meaning |
|---|---|
| D.mu | Reference attenuation in mm⁻¹. The CT model approximates water attenuation by 0.02 mm⁻¹. |
| S.clean, S.p | Clean and measured line integrals. Rows index detectors and columns index views. |
| S.theta, S.xp, S.s_mm | Angles in degrees over [0,180), detector position in pixels and in mm. |
| S.N, S.dx | Image width and pixel spacing in mm. |
| S.I0, S.seed, S.counts, S.zeroFraction | Incident count per ray, random seed, observed counts and zero-count fraction. Inf means noiseless with empty counts. |

The forward model uses `S.clean = dx * radon(mu,theta)`. Poisson counts have mean `I0 * exp(-S.clean)`. A floor of 0.5 prevents a logarithm of zero. Use `S.p/S.dx` once for pixel-based FBP. Do not add noise again. The 180, 90, 45 and 30 view settings each use Inf, 100000, 10000 and 1000 photons per ray. Changing views at fixed I0 also changes the total photon budget.

## Validation and scope

- `testA` checks geometry, sampling, count statistics, reproducibility, zero handling and input validation.
- `gateA` compares sampled projections with continuous ellipse chords. At N=257 the recorded relative L2 error was 1.81% and the worst angle was 2.73%. The 5% and 8% checks are project choices.
- `test_AB(out)` tests 17 phantom inputs or 63 full-run inputs. Its RMSE columns follow Ram-Lak, Shepp-Logan, Cosine and Hann. The full set includes the clean references and their equivalent full-view variants. These are not 63 independent subjects.
- The [recorded tables](results/octave/) come from GNU Octave 9.4.0 with image, statistics and dicom packages available. Load image and dicom in Octave. MATLAB results and interactive figures require separate verification. Historical paths named example_octave in the report refer to this original reference run.
- [Integration code](integration/run_A_to_B.m) includes the team's Module B filter and reconstruction functions from CT_modules_Consolidated.m at snapshot `944e520d13c18bcaac1026d2f3e72468b23d1bfc`. It runs independently of the root scripts. Review those two local functions when B changes.

Student simulation only. Not for clinical use. See [dataset attribution](data/README.md).
