# Module C requirements

Each requirement has a pass condition that a script can check. Limits are project choices, not clinical standards.

| ID | Requirement | Pass condition | Status |
|---|---|---|---|
| C1 | Metrics are correct on pairs with a known answer | A constant error of 0.1 gives MSE 0.01 and PSNR 20 dB within 1e-10; identical images give SSIM 1; the CNR example gives 1 | Met: `test_evaluate_pair` |
| C2 | Metrics do not depend on the attenuation unit | Scaling image and reference by the same factor changes PSNR by less than 1e-9 dB and SSIM by less than 1e-9 | Met: `test_metric_scale` |
| C3 | The system matrix A models the scan correctly | At N = 257 and 180 views, error against the Module A analytical sinogram is below 5% overall and below 8% at every angle | Met: 1.76% and 2.61%, `test_system_matrix_gate` |
| C4 | The solver recovers a known answer | On a small noiseless problem with a unique solution, relative image error is below 1% | Met: 0.087% on 8 x 8, `test_sirt` |
| C5 | The solver converges for valid relaxation values | Noiseless data: the weighted residual never increases from one iteration to the next for 0 < lambda < 2 | Met: `test_sirt` (small problem), `test_sirt_settings` (phantom, unweighted residual at the saved iterations) |
| C6 | Iteration count and relaxation are parameters | Both are function inputs; invalid values raise an error | Met: `test_sirt` |
| C7 | The evaluation is automatic and repeatable | One command runs 4 view counts x 4 doses; two runs with the same seeds give identical tables | Met on the phantom: `sweep_dose_views`, `check_sweep_repeats` (files identical byte for byte) |
| C8 | The comparison is fair | FBP and the iterative method use the same sinograms, reference and metrics; iteration count and lambda are chosen on the phantom and kept fixed on CT slices | Partly met: settings frozen on the phantom (lambda 1.9, 200 iterations) compared on the phantom and on one CT slice with unchanged settings, over the whole image and inside the object. Inside the object SIRT wins PSNR in 13 and SSIM in 7 of 16 phantom conditions, and 8 and 7 of 16 on the CT slice; more slices open |
| C9 | The test set is large enough | Results cover at least 30 CT slices | Open: 1 of 30 slices, needs the Module A slices |

Dose is the photon count per ray, I0. Module C uses the Module A definition: attenuation in mm^-1 and line integrals `dx * radon`. This is proposed as the common definition and still needs team agreement.

Student project. Not a medical device and not for diagnosis.
