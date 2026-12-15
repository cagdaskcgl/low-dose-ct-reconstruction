# Module C - Iterative reconstruction and evaluation

Placeholder. Module C covers the iterative algebraic solver, its regularised (total-variation) extension, the evaluation framework, the dose-quality curves and the final recommendation (see `docs/SDP2_CT_Plan_EN.docx`, Section 4).

Shared inputs that already exist:
- Sinograms and dose model: `ModuleA/`
- FBP reconstructions, metrics (`compute_image_metrics.m`) and dose/view sweeps: `ModuleB/`

Module B finding relevant here: FBP filters reduce noise strongly but reduce sparse-view streaks only slightly (Hann vs Ram-Lak at 18 views: about 16% less streak energy, against 62% less noise). Sparse-view acquisition is therefore where iterative reconstruction should help most.
