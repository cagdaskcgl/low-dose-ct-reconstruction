# Optional CT input

Source: Armato III et al. (2015), [LIDC-IDRI, The Cancer Imaging Archive](https://doi.org/10.7937/K9/TCIA.2015.LO9QL9SX). The supplied [collection notice](TCIA_LICENSE.txt) identifies [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). Retain the source citation and notice with derived results.

The [manifest](../manifest.csv) identifies 10 slices per case for LIDC-IDRI-0078, 0957 and 0983. Use case-level splits. No DICOM files are distributed in this directory.

1. Copy the 30 original .dcm files from the local ModuleA_MATLAB.zip / ModuleA / data directory into this directory. Alternatively obtain the three series from TCIA and select each row by SeriesInstanceUID and ImagePositionPatient(3) in mm. Use the File column for local names. SourceFile may differ across downloads.
2. In MATLAB open ModuleA and run the following commands.

```matlab
out = run_module_A('full');
addpath('integration')
R = run_A_to_B(out,'CT01_v45_I1000.mat');
scores = test_AB(out);
```

Each input is converted to HU, padding is set to air when specified, and attenuation is averaged over 2 × 2 blocks with doubled spacing. The run saves 30 clean CT measurements with references and 16 extra measurement variants for CT_01 only. CT01 variants use CT_01.mat as the reference. The phantom variants use gate.mat. Keep DICOM and MAT files local.
