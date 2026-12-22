# Differential Geometry of Left Ventricular Remodeling

A pure Python pipeline for modeling the human left ventricle (LV) as a smooth surface of revolution from cardiac MRI segmentations (ACDC dataset) and quantifying geometric remodeling in Dilated Cardiomyopathy (`DCM`) versus Normal (`NOR`) hearts using differential geometry.

📄 **Full Technical Report (LaTeX / Overleaf):** [Read the full report on Overleaf](https://www.overleaf.com/project/6b2981f7ac346b543e7a354f/share#4032f79f00032489adc156d150192294934e6cb2cac427cb)

---
## Dataset & Licensing

This project uses the **Automated Cardiac Diagnosis Challenge (ACDC)** dataset, obtained via Kaggle.

> **Note:** Raw MRI segmentation files (`.nii` / `.nii.gz`) and patient metadata are **not included** in this repository due to dataset licensing restrictions and file size constraints.

To reproduce the analysis locally:
1. Download the ACDC dataset from [Kaggle](https://www.kaggle.com/datasets/mohamedhedidjemaa/dataset-from-the-miccai-challenge-2017) (or the official ACDC challenge portal) in accordance with its license terms.
2. Place the patient folders (`patient001`–`patient020` for `DCM` and `patient061`–`patient080` for `NOR`) inside the `data/raw/` directory before running the pipeline scripts.

## Mathematical Overview

Each segmented LV cavity at End-Diastole (`ED`) and End-Systole (`ES`) is reduced to an equivalent radial profile $r(z)$ along the longitudinal axis $z$, smoothed via a cubic `UnivariateSpline`, and parameterized as a surface of revolution:

$$\mathbf{x}(z, \theta) = \bigl(r(z)\cos\theta,\; r(z)\sin\theta,\; z\bigr)$$

From the First and Second Fundamental Forms, the pipeline computes:
- **Principal curvatures:** $k_1(z)$ (meridional) and $k_2(z)$ (circumferential)
- **Gaussian Curvature ($K = k_1 k_2$)** and **Mean Curvature ($H = \frac{1}{2}(k_1 + k_2)$)**
- **Umbilicity Deviation Index ($U$):**
  $$U = \iint_S (k_1 - k_2)^2 \, dA$$
  A dimensionless, scale-invariant metric that equals $0$ for a perfect sphere and increases as the ventricle elongates into a prolate ellipsoid.

---

## Repository Structure

```text
left_ventricle_differential_geometry/
├── data/
│   ├── raw/                        # Raw ACDC patient folders (patient001..020, patient061..080)
│   └── processed/
│       └── cohort_metrics.csv      # Exported geometric & clinical metrics for the full cohort
├── report/
│   └── figures/                    # High-resolution (300 DPI) 2D profiles, 3D surfaces, and boxplots
├── scripts/
│   ├── run_single_patient.py       # CLI script to analyze and plot a single patient
│   └── run_cohort.py               # Batch pipeline for cohort analysis, Mann-Whitney U tests, and boxplots
├── src/
│   ├── io_acdc.py                  # NIfTI (.nii / .nii.gz) loader and Info.cfg metadata parser
│   ├── spline_fit.py               # Smooth cubic spline fitting (r, r', r'') via scipy.interpolate
│   ├── diff_geom.py                # Exact differential geometry formulas, area/volume integrals, and U index
│   └── visualization.py            # Matplotlib/Seaborn 2D profile plots and 3D curvature-mapped surfaces
├── requirements.txt                # Python dependencies
└── README.md

