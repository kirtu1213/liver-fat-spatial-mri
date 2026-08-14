# Scalable regional IDEAL and whole-liver Dixon MRI phenotyping

This repository provides the manuscript-aligned custom phenotype-derivation
components of a scalable automated MRI framework. The framework integrates
regional 2D liver IDEAL PDFF with 3D whole-liver Dixon imaging to derive
complementary measures of hepatic fat burden, high-fat parenchymal extent,
intrahepatic variability and regional distribution at population scale.

The public code starts from reconstructed PDFF/FF arrays and aligned liver or
Couinaud-segment masks. Image reconstruction, bias-field correction and
segmentation were performed with cited third-party software or pretrained
models; their source code and weights are not redistributed here.

## Framework overview

```mermaid
flowchart LR
    A[Regional liver IDEAL MRI] --> B[Reconstructed PDFF map and 2D liver mask]
    B --> C[Voxel QC and 0-, 1- or 2-voxel erosion]
    C --> D[2D mean PDFF]

    E[UKB whole-body Dixon MRI] --> F[3D FF map and whole-liver/S1-S8 masks]
    F --> G[Calibration, voxel QC and two voxel-erosion iterations]
    G --> H[3D mean FF]
    G --> I[High-FF fraction]
    G --> J[FF variability]
    G --> K[Segmental gradient]
```

The regional IDEAL measurement provides the 2D reference phenotype. The 3D
Dixon branch characterizes four whole-liver phenotype domains:

| Phenotype domain | Public output | Interpretation |
|---|---|---|
| Regional reference | `two_d_mean_pdff_percent` | Mean PDFF in the retained 2D liver ROI |
| Whole-liver fat burden | `three_d_mean_ff_percent` | Mean FF across the retained liver volume; UKB values use voxelwise calibration |
| High-fat parenchymal extent | `high_ff_fraction_percent` | Percentage of retained voxels with FF at least 10%; UKB values use voxelwise calibration |
| Intrahepatic variability | `ff_variability_pp` | Mean- and volume-adjusted voxel-level P90-P10 span |
| Regional distribution | `segmental_gradient_pp` | Mean- and volume-adjusted S2-S3 minus S7-S8 contrast |

## Phenotype definitions

- UK Biobank 2D mean PDFF: arithmetic mean of QC-valid PDFF voxels after
  0-, 1- or 2-voxel mask erosion; the primary setting is two voxels.
- UK Biobank 3D and WHUH masks: two iterations of connectivity-one voxel
  erosion (six neighbours in 3D).
- UK Biobank 3D and WHUH whole-liver and segment summaries: arithmetic mean.
- High-FF fraction: percentage of valid FF voxels with FF at least 10%, after
  UK Biobank calibration where applicable.
- FF variability: residualized voxel-level P90-P10 span.
- Segmental gradient: residualized volume-weighted S2-S3 minus S7-S8 contrast.
- WHUH FF is calculated directly from signal-ratio FF; the UK Biobank spline
  calibration is not applied.

## Repository contents

- `src/liver_fat_spatial/`: 2D/3D mask erosion, voxel QC, calibration and
  phenotype derivation.
- `analysis/`: parameterized scripts for the principal aggregate analyses.
- `config/`: calibration, residual-model, threshold and analysis parameters.
- `examples/run_synthetic.py`: a synthetic paired 2D/3D workflow producing
  the regional reference and four whole-liver phenotype domains.
- `docs/`: methods-to-code map, input schemas and release boundaries.
- `tests/`: unit and contract tests for the published calculations.

## Local verification

```bash
python -m pip install -e .
python -m unittest discover -s tests -v
python examples/run_synthetic.py
```

No participant-level data or identifiers are included.

## Citation

Please cite the associated article and the archived software release. Citation
metadata are provided in `CITATION.cff`. The archived release is available at
[Zenodo](https://doi.org/10.5281/zenodo.21938012).
