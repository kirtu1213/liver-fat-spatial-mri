# Liver-fat spatial MRI study code

This repository contains the custom code required to derive the reported
2D IDEAL and whole-liver spatial MRI phenotypes from reconstructed images and
aligned masks, together with parameterized scripts for the principal analyses.
It excludes participant-level data, governed-data extraction, internal server
operations, figure assembly and third-party software or model weights.

## Phenotype definitions

- UK Biobank 2D mean PDFF: arithmetic mean of QC-valid PDFF voxels after
  0-, 1- or 2-voxel mask erosion; the primary setting is two voxels.
- UK Biobank 3D and WHUH masks: two iterations of connectivity-one voxel
  erosion (six neighbours in 3D).
- UK Biobank 3D and WHUH whole-liver and segment summaries: arithmetic mean.
- High-FF fraction: percentage of valid calibrated voxels with FF at least 10%.
- FF variability: residualized voxel-level P90-P10 range.
- Segmental gradient: residualized volume-weighted S2-S3 minus S7-S8 contrast.
- WHUH FF is calculated directly from signal-ratio FF; the UK Biobank spline
  calibration is not applied.

## Repository contents

- `src/liver_fat_spatial/`: 2D/3D mask erosion, voxel QC, calibration and
  phenotype derivation.
- `analysis/`: parameterized scripts for the principal aggregate analyses.
- `config/`: calibration, residual-model, threshold and analysis parameters.
- `examples/`: synthetic data only.
- `docs/`: methods-to-code map, input schemas and release boundaries.
- `tests/`: unit tests for the published calculations.

## Local verification

```bash
python -m pip install -e .
python -m unittest discover -s tests -v
python examples/run_synthetic.py
```

No participant-level data or identifiers are included.

## Citation

Please cite the associated article and the archived software release. Citation
metadata are provided in `CITATION.cff`. The archived `v0.1.0` release is
available at [Zenodo](https://doi.org/10.5281/zenodo.21902736).
