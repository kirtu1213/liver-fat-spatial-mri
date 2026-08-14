# Methods-to-code map

The study framework combines a regional IDEAL reference measurement with
whole-liver Dixon phenotyping. This repository implements the custom
post-reconstruction phenotype-derivation and aggregate-analysis components.

| Framework stage | Study output | Repository location |
|---|---|---|
| Regional 2D IDEAL voxel QC, 0/1/2-voxel erosion and arithmetic-mean PDFF | 2D mean PDFF | `src/liver_fat_spatial/ideal_pdff.py` |
| UKB whole-liver Dixon voxelwise calibration | Calibrated 3D FF values | `src/liver_fat_spatial/calibration.py`, `config/calibration_model.json` |
| 3D and WHUH two-iteration voxel erosion | Retained whole-liver and segment masks | `src/liver_fat_spatial/erosion.py` |
| Arithmetic-mean whole-liver FF | Fat burden | `src/liver_fat_spatial/phenotypes.py` |
| Fraction of voxels with FF at least 10% | High-fat parenchymal extent | `src/liver_fat_spatial/phenotypes.py` |
| Residualized voxel-level P90-P10 span | Intrahepatic variability | `src/liver_fat_spatial/phenotypes.py`, `config/residual_coefficients.csv` |
| Residualized volume-weighted S2-S3 minus S7-S8 contrast | Regional distribution | `src/liver_fat_spatial/phenotypes.py`, `config/residual_coefficients.csv` |
| Paired synthetic 2D/3D phenotype record | Regional reference plus four whole-liver domains | `examples/run_synthetic.py` |
| Median segment atlas and adiposity summaries | Segment-resolved spatial atlas | `analysis/01_spatial_atlas.py` |
| NMR and Olink feature-wide associations | Molecular associations | `analysis/02_omics_associations.R` |
| GO/Reactome enrichment templates | Pathway enrichment | `analysis/03_pathway_enrichment.R` |
| Paired NMR-Olink five-factor MOFA | Multi-omics factors | `analysis/03_mofa.R` |
| GWAS command and post-GWAS templates | Genetic analyses | `analysis/04_gwas_templates/` |
| Cox, spline, standardized-risk and overlap-weighted analyses | Prospective clinical associations | `analysis/05_clinical_associations.R` |
| Fivefold out-of-fold T2D prediction | Prediction analyses | `analysis/06_t2d_prediction.py` |
| Repeat-MRI and WHUH aggregate analyses | Longitudinal and cross-cohort support | `analysis/07_repeat_and_whuh.py` |

The repository starts from reconstructed FF/PDFF arrays, aligned masks or
analysis-ready de-identified tables. Water-fat reconstruction, bias-field
correction and liver/segment segmentation use cited third-party tools or
pretrained models. Their source code and weights are not redistributed here.
