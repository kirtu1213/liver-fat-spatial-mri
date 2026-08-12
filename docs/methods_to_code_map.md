# Methods-to-code map

| Study method | Repository location |
|---|---|
| UKB 2D IDEAL 0/1/2-voxel erosion, voxel QC and arithmetic mean PDFF | `src/liver_fat_spatial/ideal_pdff.py` |
| UKB 3D and WHUH two-voxel erosion | `src/liver_fat_spatial/erosion.py` |
| Voxelwise cubic-spline calibration | `src/liver_fat_spatial/calibration.py`, `config/calibration_model.json` |
| 3D mean FF, High-FF fraction, the P90-P10 span and segment deviations | `src/liver_fat_spatial/phenotypes.py` |
| FF variability and Segmental gradient | `src/liver_fat_spatial/phenotypes.py`, `config/residual_coefficients.csv` |
| Median segment atlas and adiposity summaries | `analysis/01_spatial_atlas.py` |
| NMR and Olink feature-wide associations | `analysis/02_omics_associations.R` |
| GO/Reactome enrichment templates | `analysis/03_pathway_enrichment.R` |
| Paired NMR-Olink MOFA | `analysis/03_mofa.R` |
| GWAS command and post-GWAS templates | `analysis/04_gwas_templates/` |
| Cox, spline, standardized-risk and overlap-weighted analyses | `analysis/05_clinical_associations.R` |
| Fivefold out-of-fold T2D prediction | `analysis/06_t2d_prediction.py` |
| Repeat-MRI and WHUH median aggregate analyses | `analysis/07_repeat_and_whuh.py` |

The repository starts from reconstructed FF/PDFF arrays, aligned masks or
analysis-ready de-identified tables. Reconstruction and segmentation use cited
third-party tools or pretrained models; their source code and weights are not
redistributed here.
