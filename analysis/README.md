# Principal analysis scripts

These scripts operate on de-identified analysis-ready tables. They do not
extract UK Biobank or WHUH data and do not contain participant-level examples.

| Script | Principal use |
|---|---|
| `01_spatial_atlas.py` | Median S1-S8 deviations and interquartile summaries |
| `02_omics_associations.R` | Standardized NMR/Olink feature-wide models and FDR |
| `03_pathway_enrichment.R` | Direction-specific over-representation and ranked enrichment |
| `03_mofa.R` | Paired NMR-Olink five-factor MOFA model |
| `04_gwas_templates/` | REGENIE command template and QQ/lambda summary |
| `05_clinical_associations.R` | Cox models, spline curves, standardized risk and overlap weighting |
| `06_t2d_prediction.py` | Fivefold OOF prediction and paired bootstrap AUC |
| `07_repeat_and_whuh.py` | Repeat-MRI change models and median cross-cohort segment agreement |

Column contracts are documented at the top of each script. Actual identifiers,
images, masks, molecular measurements and outcomes remain in governed research
environments.
