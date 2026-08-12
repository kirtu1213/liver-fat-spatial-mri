# GWAS templates

The manuscript used REGENIE for rank-inverse-normalized MRI phenotypes in
unrelated participants of European genetic ancestry. Autosomal biallelic
variants required MAF >= 0.01 and INFO >= 0.8. Replace bracketed inputs with
approved local files; do not place governed paths in version control.

```bash
regenie --step 2 \
  --bgen [IMPUTED_BGEN] --sample [SAMPLE_FILE] \
  --phenoFile [PHENOTYPE_FILE] --phenoCol [PHENOTYPE] \
  --covarFile [COVARIATE_FILE] --covarColList [COVARIATES] \
  --pred [STEP1_PREDICTIONS] --bsize 400 \
  --apply-rint --minINFO 0.8 --out [OUTPUT_PREFIX]
```

MAGMA gene tests used 18,164 tested genes and Bonferroni P < 2.75e-6. LDSC,
regional fine-mapping and colocalization require ancestry-matched reference LD
and are run in their respective upstream software.
