# Standardized feature-wide NMR and Olink association models.
# Input is one row per participant with phenotype, feature and covariate columns.

zscore <- function(x) as.numeric(scale(x))

fit_featurewide <- function(data, phenotypes, features, covariates,
                            platform_covariates = character()) {
  stopifnot(all(c(phenotypes, features, covariates, platform_covariates) %in% names(data)))
  rows <- list()
  k <- 1L
  for (phenotype in phenotypes) {
    for (feature in features) {
      variables <- unique(c(phenotype, feature, covariates, platform_covariates))
      model_data <- data[stats::complete.cases(data[, variables, drop = FALSE]), variables, drop = FALSE]
      if (nrow(model_data) < 50L || length(unique(model_data[[feature]])) < 2L) next
      model_data[[phenotype]] <- zscore(model_data[[phenotype]])
      model_data[[feature]] <- zscore(model_data[[feature]])
      rhs <- paste(c(phenotype, covariates, platform_covariates), collapse = " + ")
      fit <- stats::lm(stats::as.formula(paste(feature, "~", rhs)), data = model_data)
      estimate <- summary(fit)$coefficients[phenotype, ]
      rows[[k]] <- data.frame(
        phenotype = phenotype, feature = feature, n = nrow(model_data),
        beta = unname(estimate["Estimate"]), se = unname(estimate["Std. Error"]),
        p = unname(estimate["Pr(>|t|)"]), stringsAsFactors = FALSE
      )
      k <- k + 1L
    }
  }
  result <- do.call(rbind, rows)
  if (is.null(result)) return(data.frame())
  result$fdr <- ave(result$p, result$phenotype, FUN = function(x) p.adjust(x, method = "BH"))
  result$direction <- ifelse(result$beta >= 0, "positive", "negative")
  result
}
