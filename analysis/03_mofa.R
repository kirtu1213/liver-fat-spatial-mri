# Paired NMR-Olink MOFA model used for the five latent factors.

median_impute_and_scale <- function(x) {
  x <- as.matrix(x)
  for (j in seq_len(ncol(x))) {
    missing <- is.na(x[, j])
    if (any(missing)) x[missing, j] <- stats::median(x[, j], na.rm = TRUE)
  }
  scale(x)
}

fit_paired_mofa <- function(nmr, olink, output_hdf5, seed = 20260611L,
                            num_factors = 5L, maxiter = 120L) {
  if (!requireNamespace("MOFA2", quietly = TRUE)) {
    stop("Install the Bioconductor package 'MOFA2' to fit the paired model")
  }
  views <- list(
    NMR = median_impute_and_scale(nmr),
    Olink = median_impute_and_scale(olink)
  )
  model <- MOFA2::create_mofa(views)
  data_options <- MOFA2::get_default_data_options(model)
  model_options <- MOFA2::get_default_model_options(model)
  model_options$num_factors <- as.integer(num_factors)
  training_options <- MOFA2::get_default_training_options(model)
  training_options$seed <- as.integer(seed)
  training_options$maxiter <- as.integer(maxiter)
  training_options$convergence_mode <- "fast"
  model <- MOFA2::prepare_mofa(
    model,
    data_options = data_options,
    model_options = model_options,
    training_options = training_options
  )
  MOFA2::run_mofa(model, outfile = output_hdf5, use_basilisk = FALSE)
}
