# Primary Cox models, standardized risk and simplified overlap weighting.

fit_per_sd_cox <- function(data, time, event, exposure, covariates) {
  stopifnot(requireNamespace("survival", quietly = TRUE))
  variables <- c(time, event, exposure, covariates)
  d <- data[stats::complete.cases(data[, variables, drop = FALSE]), variables, drop = FALSE]
  d[[exposure]] <- as.numeric(scale(d[[exposure]]))
  formula <- stats::as.formula(
    paste0("survival::Surv(", time, ", ", event, ") ~ ",
           paste(c(exposure, covariates), collapse = " + "))
  )
  survival::coxph(formula, data = d, ties = "efron", x = TRUE, y = TRUE)
}

fit_rcs_cox <- function(data, time, event, exposure, covariates,
                        knot_probabilities = c(0.05, 0.35, 0.65, 0.95)) {
  stopifnot(requireNamespace("survival", quietly = TRUE))
  stopifnot(requireNamespace("Hmisc", quietly = TRUE))
  variables <- c(time, event, exposure, covariates)
  d <- data[stats::complete.cases(data[, variables, drop = FALSE]), variables, drop = FALSE]
  knots <- unname(stats::quantile(d[[exposure]], knot_probabilities, type = 7))
  basis <- Hmisc::rcspline.eval(d[[exposure]], knots = knots, inclx = TRUE)
  basis_names <- paste0("rcs_", seq_len(ncol(basis)))
  colnames(basis) <- basis_names
  d <- cbind(d, basis)
  formula <- stats::as.formula(
    paste0("survival::Surv(", time, ", ", event, ") ~ ",
           paste(c(basis_names, covariates), collapse = " + "))
  )
  fit <- survival::coxph(formula, data = d, ties = "efron", x = TRUE, y = TRUE)
  structure(list(
    fit = fit, knots = knots, reference = stats::median(d[[exposure]]),
    exposure = exposure, basis_names = basis_names, covariates = covariates,
    model_data = d
  ), class = "liver_fat_rcs_cox")
}

standardized_rcs_risk <- function(model, exposure_values, horizon_years = 5) {
  stopifnot(inherits(model, "liver_fat_rcs_cox"))
  stopifnot(requireNamespace("Hmisc", quietly = TRUE))
  cumulative_hazard <- survival::basehaz(model$fit, centered = FALSE)
  eligible <- cumulative_hazard$time <= horizon_years
  h0 <- if (any(eligible)) max(cumulative_hazard$hazard[eligible]) else 0
  rows <- lapply(exposure_values, function(value) {
    new_data <- model$model_data
    basis <- Hmisc::rcspline.eval(
      rep(value, nrow(new_data)), knots = model$knots, inclx = TRUE
    )
    colnames(basis) <- model$basis_names
    new_data[, model$basis_names] <- basis
    linear_predictor <- stats::predict(model$fit, newdata = new_data,
                                       type = "lp", reference = "zero")
    risk <- 1 - exp(-h0 * exp(linear_predictor))
    data.frame(exposure_value = value, standardized_risk = mean(risk))
  })
  do.call(rbind, rows)
}

standardized_risk <- function(fit, data, exposure, values, horizon_years = 5) {
  rows <- lapply(values, function(value) {
    new_data <- data
    new_data[[exposure]] <- value
    curves <- survival::survfit(fit, newdata = new_data)
    survival_at_horizon <- summary(curves, times = horizon_years, extend = TRUE)$surv
    data.frame(exposure_value = value, standardized_risk = mean(1 - survival_at_horizon))
  })
  do.call(rbind, rows)
}

overlap_weights <- function(data, group, covariates) {
  formula <- stats::as.formula(paste(group, "~", paste(covariates, collapse = " + ")))
  propensity <- stats::predict(stats::glm(formula, data = data, family = stats::binomial()),
                               type = "response")
  treated <- as.numeric(data[[group]] == levels(factor(data[[group]]))[2])
  ifelse(treated == 1, 1 - propensity, propensity)
}

fit_overlap_weighted_cox <- function(data, time, event, group, covariates) {
  stopifnot(requireNamespace("survival", quietly = TRUE))
  variables <- c(time, event, group, covariates)
  d <- data[stats::complete.cases(data[, variables, drop = FALSE]), variables, drop = FALSE]
  d$overlap_weight <- overlap_weights(d, group, covariates)
  formula <- stats::as.formula(
    paste0("survival::Surv(", time, ", ", event, ") ~ ", group)
  )
  survival::coxph(formula, data = d, weights = overlap_weight,
                  robust = TRUE, ties = "efron")
}
