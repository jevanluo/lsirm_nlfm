# Binary logit LSIRM
# Install missing dependencies once: install.packages(c("factorana", "maxLik", "Rcpp", "ggplot2", "ggrepel", "ragg", "svglite", "jsonlite"))
# Run from the directory containing this file and its data/ folder.
# 1. Load packages and read the same observed responses used by Mplus.
library(factorana)
library(maxLik)
library(ggplot2)
library(ggrepel)

raw_data <- read.table("data/va_binary.dat", header = FALSE)
item_names <- read.csv("data/item_names.csv")
person_id <- raw_data[[1]]
Y <- as.matrix(raw_data[, -1])
# Binary responses are 0/1 here; factorana logit uses choice labels 1/2.
N <- nrow(Y)
I <- ncol(Y)
stopifnot(N == 316, I == 24, !anyNA(Y), !anyDuplicated(person_id), all(Y %in% 0:1))
output_dir <- "results/binary_logit"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Define three independent factors: alpha, u1 and u2.
# u1,u2 have common variance gamma. Their square coefficients are fixed at -0.5.
# Thus z=u/sqrt(gamma), w=v/sqrt(gamma), and lambda=sqrt(gamma)*v.
# The primary loading is fixed at 1; its variance is freely estimated.
# This fixes the scale through quadratic coefficients instead of coordinate variances.
model_data <- as.data.frame(Y + 1L)
names(model_data) <- paste0("y", seq_len(I))

model_data$intercept <- 1
factor_model <- define_factor_model(n_factors = 3L, factor_structure = "independent")

# Starting values use only the observed responses and residual PCA.
trait_proxy <- as.numeric(scale(rowMeans(Y)))
residuals <- scale(Y, center = TRUE, scale = FALSE)
residuals <- residuals - trait_proxy %o% as.numeric(crossprod(trait_proxy, residuals) / sum(trait_proxy^2))
pca <- svd(residuals, nu = 0, nv = 2)
initial_lambda <- sweep(pca$v[, 1:2, drop = FALSE], 2, pca$d[1:2] / sqrt(N), "*")
initial_lambda <- initial_lambda * 0.55 / sqrt(mean(initial_lambda^2))
anchor <- which.max(rowSums(initial_lambda^2))
anchor_direction <- initial_lambda[anchor, ] / sqrt(sum(initial_lambda[anchor, ]^2))
initial_lambda <- initial_lambda %*% cbind(anchor_direction, c(-anchor_direction[2], anchor_direction[1]))
initial_lambda[anchor, 2] <- 0
initial_gamma <- 0.5
initial_v <- initial_lambda / sqrt(initial_gamma)
initial_b1 <- -qlogis((colSums(Y == 1) + 0.5) / (N + 1)) - initial_gamma

components <- vector("list", I)
for (i in seq_len(I)) {
  components[[i]] <- define_model_component(
    name = paste0("y", i), data = model_data, outcome = paste0("y", i),
    factor = factor_model, covariates = "intercept",
    model_type = "logit", num_choices = 2L,
    loading_normalization = c(1, NA_real_, if (i == anchor) 0 else NA_real_),
    factor_spec = "quadratic"
  )
}
model_system <- define_model_system(components, factor_model)
# Obtain the native parameter layout, then replace every coefficient by the data-based start.
full_parameters <- initialize_parameters(model_system, model_data, verbose = FALSE)$init_params
full_parameters[c("factor_var_1", "factor_var_2", "factor_var_3")] <- c(1.21, initial_gamma, initial_gamma)
for (i in seq_len(I)) {
  prefix <- paste0("y", i)
  full_parameters[paste0(prefix, "_loading_2")] <- initial_v[i, 1]
  if (i != anchor) full_parameters[paste0(prefix, "_loading_3")] <- initial_v[i, 2]
  full_parameters[paste0(prefix, "_loading_quad_1")] <- 0
  full_parameters[paste0(prefix, "_loading_quad_2")] <- -0.5
  full_parameters[paste0(prefix, "_loading_quad_3")] <- -0.5
  full_parameters[paste0(prefix, "_intercept")] <- -initial_b1[i]
}

# 3. Define constraints in the native likelihood.
# The native factor-variance equality is recognized in factorana 1.7.1.
# Quadratic terms are fixed with the package's exposed C++ constraint setter.
# This avoids its separate quadratic-loading equality-map limitation.
model_system <- define_model_system(components, factor_model,
  equality_constraints = list(c("factor_var_2", "factor_var_3")))
fixed_native <- grepl("_loading_quad_", names(full_parameters))
# Keep the tied variance-3 input slot in the native score vector so its score
# contributes to the shared variance. The likelihood copies variance 2 into 3;
# maxLik excludes the unused third input slot with fixed=tied_input_slot below.
# This is native gradient bookkeeping, not another estimated variance.
free_names <- names(full_parameters)[!fixed_native]
tied_input_slot <- match("factor_var_3", free_names)
stopifnot(tied_input_slot == 3L, sum(!fixed_native) - 1L == 73L)

# 4. Fit: coarse quadrature followed by a finer native likelihood.
# maxLik uses factorana's existing scalar likelihood and score-matrix functions.
# No likelihood, gradient, helper or callback is defined in this script.
quadrature_points <- c(7L, 15L)
maximum_iterations <- 250L
stage_summary <- data.frame()
for (n_quad in quadrature_points) {
  cat("Fitting binary_logit with", n_quad, "points per dimension\n")
  native_pointer <- initialize_factor_model_cpp(model_system, data.matrix(model_data), n_quad, full_parameters)
  module <- Rcpp::Module("factorana_module", PACKAGE = "factorana")
  # Accessing the class registers its Rcpp reference-class methods.
  factor_model_class <- module$FactorModel
  native_model <- methods::new("Rcpp_FactorModel", .object_pointer = native_pointer)
  native_model$SetParameterConstraintsWithValues(fixed_native, as.numeric(full_parameters))
  start <- extract_free_params_cpp(native_pointer, full_parameters)
  names(start) <- free_names
  # Native vector has one tied placeholder; the optimizer estimates 73L values.
  stopifnot(get_parameter_info_cpp(native_pointer)$n_param_free == 73L + 1L)
  lower <- rep(-12, length(start)); upper <- rep(12, length(start))
  lower[1:3] <- c(0.01, 0.01, 0.01)
  upper[1:3] <- c(16, 5, 5)

  # Box bounds expressed as native maxLik linear inequalities A %*% theta + B > 0.
  inequality_A <- rbind(diag(length(start)), -diag(length(start)))
  inequality_B <- c(-lower, upper)
  fit <- maxLik::maxLik(
    logLik = factorana::evaluate_loglik_only_cpp,
    grad = factorana::evaluate_obs_scores_cpp,
    start = start, fm_ptr = native_pointer, fixed = tied_input_slot,
    method = "BFGS", constraints = list(ineqA = inequality_A, ineqB = inequality_B),
    control = list(iterlim = maximum_iterations, reltol = 1e-8, printLevel = 1),
    finalHessian = FALSE
  )
  full_parameters[!fixed_native] <- coef(fit)
  full_parameters["factor_var_3"] <- full_parameters["factor_var_2"]
  native_log_likelihood <- evaluate_loglik_only_cpp(native_pointer, coef(fit))
  stage_summary <- rbind(stage_summary, data.frame(points = n_quad,
    log_likelihood = native_log_likelihood, code = fit$code,
    message = fit$message, optimizer_parameters = sum(!fit$fixed)))
  print(tail(stage_summary, 1))
  write.csv(stage_summary, file.path(output_dir, "integration_stages.csv"), row.names = FALSE)
}
if (fit$code != 0) warning("The optimizer did not report successful convergence; inspect integration_stages.csv.")

# 5. Read the estimated parameters and recover the canonical LSIRM scale.
gamma <- unname(full_parameters["factor_var_2"])
variance_alpha <- unname(full_parameters["factor_var_1"])
native_v <- matrix(0, I, 2)
factor_b1 <- numeric(I)

for (i in seq_len(I)) {
  native_v[i, 1] <- full_parameters[paste0("y", i, "_loading_2")]
  if (i != anchor) native_v[i, 2] <- full_parameters[paste0("y", i, "_loading_3")]
  factor_b1[i] <- -full_parameters[paste0("y", i, "_intercept")]
}
# Apply only reporting reflections; these leave every distance unchanged.
orientation <- c(ifelse(native_v[anchor, 1] >= 0, 1, -1), 1)
if (native_v[which.max(abs(native_v[, 2])), 2] < 0) orientation[2] <- -1
native_v <- sweep(native_v, 2, orientation, "*")
lambda <- sqrt(gamma) * native_v
item_positions <- native_v / sqrt(gamma)
baseline_beta1 <- factor_b1 - rowSums(native_v^2) / 2
items <- data.frame(item = seq_len(I), item_name = item_names$item_name,
  native_v1 = native_v[, 1], native_v2 = native_v[, 2],
  lambda1 = lambda[, 1], lambda2 = lambda[, 2],
  w1 = item_positions[, 1], w2 = item_positions[, 2],
  factor_b1 = factor_b1, baseline_beta1 = baseline_beta1)

stopifnot(gamma > 0, full_parameters["factor_var_3"] == gamma,
  all(full_parameters[grepl("_loading_quad_1$", names(full_parameters))] == 0),
  all(full_parameters[grepl("_loading_quad_[23]$", names(full_parameters))] == -0.5))

# 6. Compute person EAP scores inline under the fitted native response model.
# Native factors are alpha,u1,u2; unit-coordinate scores are z=u/sqrt(gamma).
hermite <- gauss_hermite_quadrature(tail(quadrature_points, 1))
normal_nodes <- sqrt(2) * hermite$nodes
normal_weights <- hermite$weights / sqrt(pi)
node_index <- as.matrix(expand.grid(rep(list(seq_along(normal_nodes)), 3)))
standard_grid <- matrix(normal_nodes[node_index], ncol = 3)
grid_weight <- apply(matrix(normal_weights[node_index], ncol = 3), 1, prod)
latent_grid <- sweep(standard_grid, 2, sqrt(c(variance_alpha, gamma, gamma)), "*")
# Use the same reporting reflections for both native item and person coordinates.
latent_grid[, 2:3] <- sweep(latent_grid[, 2:3, drop = FALSE], 2, orientation, "*")
base_predictor <- latent_grid[, 1] + latent_grid[, 2:3, drop = FALSE] %*% t(native_v) -
  0.5 * rowSums(latent_grid[, 2:3, drop = FALSE]^2)
A <- sweep(base_predictor, 2, factor_b1, "-")
log_p0 <- -pmax(A, 0) - log1p(exp(-abs(A)))
log_p1 <- -pmax(-A, 0) - log1p(exp(-abs(A)))
score_mean <- score_se <- matrix(0, N, 3)
person_log_likelihood <- numeric(N)
for (j in seq_len(N)) {
  joint <- log(grid_weight)
  for (i in seq_len(I)) {
    if (Y[j, i] == 0) joint <- joint + log_p0[, i] else joint <- joint + log_p1[, i]
  }
  maximum_log <- max(joint)
  mass <- exp(joint - maximum_log)
  posterior <- mass / sum(mass)
  score_mean[j, ] <- colSums(latent_grid * posterior)
  score_se[j, ] <- sqrt(pmax(colSums(latent_grid^2 * posterior) - score_mean[j, ]^2, 0))
  person_log_likelihood[j] <- maximum_log + log(sum(mass))
}
stopifnot(abs(sum(person_log_likelihood) - native_log_likelihood) < 2e-5)
persons <- data.frame(pid = person_id, alpha = score_mean[, 1], alpha_se = score_se[, 1],
  native_u1 = score_mean[, 2], native_u2 = score_mean[, 3],
  z1 = score_mean[, 2] / sqrt(gamma), z2 = score_mean[, 3] / sqrt(gamma),
  z1_se = score_se[, 2] / sqrt(gamma), z2_se = score_se[, 3] / sqrt(gamma))
fit_summary <- data.frame(software = "factorana", version = as.character(packageVersion("factorana")),
  response_format = "binary", link = "logit", N = N, I = I, dimension = 2,
  gamma = gamma, variance_alpha = variance_alpha,
  native_quadratic_coefficient = -0.5, canonical_quadratic_coefficient = -gamma / 2,
  free_parameters = 73L, log_likelihood = native_log_likelihood,
  AIC = 2 * 73L - 2 * native_log_likelihood,
  BIC = log(N) * 73L - 2 * native_log_likelihood,
  quadrature_points = tail(quadrature_points, 1), anchor = anchor,
  optimizer_code = fit$code, optimizer_message = fit$message,
  independent_likelihood_error = abs(sum(person_log_likelihood) - native_log_likelihood))
write.csv(items, file.path(output_dir, "item_parameters.csv"), row.names = FALSE)
write.csv(persons, file.path(output_dir, "person_scores.csv"), row.names = FALSE)
write.csv(fit_summary, file.path(output_dir, "fit_summary.csv"), row.names = FALSE)
write.csv(data.frame(parameter = names(full_parameters), estimate = full_parameters),
  file.path(output_dir, "native_parameters.csv"), row.names = FALSE)
# This records the actual maxLik fit and native model specification; it is not an estimate_model_rcpp result.
saveRDS(list(optimizer_fit = fit, native_model_system = model_system,
  native_parameters = full_parameters, fixed_native = fixed_native,
  optimizer_fixed_slot = tied_input_slot, orientation = orientation, summary = fit_summary),
  file.path(output_dir, "fit.rds"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
print(fit_summary)

# 7. Make the interaction map from the recovered unit-coordinate positions.
items$behavior <- sub(".*(Curse|Scold|Shout)$", "\\1", items$item_name)
interaction_map <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.25, color = "grey88") +
  geom_vline(xintercept = 0, linewidth = 0.25, color = "grey88") +
  geom_point(data = persons, aes(z1, z2), color = "grey55", alpha = 0.45, size = 0.9) +
  geom_point(data = items, aes(w1, w2, color = behavior, shape = behavior), size = 2.5) +
  geom_text_repel(data = items, aes(w1, w2, label = item), size = 3,
    seed = 20261202, max.overlaps = Inf, min.segment.length = 0,
    box.padding = 0.2, point.padding = 0.15, segment.size = 0.25) +
  scale_color_manual(values = c(Curse = "#B85C24", Scold = "#18836B", Shout = "#2875A3")) +
  scale_shape_manual(values = c(Curse = 16, Scold = 17, Shout = 15)) +
  coord_equal() + labs(x = "Coordinate 1", y = "Coordinate 2", color = NULL, shape = NULL,
    title = "Binary logit LSIRM: factorana") + theme_classic(base_size = 10, base_family = "Arial") +
  theme(legend.position = "bottom", axis.text = element_text(size = 9),
    plot.title = element_text(size = 11, face = "bold"))
if (interactive()) print(interaction_map)
grDevices::cairo_pdf(file.path(output_dir, "interaction_map.pdf"), width = 7, height = 5.5, family = "Arial")
print(interaction_map)
invisible(dev.off())
svglite::svglite(file.path(output_dir, "interaction_map.svg"), width = 7, height = 5.5)
print(interaction_map)
invisible(dev.off())
ragg::agg_png(file.path(output_dir, "interaction_map.png"), width = 7, height = 5.5, units = "in", res = 300)
print(interaction_map)
invisible(dev.off())
