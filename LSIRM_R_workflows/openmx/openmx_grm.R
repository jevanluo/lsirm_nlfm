# Three-category graded-response LSIRM: a complete OpenMx workflow.
# Run from the directory containing this file, e.g. Rscript openmx_grm.R.
# This example expresses a logit likelihood in native OpenMx matrices/algebras.
# Its squares are determined by the two coordinate factors.

# 1. Load packages and read the same response data used in Mplus.
# Install missing packages once with install.packages(c("OpenMx","ggplot2","ggrepel","svglite")).
library(OpenMx)
library(ggplot2)
library(ggrepel)

raw <- read.table("data/va_grm.dat", header = FALSE)
item_names <- read.csv("data/item_names.csv")
person_id <- raw[[1]]
Y <- as.matrix(raw[, -1])
Y <- Y - 1L                         # Original categories 1,2,3 become 0,1,2.
N <- nrow(Y)
I <- ncol(Y)
stopifnot(N == 316L, I == 24L, !anyNA(Y), !anyDuplicated(person_id))
stopifnot(all(Y %in% 0:2))
output_dir <- "results/grm"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Repeated response patterns are weighted by their observed frequencies.
pattern_key <- apply(Y, 1, paste0, collapse = "")
pattern_id <- match(pattern_key, unique(pattern_key))
first_person <- match(unique(pattern_key), pattern_key)
patterns <- Y[first_person, , drop = FALSE]
frequency <- tabulate(pattern_id, nrow(patterns))
P <- nrow(patterns)

# 2. Obtain starting values from observed responses only.
# Residual PCA supplies two coordinate loading directions and a nonzero anchor.
proxy <- as.numeric(scale(rowMeans(Y)))
residuals <- scale(Y, center = TRUE, scale = FALSE)
residuals <- residuals - proxy %o% as.numeric(crossprod(proxy, residuals) / sum(proxy^2))
pca <- svd(residuals, nu = 0, nv = 2)
L_start <- sweep(pca$v[, 1:2, drop = FALSE], 2, pca$d[1:2] / sqrt(N), "*")
L_start <- L_start * 0.55 / sqrt(mean(L_start^2))
anchor <- which.max(rowSums(L_start^2))
anchor_direction <- L_start[anchor, ] / sqrt(sum(L_start[anchor, ]^2))
rotation <- cbind(anchor_direction, c(-anchor_direction[2], anchor_direction[1]))
L_start <- L_start %*% rotation
L_start[anchor, 2] <- 0

gamma_start <- 0.5
sd_alpha_start <- 1.1
cumulative1 <- (colSums(Y >= 1) + 0.5) / (N + 1)
b_start <- -qlogis(cumulative1) - gamma_start
cumulative2 <- (colSums(Y >= 2) + 0.5) / (N + 1)
gap_start <- -qlogis(cumulative2) + qlogis(cumulative1)

# 3. Define a three-dimensional standard-normal quadrature grid.
# T, Z1 and Z2 are independent N(0,1); alpha = SD(alpha)*T.
# Start with 11 points per dimension, then refine the same model with 31.
n_quad <- 11L
jacobi <- matrix(0, n_quad, n_quad)
jacobi[cbind(1:(n_quad - 1), 2:n_quad)] <- sqrt(1:(n_quad - 1))
eigen_grid <- eigen(jacobi + t(jacobi), symmetric = TRUE)
node_order <- order(eigen_grid$values)
node <- eigen_grid$values[node_order]
weight <- eigen_grid$vectors[1, node_order]^2
index <- as.matrix(expand.grid(rep(list(seq_len(n_quad)), 3)))
Theta <- matrix(node[index], ncol = 3)
weights <- apply(matrix(weight[index], ncol = 3), 1, prod)
Q <- nrow(Theta)
stopifnot(abs(sum(weights) - 1) < 1e-12)

# 4. Define the model and its constraints in OpenMx.
# One scalar gamma creates the same q = -gamma/2 for every coordinate/item.
# The anchor second linear loading is fixed at zero; the other 47 are free.
# All primary-trait loadings equal one after alpha = SD(alpha)*T is recovered.
loading_free <- matrix(TRUE, I, 2)
loading_free[anchor, 2] <- FALSE
loading_labels <- cbind(paste0("l1_", 1:I), paste0("l2_", 1:I))
loading_labels[anchor, 2] <- NA_character_
gradient_labels <- c("log_sd_alpha", "log_gamma", paste0("b", 1:I),
                     paste0("log_gap", 1:I),
                     paste0("l1_", 1:I), paste0("l2_", setdiff(1:I, anchor)))

model <- mxModel(
  "LSIRM_grm",
  mxMatrix("Full", 1, 1, free = TRUE, values = log(sd_alpha_start),
           labels = "log_sd_alpha", lbound = log(0.1), ubound = log(4), name = "LogSD"),
  mxMatrix("Full", 1, 1, free = TRUE, values = log(gamma_start),
           labels = "log_gamma", lbound = log(0.01), ubound = log(5), name = "LogGamma"),
  mxMatrix("Full", 1, I, free = TRUE, values = b_start,
           labels = paste0("b", 1:I), lbound = -8, ubound = 8, name = "BFirst"),
  mxMatrix("Full", I, 2, free = loading_free, values = L_start,
           labels = loading_labels, lbound = -6, ubound = 6, name = "L"),
  mxMatrix("Full", 1, I, free = TRUE, values = log(gap_start),
           labels = paste0("log_gap", 1:I), lbound = log(0.05), ubound = log(8), name = "LogGap"),
  mxMatrix("Full", Q, 1, values = Theta[, 1], name = "TNodes"),
  mxMatrix("Full", Q, 2, values = Theta[, 2:3], name = "Z"),
  mxMatrix("Full", Q, 1, values = rowSums(Theta[, 2:3]^2), name = "ZSquare"),
  mxMatrix("Full", Q, 1, values = weights, name = "Weights"),
  mxMatrix("Full", Q, 1, values = 1, name = "OneQ"),
  mxMatrix("Full", 1, I, values = 1, name = "OneI"),
  mxMatrix("Full", 1, P, values = 1, name = "OneP"),
  mxMatrix("Full", 1, P, values = frequency, name = "Counts"),
  mxMatrix("Full", P, I, values = 1 * (patterns == 0), name = "Y0"),
  mxMatrix("Full", P, I, values = 1 * (patterns == 1), name = "Y1"),
  mxMatrix("Full", P, I, values = 1 * (patterns == 2), name = "Y2"),
  mxMatrix("Full", I, I - 1, values = diag(I)[, -anchor], name = "SecondSelector"),
  mxAlgebra((TNodes %*% exp(LogSD)) %*% OneI + Z %*% t(L) -
            0.5 * (ZSquare %*% exp(LogGamma)) %*% OneI, name = "Base"),
  mxAlgebra(Base - OneQ %*% BFirst, name = "A"),
  mxAlgebra(1 / (1 + exp(-A)), name = "S1"),
  mxAlgebra(-log(1 + exp(A)), name = "LogP0"),
  mxAlgebra(exp(LogGap), name = "Gap"),
  mxAlgebra(A - OneQ %*% Gap, name = "B"),
  mxAlgebra(1 / (1 + exp(-B)), name = "S2"),
  mxAlgebra(-log(1 + exp(-A)) - log(1 + exp(B)) +
            OneQ %*% log(1 - exp(-Gap)), name = "LogP1"),
  mxAlgebra(-log(1 + exp(-B)), name = "LogP2"),
  mxAlgebra(LogP0 %*% t(Y0) + LogP1 %*% t(Y1) + LogP2 %*% t(Y2), name = "ConditionalLL"),
  mxAlgebra(t(Weights) %*% exp(ConditionalLL), name = "PatternProb"),
  mxAlgebra(-2 * sum(Counts * log(PatternProb)), name = "Minus2LL"),

  # Native analytic derivatives keep this example practical to estimate.
  mxAlgebra(((Weights %*% OneP) * exp(ConditionalLL)) / (OneQ %*% PatternProb) *
            (OneQ %*% Counts), name = "PosteriorCount"),
  mxAlgebra(PosteriorCount %*% Y0, name = "C0"),
  mxAlgebra(PosteriorCount %*% Y1, name = "C1"),
  mxAlgebra(PosteriorCount %*% Y2, name = "C2"),
  mxAlgebra(-C0 * S1 + C1 * (1 - S1 - S2) + C2 * (1 - S2), name = "RA"),
  mxAlgebra(C1 * (S2 + OneQ %*% (1 / (exp(Gap) - 1))) - C2 * (1 - S2), name = "RD"),
  mxAlgebra(-2 * (t(OneQ) %*% RD) * Gap, name = "GGap"),
  mxAlgebra(-2 * sum(RA * ((TNodes %*% exp(LogSD)) %*% OneI)), name = "GSD"),
  mxAlgebra(-2 * sum(RA * (-0.5 * (ZSquare %*% exp(LogGamma)) %*% OneI)), name = "GGamma"),
  mxAlgebra(2 * t(OneQ) %*% RA, name = "GFirst"),
  mxAlgebra(-2 * t(Z) %*% RA, name = "GLoading"),
  mxAlgebra(GLoading[1, ], name = "GL1"),
  mxAlgebra(GLoading[2, ] %*% SecondSelector, name = "GL2"),
  mxAlgebra(cbind(GSD, GGamma, GFirst, GGap, GL1, GL2), name = "Gradient",
            dimnames = list(NULL, gradient_labels)),
  mxFitFunctionAlgebra("Minus2LL", gradient = "Gradient", numObs = N),
  mxComputeGradientDescent(engine = "SLSQP")
)
model <- mxOption(model, "Number of Threads", 1)
model <- mxOption(model, "Major iterations", 500)
model <- mxOption(model, "Calculate Hessian", "No")
model <- mxOption(model, "Standard Errors", "No")

# 5. Fit, then refine numerical integration at the fitted parameter values.
started <- proc.time()[["elapsed"]]
fit <- mxRun(model, silent = TRUE)
cat("Coarse fit status:", fit$output$status$code, "
")

n_quad <- 31L
jacobi <- matrix(0, n_quad, n_quad)
jacobi[cbind(1:(n_quad - 1), 2:n_quad)] <- sqrt(1:(n_quad - 1))
eigen_grid <- eigen(jacobi + t(jacobi), symmetric = TRUE)
node_order <- order(eigen_grid$values)
node <- eigen_grid$values[node_order]
weight <- eigen_grid$vectors[1, node_order]^2
index <- as.matrix(expand.grid(rep(list(seq_len(n_quad)), 3)))
Theta <- matrix(node[index], ncol = 3)
weights <- apply(matrix(weight[index], ncol = 3), 1, prod)
Q <- nrow(Theta)
fit <- mxModel(fit,
  mxMatrix("Full", Q, 1, values = Theta[, 1], name = "TNodes"),
  mxMatrix("Full", Q, 2, values = Theta[, 2:3], name = "Z"),
  mxMatrix("Full", Q, 1, values = rowSums(Theta[, 2:3]^2), name = "ZSquare"),
  mxMatrix("Full", Q, 1, values = weights, name = "Weights"),
  mxMatrix("Full", Q, 1, values = 1, name = "OneQ")
)
fit <- mxRun(fit, silent = TRUE)
elapsed_seconds <- proc.time()[["elapsed"]] - started
print(summary(fit))
stopifnot(fit$output$status$code %in% c(0, 1))

# 6. Read the factor-model results and recover the LSIRM parameters.
sd_alpha <- exp(as.numeric(mxEval(LogSD, fit)))
variance_alpha <- sd_alpha^2
gamma <- exp(as.numeric(mxEval(LogGamma, fit)))
q <- -gamma / 2
L <- mxEval(L, fit)
b1 <- as.vector(mxEval(BFirst, fit))
b2 <- b1 + as.vector(mxEval(Gap, fit))

# Reflections select a reporting orientation and leave every distance unchanged.
signs <- c(1, 1)
if (L[anchor, 1] < 0) signs[1] <- -1
if (L[which.max(abs(L[, 2])), 2] < 0) signs[2] <- -1
L <- sweep(L, 2, signs, "*")
W <- L / gamma
threshold_adjustment <- rowSums(L^2) / (2 * gamma)
beta1 <- b1 - threshold_adjustment
item_parameters <- data.frame(item = 1:I, item_name = item_names$item_name,
  lambda1 = L[, 1], lambda2 = L[, 2], w1 = W[, 1], w2 = W[, 2],
  factor_b1 = b1, baseline_beta1 = beta1)
item_parameters$factor_b2 <- b2
item_parameters$baseline_beta2 <- b2 - threshold_adjustment
stopifnot(abs(L[anchor, 2]) < 1e-12, gamma > 0)

# Verify the distance and factor predictors at several person positions.
probe_z <- rbind(c(0, 0), c(0.8, -0.5), c(-1.2, 0.3))
predictor_error <- 0
for (i in 1:I) {
  factor_predictor <- -b1[i] + as.vector(probe_z %*% L[i, ]) + q * rowSums(probe_z^2)
  distance_predictor <- -beta1[i] - gamma / 2 * rowSums(sweep(probe_z, 2, W[i, ], "-")^2)
  predictor_error <- max(predictor_error, abs(factor_predictor - distance_predictor))
}
stopifnot(predictor_error < 1e-8)

# 7. Obtain EAP scores and conditional score standard errors on the same grid.
log_joint <- sweep(mxEval(ConditionalLL, fit), 1, log(weights), "+")
column_max <- apply(log_joint, 2, max)
posterior_mass <- exp(sweep(log_joint, 2, column_max, "-"))
posterior_total <- colSums(posterior_mass)
posterior <- sweep(posterior_mass, 2, posterior_total, "/")
pattern_means <- t(posterior) %*% Theta
pattern_seconds <- t(posterior) %*% (Theta^2)
pattern_se <- sqrt(pmax(pattern_seconds - pattern_means^2, 0))
person_means <- pattern_means[pattern_id, , drop = FALSE]
person_se <- pattern_se[pattern_id, , drop = FALSE]
alpha <- sd_alpha * person_means[, 1]
Z <- sweep(person_means[, 2:3, drop = FALSE], 2, signs, "*")
person_scores <- data.frame(pid = person_id, alpha = alpha,
  alpha_se = sd_alpha * person_se[, 1], z1 = Z[, 1], z2 = Z[, 2],
  z1_se = person_se[, 2], z2_se = person_se[, 3])
log_likelihood <- sum(frequency * (column_max + log(posterior_total)))
native_log_likelihood <- -as.numeric(mxEval(Minus2LL, fit)) / 2
stopifnot(abs(log_likelihood - native_log_likelihood) < 1e-7)

n_parameters <- length(omxGetParameters(fit))
stopifnot(n_parameters == 97L)
fit_summary <- data.frame(N = N, I = I, D = 2, link = "logit",
  gamma = gamma, q = q, variance_alpha = variance_alpha,
  free_parameters = n_parameters, log_likelihood = log_likelihood,
  AIC = -2 * log_likelihood + 2 * n_parameters,
  BIC = -2 * log_likelihood + log(N) * n_parameters,
  quadrature_points_per_dimension = n_quad, anchor_item = anchor,
  status = fit$output$status$code, elapsed_seconds = elapsed_seconds,
  predictor_error = predictor_error,
  likelihood_check_error = abs(log_likelihood - native_log_likelihood))
print(fit_summary)
write.csv(item_parameters, file.path(output_dir, "item_parameters.csv"), row.names = FALSE)
write.csv(person_scores, file.path(output_dir, "person_scores.csv"), row.names = FALSE)
write.csv(fit_summary, file.path(output_dir, "fit_summary.csv"), row.names = FALSE)
write.csv(data.frame(parameter = names(omxGetParameters(fit)),
  estimate = as.numeric(omxGetParameters(fit))),
  file.path(output_dir, "native_parameters.csv"), row.names = FALSE)
# The full native fit remains in memory as fit; a compact saved record avoids its large grid caches.
saveRDS(list(parameters = omxGetParameters(fit), status = fit$output$status,
  summary = fit_summary, orientation_signs = signs), file.path(output_dir, "fit_record.rds"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

# 8. Draw the interaction map: all persons and all items.
item_parameters$behavior <- sub(".*(Curse|Scold|Shout)$", "\\1", item_parameters$item_name)
map <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.25, color = "#DDDDDD") +
  geom_vline(xintercept = 0, linewidth = 0.25, color = "#DDDDDD") +
  geom_point(data = person_scores, aes(z1, z2), color = "#737A80", alpha = 0.35, size = 1) +
  geom_point(data = item_parameters, aes(w1, w2, color = behavior, shape = behavior), size = 2.5) +
  geom_text_repel(data = item_parameters, aes(w1, w2, label = item),
    seed = 20261202, family = "Arial", size = 3, max.overlaps = Inf,
    min.segment.length = 0, box.padding = 0.3, segment.size = 0.25) +
  scale_color_manual(values = c(Curse = "#B85C24", Scold = "#18836B", Shout = "#2875A3")) +
  scale_shape_manual(values = c(Curse = 16, Scold = 17, Shout = 15)) +
  coord_equal() + labs(x = "Coordinate 1", y = "Coordinate 2", color = "Behavior", shape = "Behavior") +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(legend.position = "bottom")
if (interactive()) print(map)
cairo_pdf(file.path(output_dir, "interaction_map.pdf"), width = 7, height = 6, family = "Arial")
print(map)
dev.off()
svglite::svglite(file.path(output_dir, "interaction_map.svg"), width = 7, height = 6)
print(map)
dev.off()
png(file.path(output_dir, "interaction_map.png"), width = 7, height = 6,
    units = "in", res = 300, type = "cairo", family = "Arial")
print(map)
dev.off()

cat("Finished. Results are in", output_dir, "\n")
