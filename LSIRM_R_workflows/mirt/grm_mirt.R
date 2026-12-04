# mirt：graded-response LSIRM workflow.
# Set the working directory to this folder before running the whole script.
# The response link is logistic. The two squared factors are deterministic products.
# Install mirt, ggplot2, ggrepel and svglite once if they are not already installed.

library(mirt)
library(ggplot2)
library(ggrepel)

# 1. Read the same Verbal Aggression responses used by the Mplus example.
raw_data <- read.table("data/va_grm.dat", header = FALSE)
item_names <- read.csv("data/item_names.csv")
person_id <- raw_data[[1]]
responses <- as.matrix(raw_data[, -1])
# mirt uses categories 0/1/2; the supplied Mplus data use 1/2/3.
responses <- responses - 1L
colnames(responses) <- paste0("y", 1:24)
N <- nrow(responses)
I <- ncol(responses)
stopifnot(N == 316, I == 24, !anyNA(responses), all(responses %in% 0:2))
output_directory <- "results/grm"
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

# 2. Obtain starting values from the observed responses only.
# A residual principal-component configuration supplies a reproducible orientation.
trait_proxy <- as.numeric(scale(rowMeans(responses)))
residual_responses <- scale(responses, center = TRUE, scale = FALSE)
residual_responses <- residual_responses - trait_proxy %o%
  as.numeric(crossprod(trait_proxy, residual_responses) / sum(trait_proxy^2))
residual_svd <- svd(residual_responses, nu = 0, nv = 2)
loading_start <- sweep(residual_svd$v, 2, residual_svd$d[1:2] / sqrt(N), "*")
loading_start <- loading_start * 0.55 / sqrt(mean(loading_start^2))
anchor_item <- which.max(rowSums(loading_start^2))
anchor_direction <- loading_start[anchor_item, ] / sqrt(sum(loading_start[anchor_item, ]^2))
rotation_start <- cbind(anchor_direction, c(-anchor_direction[2], anchor_direction[1]))
loading_start <- loading_start %*% rotation_start
loading_start[anchor_item, 2] <- 0
cumulative_start1 <- (colSums(responses >= 1) + 0.5) / (N + 1)
cumulative_start2 <- (colSums(responses >= 2) + 0.5) / (N + 1)
threshold_start1 <- -qlogis(cumulative_start1) - 0.5
threshold_start2 <- -qlogis(cumulative_start2) - 0.5

# 3. Define the nonlinear factor model using native mirt product syntax.
# T, Z1 and Z2 are the three independent N(0,1) base factors.
# One common loading a on T estimates the primary-trait scale: alpha = a*T.
model <- mirt.model("
  T = 1-24
  Z1 = 1-24
  Z2 = 1-24
  (Z1*Z1) = 1-24
  (Z2*Z2) = 1-24
")
parameters <- mirt(responses, model, itemtype = "graded", pars = "values", verbose = FALSE)

# 4. Set starting values, bounds, fixed parameters and equality constraints.
# a4 and a5 are the loadings on Z1^2 and Z2^2. All 48 share q < 0.
# gamma = -2*q; the bounds used here give 0.01 <= gamma <= 5.
parameters$value[parameters$name == "a1"] <- 1.1
parameters$lbound[parameters$name == "a1"] <- 0.1
parameters$ubound[parameters$name == "a1"] <- 4
parameters$value[parameters$name %in% c("a4", "a5")] <- -0.25
parameters$lbound[parameters$name %in% c("a4", "a5")] <- -2.5
parameters$ubound[parameters$name %in% c("a4", "a5")] <- -0.005
for (i in 1:I) {
  item_rows <- parameters$item == paste0("y", i)
  parameters$value[item_rows & parameters$name == "a2"] <- loading_start[i, 1]
  parameters$value[item_rows & parameters$name == "a3"] <- loading_start[i, 2]
  parameters$value[item_rows & parameters$name == "d1"] <- -threshold_start1[i]
  parameters$value[item_rows & parameters$name == "d2"] <- -threshold_start2[i]
}
parameters$lbound[parameters$name %in% c("a2", "a3")] <- -6
parameters$ubound[parameters$name %in% c("a2", "a3")] <- 6
anchor_row <- parameters$item == paste0("y", anchor_item) & parameters$name == "a3"
parameters$value[anchor_row] <- 0
parameters$est[anchor_row] <- FALSE
parameters$est[parameters$item == "GROUP"] <- FALSE
parameters$value[parameters$item == "GROUP" & grepl("MEAN", parameters$name)] <- 0
parameters$value[parameters$item == "GROUP" & parameters$name %in% c("COV_11", "COV_22", "COV_33")] <- 1
parameters$value[parameters$item == "GROUP" & parameters$name %in% c("COV_21", "COV_31", "COV_32")] <- 0
quadratic_parameters <- parameters$parnum[parameters$name %in% c("a4", "a5")]
primary_parameters <- parameters$parnum[parameters$name == "a1"]
equality_constraints <- list(quadratic_parameters, primary_parameters)
stopifnot(length(quadratic_parameters) == 48, length(primary_parameters) == 24)

# 5. Fit using native mirt EM estimation, Gaussian prior and numerical quadrature.
# The first fit provides a starting point for a finer 31-point fit.
# There are three integration dimensions; squared terms add no dimensions.
coarse_fit <- mirt(responses, model, itemtype = "graded", pars = parameters,
  constrain = equality_constraints, method = "EM", optimizer = "nlminb",
  dentype = "Gaussian", quadpts = 21, TOL = 1e-4, SE = FALSE,
  technical = list(NCYCLES = 1000, MAXQUAD = 40000), verbose = FALSE)
cat("Coarse fit log likelihood:", as.numeric(logLik(coarse_fit)), "\n")
refined_parameters <- mod2values(coarse_fit)
fit <- mirt(responses, model, itemtype = "graded", pars = refined_parameters,
  constrain = equality_constraints, method = "EM", optimizer = "nlminb",
  dentype = "Gaussian", quadpts = 31, TOL = 1e-5, SE = FALSE,
  technical = list(NCYCLES = 1000, MAXQUAD = 40000), verbose = FALSE)

saveRDS(fit, file.path(output_directory, "mirt_fit.rds"))
cat("Refined fit log likelihood:", as.numeric(logLik(fit)), "\n")

# 6. Read unstandardized results and recover LSIRM parameters.
native_results <- coef(fit, simplify = TRUE)
item_coefficients <- native_results$items
primary_loading <- unname(item_coefficients[1, "a1"])
variance_alpha <- primary_loading^2
q <- unname(item_coefficients[1, "a4"])
gamma <- -2 * q
linear_loadings <- item_coefficients[, c("a2", "a3")]
factor_thresholds <- -item_coefficients[, c("d1", "d2")]
stopifnot(all(factor_thresholds[, 2] > factor_thresholds[, 1]))

# Reflections select a reporting orientation and preserve every distance.
orientation <- c(1, 1)
if (linear_loadings[anchor_item, 1] < 0) orientation[1] <- -1
second_marker <- which.max(abs(linear_loadings[, 2]))
if (linear_loadings[second_marker, 2] < 0) orientation[2] <- -1
linear_loadings <- sweep(linear_loadings, 2, orientation, "*")
item_positions <- linear_loadings / gamma
threshold_adjustment <- rowSums(linear_loadings^2) / (2 * gamma)
baseline_thresholds <- sweep(factor_thresholds, 1, threshold_adjustment, "-")

# 7. Obtain EAP scores with native mirt scoring method.
# These score standard errors are conditional on the fitted model parameters.
native_scores <- fscores(fit, method = "EAP", quadpts = 31, full.scores = TRUE,
  full.scores.SE = TRUE, verbose = FALSE)
alpha <- primary_loading * native_scores[, "T"]
person_positions <- sweep(native_scores[, c("Z1", "Z2")], 2, orientation, "*")
person_scores <- data.frame(pid = person_id, alpha = alpha,
  alpha_se = primary_loading * native_scores[, "SE_T"],
  z1 = person_positions[, 1], z2 = person_positions[, 2],
  z1_se = native_scores[, "SE_Z1"], z2_se = native_scores[, "SE_Z2"])
item_parameters <- data.frame(item = 1:I, item_name = item_names$item_name,
  lambda1 = linear_loadings[, 1], lambda2 = linear_loadings[, 2],
  w1 = item_positions[, 1], w2 = item_positions[, 2], factor_b1 = factor_thresholds[, 1], factor_b2 = factor_thresholds[, 2],
  baseline_beta1 = baseline_thresholds[, 1], baseline_beta2 = baseline_thresholds[, 2])

# 8. Check the fitted restrictions and recovered response probabilities.
stopifnot(gamma > 0, max(abs(item_coefficients[, "a1"] - primary_loading)) < 1e-10,
  max(abs(item_coefficients[, c("a4", "a5")] - q)) < 1e-10,
  item_coefficients[anchor_item, "a3"] == 0,
  max(abs(native_results$cov - diag(3))) < 1e-10, all(native_results$means == 0),
  extract.mirt(fit, "nfact") == 3, extract.mirt(fit, "nest") == 97)
stopifnot(setequal(fit@Model$constrain[[1]], quadratic_parameters),
  setequal(fit@Model$constrain[[2]], primary_parameters),
  identical(unname(fit@Model$prodlist), list(c(2, 2), c(3, 3))))
base_scores <- native_scores[, c("T", "Z1", "Z2")]
product_scores <- cbind(base_scores, base_scores[, 2]^2, base_scores[, 3]^2)
probability_error <- 0
for (i in 1:I) {
  squared_distance <- rowSums(sweep(person_positions, 2, item_positions[i, ], "-")^2)
  cumulative_probability1 <- plogis(alpha - baseline_thresholds[i, 1] - gamma * squared_distance / 2)
  cumulative_probability2 <- plogis(alpha - baseline_thresholds[i, 2] - gamma * squared_distance / 2)
  distance_probabilities <- cbind(1 - cumulative_probability1,
    cumulative_probability1 - cumulative_probability2, cumulative_probability2)
  package_probabilities <- probtrace(extract.item(fit, i), product_scores)
  probability_error <- max(probability_error, abs(package_probabilities - distance_probabilities))
}
stopifnot(probability_error < 1e-8)
log_likelihood <- as.numeric(logLik(fit))
n_parameters <- extract.mirt(fit, "nest")
fit_summary <- data.frame(software = "mirt", model = "Graded-response LSIRM", link = "logit",
  N = N, I = I, D = 2, free_parameters = extract.mirt(fit, "nest"),
  gamma = gamma, variance_alpha = variance_alpha, log_likelihood = as.numeric(logLik(fit)),
  AIC = -2 * log_likelihood + 2 * n_parameters,
  BIC = -2 * log_likelihood + log(N) * n_parameters, anchor_item = anchor_item,
  converged = extract.mirt(fit, "converged"), iterations = extract.mirt(fit, "iterations"),
  quadrature_points = 31, native_probability_error = probability_error)
print(fit_summary)
print(item_parameters)
if (!fit_summary$converged) warning("mirt did not report convergence; inspect the saved fit.")

# 9. Save results and draw the interaction map.
write.csv(item_parameters, file.path(output_directory, "item_parameters.csv"), row.names = FALSE)
write.csv(person_scores, file.path(output_directory, "person_scores.csv"), row.names = FALSE)
write.csv(fit_summary, file.path(output_directory, "fit_summary.csv"), row.names = FALSE)
saveRDS(fit, file.path(output_directory, "mirt_fit.rds"))
write.csv(mod2values(fit), file.path(output_directory, "native_parameters.csv"), row.names = FALSE)
write.csv(data.frame(axis = 1:2, reflection = orientation),
  file.path(output_directory, "reporting_orientation.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_directory, "sessionInfo.txt"))
item_parameters$behavior <- sub(".*(Curse|Scold|Shout)$", "\\1", item_parameters$item_name)
interaction_map <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey88") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey88") +
  geom_point(data = person_scores, aes(z1, z2), colour = "grey55", alpha = 0.4, size = 0.8) +
  geom_point(data = item_parameters, aes(w1, w2, colour = behavior, shape = behavior), size = 2) +
  geom_text_repel(data = item_parameters, aes(w1, w2, label = item),
    seed = 20261202, size = 3, max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = c(Curse = "#B85C24", Scold = "#18836B", Shout = "#2875A3")) +
  scale_shape_manual(values = c(Curse = 16, Scold = 17, Shout = 15)) +
  coord_equal() + labs(x = "Coordinate 1", y = "Coordinate 2", colour = "Behavior", shape = "Behavior") +
  theme_classic(base_size = 10, base_family = "Arial") + theme(legend.position = "bottom")
if (interactive()) print(interaction_map)
cairo_pdf(file.path(output_directory, "interaction_map.pdf"), width = 7, height = 6, family = "Arial")
print(interaction_map)
dev.off()
svglite::svglite(file.path(output_directory, "interaction_map.svg"), width = 7, height = 6)
print(interaction_map)
dev.off()
ggsave(file.path(output_directory, "interaction_map.png"), interaction_map,
  width = 7, height = 6, units = "in", dpi = 300)
