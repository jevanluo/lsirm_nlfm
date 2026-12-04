# Shared data preparation, execution, and export for the seven model scripts.

read_verbagg <- function(binary = FALSE) {
  records <- lme4::VerbAgg
  item_names <- unlist(lapply(c("Want", "Do"), function(mode) {
    paste0(rep(paste0("S", 1:4), each = 3), mode, c("Curse", "Scold", "Shout"))
  }), use.names = FALSE)

  person <- as.integer(as.character(records$id))
  item <- match(tolower(as.character(records$item)), tolower(item_names))
  response <- match(as.character(records$resp), c("no", "perhaps", "yes"))
  cells <- cbind(person, item)
  if (anyNA(cells) || anyNA(response) || anyDuplicated(as.data.frame(cells)) ||
      !identical(sort(unique(person)), 1:316) || nrow(cells) != 316L * 24L) {
    stop("The lme4 VerbAgg data do not match the expected complete 316-by-24 design.",
         call. = FALSE)
  }

  item_variables <- paste0("y", seq_along(item_names))
  wide <- matrix(NA_integer_, nrow = 316L, ncol = 24L,
                 dimnames = list(NULL, item_variables))
  wide[cells] <- if (binary) as.integer(response > 1L) else response
  list(responses = data.frame(pid = 1:316, wide),
       items = data.frame(mplus_variable = item_variables, item = item_names))
}

complete_fit_summary <- function(summary, output) {
  # MplusAutomation 1.1.0 can select the later TECH10 section in the GRM baseline.
  # Fill any missing indices from the main MODEL FIT INFORMATION block.
  if (!is.data.frame(summary) || nrow(summary) != 1L) return(summary)
  start <- match("MODEL FIT INFORMATION", trimws(output))
  if (is.na(start)) return(summary)
  fit_lines <- trimws(output[seq.int(start, min(start + 40L, length(output)))])
  labels <- c(Parameters = "Number of Free Parameters", LL = "H0 Value",
              AIC = "Akaike (AIC)", BIC = "Bayesian (BIC)", aBIC = "Sample-Size Adjusted BIC")
  for (field in names(labels)) {
    if (!is.null(summary[[field]]) && is.finite(summary[[field]])) next
    label <- labels[[field]]
    line <- fit_lines[startsWith(fit_lines, paste0(label, " "))]
    if (length(line) == 1L) {
      summary[[field]] <- as.numeric(trimws(substring(line, nchar(label) + 1L)))
    }
  }
  summary
}

export_fit <- function(input_file) {
  directory <- dirname(input_file)
  out_file <- file.path(directory, "model.out")
  status <- data.frame(model = basename(directory),
                       termination = "output missing", summary_exported = FALSE,
                       parameters_exported = FALSE, scores_exported = FALSE)
  if (!file.exists(out_file)) return(status)

  output <- readLines(out_file, warn = FALSE)
  finished <- any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", output, fixed = TRUE))
  has_error <- any(grepl("^\\s*\\*\\*\\*\\s+ERROR", output))
  if (!finished || has_error) {
    status$termination <- "inspect model.out"
    return(status)
  }

  status$termination <- "normal"
  sections <- c("summaries", "parameters", "warn_err")
  if (length(list.files(directory, pattern = "_fscores[.]dat$"))) {
    sections <- c(sections, "savedata")
  }
  fit <- MplusAutomation::readModels(out_file, what = sections, quiet = TRUE)

  tables <- list(fit_summary = complete_fit_summary(fit$summaries, output),
                 parameters = fit$parameters$unstandardized,
                 factor_scores = fit$savedata)
  has_rows <- vapply(tables, function(table) is.data.frame(table) && nrow(table) > 0L,
                    logical(1))
  for (name in names(tables)[has_rows]) {
    utils::write.csv(tables[[name]], file.path(directory, paste0(name, ".csv")),
                     row.names = FALSE)
  }
  required_indices <- c("Parameters", "LL", "AIC", "BIC", "aBIC")
  status$summary_exported <- has_rows[["fit_summary"]] &&
    all(required_indices %in% names(tables$fit_summary)) &&
    all(is.finite(unlist(tables$fit_summary[required_indices])))
  status$parameters_exported <- has_rows[["parameters"]]
  status$scores_exported <- has_rows[["factor_scores"]]

  diagnostics <- c(fit$warnings, fit$errors)
  if (length(diagnostics)) {
    writeLines(as.character(unlist(diagnostics)), file.path(directory, "diagnostics.txt"))
  }
  status
}

run_verbagg <- function(models, binary = FALSE) {
  args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
  if (any(!args %in% "--prepare-only")) {
    stop("Usage: Rscript <model-script.R> [--prepare-only]", call. = FALSE)
  }
  for (package in c("lme4", "MplusAutomation")) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("Install the R package ", package, " before running these scripts.", call. = FALSE)
    }
  }

  templates <- file.path("models", paste0(models, ".inp"))
  if (!all(file.exists(templates))) {
    stop("Run from the package folder containing the R/ and models/ directories.", call. = FALSE)
  }
  data <- read_verbagg(binary)
  output_root <- Sys.getenv("VERBAGG_OUTPUT_DIR", unset = "results")
  parent <- file.path(path.expand(output_root), models[[1L]])
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  run_dir <- tempfile("run-", tmpdir = normalizePath(parent, mustWork = TRUE))
  if (!dir.create(run_dir)) stop("Cannot create the run directory: ", run_dir)

  utils::write.csv(data$items, file.path(run_dir, "item_key.csv"), row.names = FALSE)
  writeLines(capture.output(utils::sessionInfo()), file.path(run_dir, "R_session.txt"))
  inputs <- file.path(run_dir, models, "model.inp")
  for (i in seq_along(inputs)) {
    directory <- dirname(inputs[[i]])
    if (!dir.create(directory) || !file.copy(templates[[i]], inputs[[i]])) {
      stop("Could not stage the Mplus input for ", models[[i]], call. = FALSE)
    }
    # prepareMplusData also prints example syntax, which these inputs already supply.
    invisible(capture.output(MplusAutomation::prepareMplusData(data$responses,
      filename = file.path(directory, "responses.dat"), quiet = TRUE)))
  }
  message("Mplus inputs: ", run_dir)
  if ("--prepare-only" %in% args) return(invisible(run_dir))

  mplus <- Sys.getenv("MPLUS_COMMAND")
  if (!nzchar(mplus)) {
    mplus <- tryCatch(MplusAutomation::detectMplus(), error = function(e) {
      stop("Full Mplus was not found. Set MPLUS_COMMAND to the executable path.",
           " The input files are available in ", run_dir, call. = FALSE)
    })
  }
  if (grepl("^(mpdemo[0-9]*|mplusdemo)([.]exe)?$", basename(mplus), ignore.case = TRUE)) {
    stop("These 24-item models require full Mplus. Set MPLUS_COMMAND to its executable.",
         call. = FALSE)
  }
  MplusAutomation::runModels(inputs, Mplus_command = mplus, killOnFail = FALSE,
                             logFile = file.path(run_dir, "Mplus_run.log"))

  status <- do.call(rbind, lapply(inputs, export_fit))
  utils::write.csv(status, file.path(run_dir, "fit_status.csv"), row.names = FALSE)
  if (any(status$termination != "normal" | !status$summary_exported |
          !status$parameters_exported)) {
    stop("A model failed to finish or export its estimates. See fit_status.csv in ",
         run_dir, call. = FALSE)
  }
  print(status, row.names = FALSE)
  invisible(run_dir)
}
