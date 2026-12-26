# Cross-check of the S1 dose-response analysis with two standard frequentist fits.
#
#   cd code/r && Rscript crosscheck_s1.R <counts.csv> <contact|fumigant> [--simulated]
#
# 1. drc: three-parameter log-logistic with the lower limit (control response)
#    estimated and shared across compounds, upper limit fixed at 1. Same curve
#    as the main Python model, without the experiment effect.
# 2. glmmTMB: binomial mixed model on treated units, experiment as a random
#    intercept. It does not model the control response, so its EC50 is the
#    concentration giving 50 % response in total and sits slightly lower.
#
# The table written at the end puts both beside the Python estimates. Agreement
# within the intervals is the expected outcome; a disagreement is something to
# understand before any number is reported.

suppressPackageStartupMessages({
  library(drc)
  library(glmmTMB)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript crosscheck_s1.R <counts.csv> <assay_type> [--simulated]")
path <- normalizePath(args[1])
assay <- args[2]
simulated <- "--simulated" %in% args

is_sim_file <- grepl("SIMULATED", basename(path)) || grepl("/simulated/", path, fixed = TRUE)
if (simulated && !is_sim_file) stop("--simulated reads only SIMULATED_* files under code/bioassay/simulated/")
if (!simulated && is_sim_file) stop("this is simulated data; pass --simulated")
if (!simulated && !grepl("/data/raw/", path, fixed = TRUE)) stop("real data are read only from data/raw/")

repo <- normalizePath(file.path("..", ".."))
out_dir <- if (simulated) file.path(repo, "code", "bioassay", "simulated", "output") else file.path(repo, "results", "bioassay")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
prefix <- if (simulated) "SIMULATED_" else ""

d <- read.csv(path, stringsAsFactors = FALSE)
d <- d[d$assay_type == assay, ]
d$is_control <- toupper(as.character(d$is_control)) == "TRUE"
treated <- d[!d$is_control, ]
controls <- d[d$is_control, ]
compounds <- sort(unique(treated$compound))

# --- drc: controls are shared, so each compound's curve gets a copy of them
with_controls <- do.call(rbind, lapply(compounds, function(k) {
  ctrl <- controls
  ctrl$compound <- k
  ctrl$concentration_mg_per_L <- 0
  rbind(treated[treated$compound == k, ], ctrl)
}))
with_controls$compound <- factor(with_controls$compound, levels = compounds)
one <- length(compounds) == 1
fit_drc <- drm(
  n_responded / n_total ~ concentration_mg_per_L,
  curveid = if (one) NULL else compound,
  weights = n_total, data = with_controls, fct = LL.3u(), type = "binomial",
  pmodels = if (one) NULL else list(~ compound - 1, ~ 1, ~ compound - 1)
)
ed <- ED(fit_drc, c(50, 90), interval = "delta", display = FALSE)
drc_tab <- data.frame(
  compound = rep(compounds, each = 2), level = rep(c("ec50", "ec90"), times = length(compounds)),
  estimate = ed[, "Estimate"], lo95 = ed[, "Lower"], hi95 = ed[, "Upper"], method = "drc LL.3u"
)

# --- glmmTMB on treated units
treated$compound <- factor(treated$compound, levels = compounds)
treated$log10_conc <- log10(treated$concentration_mg_per_L)
form <- if (one) {
  cbind(n_responded, n_total - n_responded) ~ log10_conc + (1 | experiment_id)
} else {
  cbind(n_responded, n_total - n_responded) ~ 0 + compound + compound:log10_conc + (1 | experiment_id)
}
fit_glmm <- glmmTMB(form, family = binomial, data = treated)
beta <- fixef(fit_glmm)$cond
vc <- vcov(fit_glmm)$cond
glmm_tab <- do.call(rbind, lapply(compounds, function(k) {
  ia <- if (one) "(Intercept)" else paste0("compound", k)
  ib <- if (one) "log10_conc" else paste0("compound", k, ":log10_conc")
  a <- beta[ia]; b <- beta[ib]
  est <- -a / b                                  # log10 EC50, delta-method SE
  grad <- c(-1 / b, a / b^2)
  se <- sqrt(drop(t(grad) %*% vc[c(ia, ib), c(ia, ib)] %*% grad))
  data.frame(compound = k, level = "ec50", estimate = 10^est,
             lo95 = 10^(est - 1.96 * se), hi95 = 10^(est + 1.96 * se),
             method = "glmmTMB (total response)")
}))

tab <- rbind(drc_tab, glmm_tab)

py_file <- file.path(out_dir, paste0(prefix, "s1_", assay, "_ec50.csv"))
if (file.exists(py_file)) {
  py <- read.csv(py_file)
  tab <- rbind(tab,
    data.frame(compound = py$compound, level = "ec50", estimate = py$ec50_median,
               lo95 = py$ec50_lo95, hi95 = py$ec50_hi95, method = "Python hierarchical"),
    data.frame(compound = py$compound, level = "ec90", estimate = py$ec90_median,
               lo95 = py$ec90_lo95, hi95 = py$ec90_hi95, method = "Python hierarchical"))
} else {
  message("Python estimates not found at ", py_file, "; run the Python analysis first for the comparison.")
}
tab <- tab[order(tab$compound, tab$level, tab$method), ]
rownames(tab) <- NULL
out_file <- file.path(out_dir, paste0(prefix, "s1_", assay, "_crosscheck.csv"))
write.csv(tab, out_file, row.names = FALSE)

if (simulated) cat("SIMULATED DATA - not a result\n")
print(tab, digits = 4)
cat("\nwritten:", out_file, "\n")
cat("R", as.character(getRversion()), "| drc", as.character(packageVersion("drc")),
    "| glmmTMB", as.character(packageVersion("glmmTMB")), "\n")
