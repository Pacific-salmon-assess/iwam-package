# fit_diagnostics.R ####
# Quick convergence + fit checks for tmbstan fits (IWAM SMAX / SREP models).
# Built from the code chunks in the Technical Report Extended Results .qmd.
#
# Usage:
#   source(here::here("R/fit_diagnostics.R"))
#
#   check_fit(fitstan)                             # numeric summary (sampler, Rhat/ESS, coda stats)
#   check_fit(fitstan, derived_obj, dat)           # ... + posterior predictive checks
#   check_fit(fitstan, derived_obj, dat, plots = TRUE)  # ... + trace, pairs and PPC plots
#
# Plots appear ONE AT A TIME: at the console press Enter = next, b = back,
# a number = jump to that plot, q = quit. Use pager = FALSE to print them all at once
# (e.g. to flick back through the RStudio plot pane history instead).
#
#   plot_trace(fitstan)                            # per parameter group: trace plot, then rank overlay
#   plot_trace(fitstan, groups = c("b0", "bWA"))
#   plot_trace(fitstan, rank = FALSE)              # trace plots only
#   plot_pairs(fitstan)                            # hyperparameters + lp__, divergences highlighted
#   plot_pairs(fitstan, pars = c("b0", "Alpha0")) # group names or exact names
#   plot_acf(fitstan)                              # autocorrelation by chain, hyperparameters + lp__
#   plot_acf(fitstan, pars = "logSMAX_re", lags = 30)
#
#   compare_fits(list(SMAX = fitsmax, SREP = fitsrep),
#                derived = list(SMAX = dsmax, SREP = dsrep), dat = dat)
#
# Comparing priors (same model, different priors; runs can be fitted one at a time):
#   save_hyper_draws(fit1, "hyp_unif.rds")         # small file: hyperparameter draws only
#   compare_posteriors(list(unif = "hyp_unif.rds", halfnorm = "hyp_halfnorm.rds", halfcauchy = fit3),
#                      base = "unif")              # table, shift vs base, density overlay per group
#   # optional dashed prior curves (density functions of the sampled parameter, one list per run):
#   #   priors = list(unif = list(logSMAX_sd = function(x) dunif(x, 0, 100)), ...)
#
# Individual pieces (each returns a data.frame): sampler_diagnostics(), rhat_ess()
# (includes MCSE), coda_diagnostics() (list: geweke, heidel, gelman), ppc_check().
#
# Which checks to trust: the verdict rests on the NUTS checks and split-rank-normalised
# Rhat + bulk/tail ESS (+ MCSE). The coda statistics (Geweke, Heidelberger-Welch, coda
# Gelman PSRF) are older, supplementary, and are known to give spurious flags - they are
# reported for completeness (and for comparability with Liermann et al. 2010) only.
#
# Requires: rstan, posterior, bayesplot, coda, ggplot2 (all already used in the report)

diag_thresholds <- function(...) {
  # Edit defaults here or per call, e.g. check_fit(fit, thr = diag_thresholds(rhat = 1.05))
  modifyList(list(
    rhat          = 1.01,        # split-rank-normalised Rhat (posterior)
    ess_per_chain = 100,         # min bulk/tail ESS = this * n chains
    bfmi          = 0.3,         # E-BFMI below this suggests poor posterior exploration
    geweke_prop   = 0.10,        # flag chain if > this proportion of |z| > 1.96 (5% expected by chance)
    gelman        = 1.05,        # coda PSRF point estimate
    ppp           = c(0.05, 0.95), # posterior predictive p-values outside this range are flagged
    acf_z         = 2,           # flag residual lag-1 ACF beyond +/- acf_z/sqrt(n)
    shift_sd      = 0.25,        # compare_posteriors(): flag if mean moves > this many base-run posterior sds
    sd_ratio      = c(0.8, 1.25) # compare_posteriors(): flag if posterior sd ratio (run / base) is outside this range
  ), list(...))
}

# Parameters shown by default in plot_pairs() (whichever exist in the fit)
.hyper_groups <- c("b0", "bWA", "Alpha0", "Alpha02", "logAlpha0", "logAlpha02",
                   "logSMAX_sd", "logSREP_sd", "Alpha_sd", "logAlpha_sd")

# Helpers ####
.or      <- function(a, b) if (is.null(a)) b else a
.flag    <- function(bad) ifelse(is.na(bad) | bad, "CHECK", "ok")
.hdr     <- function(x) cat("\n==== ", x, " ====\n", sep = "")
.draws   <- function(fit) posterior::as_draws_array(fit)
.base    <- function(v) sub("\\[.*$", "", v)
.groups  <- function(vars) split(vars, factor(.base(vars), levels = unique(.base(vars))))
.mcmc    <- function(fit) if (coda::is.mcmc.list(fit)) fit else rstan::As.mcmc.list(fit)

# Print a plot, silencing the harmless bayesplot/ggplot2 version warning
# "Ignoring unknown parameters: `size`" (bayesplot histograms use `size` where newer
# ggplot2 wants `linewidth`). All other warnings still come through.
.print_quiet <- function(p) {
  withCallingHandlers(
    print(p),
    warning = function(w) {
      if (grepl("Ignoring unknown parameters", conditionMessage(w), fixed = TRUE) &&
          grepl("size", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
    })
  invisible(p)
}

# Interactive pager: shows ONE plot at a time and waits for you at the console.
#   Enter / n = next | b = back | <number> = jump to that plot | q = quit
# In non-interactive sessions (Rscript, knitr) all plots are simply printed in turn.
.page <- function(plots, pager = TRUE) {
  plots <- Filter(Negate(is.null), plots)
  n <- length(plots)
  if (n == 0) return(invisible(NULL))
  if (!pager || !interactive()) {
    for (p in plots) .print_quiet(p)
    return(invisible(NULL))
  }
  i <- 1
  repeat {
    .print_quiet(plots[[i]])
    lab <- if (is.null(names(plots))) "" else names(plots)[i]
    ans <- tolower(trimws(readline(sprintf(
      "[%d/%d] %s  --  Enter = next, b = back, number = jump, q = quit: ", i, n, lab))))
    if (ans %in% c("q", "quit")) break
    if (ans %in% c("b", "back", "p")) {
      i <- max(1, i - 1)
    } else if (grepl("^[0-9]+$", ans)) {
      i <- min(n, max(1, as.integer(ans)))
    } else {
      if (i == n) break
      i <- i + 1
    }
  }
  invisible(NULL)
}


# 1. TRACE + RANK PLOTS ####
# One trace plot per parameter group (b0, bWA, logSMAX_re, ...). With rank = TRUE (default)
# each trace is followed by a rank-overlay plot of the same group (Vehtari et al. 2021):
# if chains mix well, every chain's rank histogram is close to uniform; a chain that sits
# consistently above/below the others, or has a hump or dip, indicates poor mixing.
# `...` is passed to mcmc_trace only.
plot_trace <- function(fit, groups = NULL, ncol = 4, rank = TRUE, show = TRUE, pager = TRUE, ...) {
  draws <- .draws(fit)
  grp <- .groups(posterior::variables(draws))
  if (!is.null(groups)) grp <- grp[intersect(groups, names(grp))]
  out <- list()
  for (g in names(grp)) {
    out[[paste("trace:", g)]] <-
      bayesplot::mcmc_trace(draws, pars = grp[[g]],
                            facet_args = list(ncol = min(ncol, length(grp[[g]]))), ...) +
      ggplot2::ggtitle(paste(g, "- trace"))
    if (rank) {
      rk <- tryCatch(bayesplot::mcmc_rank_overlay(draws, pars = grp[[g]]) +
                       ggplot2::ggtitle(paste(g, "- rank overlay")),
                     error = function(e) NULL)
      if (is.null(rk)) {
        warning("mcmc_rank_overlay() failed (bayesplot >= 1.7 needed); showing trace plots only.")
        rank <- FALSE
      } else out[[paste("rank:", g)]] <- rk
    }
  }
  if (show) .page(out, pager)
  invisible(out)
}


# 2. PAIRS PLOT ####
# Hyperparameters + lp__ by default. Divergent transitions are marked when `np = TRUE`.
plot_pairs <- function(fit, pars = NULL, include_lp = TRUE, np = TRUE, show = TRUE, ...) {
  draws <- .draws(fit)
  vars <- posterior::variables(draws)
  if (is.null(pars)) pars <- intersect(.hyper_groups, unique(.base(vars)))
  sel <- vars[.base(vars) %in% pars | vars %in% pars]
  if (include_lp && "lp__" %in% vars) sel <- c(sel, "lp__")
  if (length(sel) < 2) stop("Fewer than 2 matching parameters for a pairs plot.")
  npar <- if (np) tryCatch(bayesplot::nuts_params(fit), error = function(e) NULL) else NULL
  p <- bayesplot::mcmc_pairs(draws, pars = unique(sel), np = npar,
                             off_diag_args = list(size = 0.5, alpha = 0.2), ...)
  if (show) .print_quiet(p)
  invisible(p)
}


# 2b. AUTOCORRELATION PLOT ####
# Same default selection as plot_pairs(): hyperparameters + lp__. Use `pars` (group names
# or exact names) for anything else. ESS already summarises autocorrelation numerically;
# this shows at which lags it persists, for parameters you have flagged.
plot_acf <- function(fit, pars = NULL, include_lp = TRUE, lags = 20, show = TRUE, ...) {
  draws <- .draws(fit)
  vars <- posterior::variables(draws)
  if (is.null(pars)) pars <- intersect(.hyper_groups, unique(.base(vars)))
  sel <- vars[.base(vars) %in% pars | vars %in% pars]
  if (include_lp && "lp__" %in% vars) sel <- c(sel, "lp__")
  if (length(sel) < 1) stop("No matching parameters for an ACF plot.")
  p <- bayesplot::mcmc_acf(draws, pars = unique(sel), lags = lags, ...) +
    ggplot2::ggtitle("Autocorrelation by chain")
  if (show) .print_quiet(p)
  invisible(p)
}


# 3. SAMPLER (NUTS) DIAGNOSTICS - per chain ####
sampler_diagnostics <- function(fit, thr = diag_thresholds()) {
  sp   <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  ctrl <- fit@stan_args[[1]]$control
  max_td <- .or(ctrl$max_treedepth, 10)
  adapt  <- .or(ctrl$adapt_delta, 0.8)
  bfmi   <- rstan::get_bfmi(fit)
  out <- data.frame(
    chain        = seq_along(sp),
    n_draws      = vapply(sp, nrow, 1L),
    divergent    = vapply(sp, function(x) sum(x[, "divergent__"]), 1),
    max_td_hits  = vapply(sp, function(x) sum(x[, "treedepth__"] >= max_td), 1),
    bfmi         = as.numeric(bfmi),
    accept_stat  = vapply(sp, function(x) mean(x[, "accept_stat__"]), 1),
    stepsize     = vapply(sp, function(x) mean(x[, "stepsize__"]), 1),
    mean_treedepth = vapply(sp, function(x) mean(x[, "treedepth__"]), 1)
  )
  out$adapt_delta <- adapt
  out$flag <- .flag(out$divergent > 0 | out$max_td_hits > 0 | out$bfmi < thr$bfmi)
  out
}


# 4. RHAT / ESS / MCSE - per parameter ####
# mcse_mean = Monte Carlo standard error of the posterior mean; mcse_ratio = mcse_mean / sd
# (the fraction of posterior uncertainty added by finite sampling; ~0.05 corresponds to ESS ~ 400).
# MCSE is reported but does not feed the CHECK flag (ESS already covers it).
rhat_ess <- function(fit, thr = diag_thresholds()) {
  draws <- .draws(fit)
  s <- as.data.frame(posterior::summarise_draws(draws, "mean", "sd", "mcse_mean", "rhat", "ess_bulk", "ess_tail"))
  s$mcse_ratio <- s$mcse_mean / s$sd
  ess_min <- thr$ess_per_chain * posterior::nchains(draws)
  s$flag <- .flag(s$rhat > thr$rhat | s$ess_bulk < ess_min | s$ess_tail < ess_min)
  attr(s, "ess_min") <- ess_min
  s
}


# 5. CODA STATISTICS: Geweke, Heidelberger-Welch, Gelman-Rubin ####
# Supplementary - prefer Rhat/ESS/MCSE (section 4). Returns list(geweke, heidel, gelman, summary). `summary` has one row per chain.
coda_diagnostics <- function(fit, thr = diag_thresholds()) {
  mc <- .mcmc(fit)
  nch <- coda::nchain(mc)

  # Geweke: z-score per parameter per chain
  gz <- coda::geweke.diag(mc)
  geweke <- Reduce(function(x, y) merge(x, y, by = "parameter", sort = FALSE),
                   lapply(seq_len(nch), function(i)
                     setNames(data.frame(names(gz[[i]]$z), gz[[i]]$z, row.names = NULL),
                              c("parameter", paste0("chain", i)))))

  # Heidelberger-Welch: stest = stationarity (1 = pass), htest = halfwidth (1 = pass)
  hd <- suppressWarnings(coda::heidel.diag(mc))
  heidel <- do.call(rbind, lapply(seq_len(nch), function(i) {
    h <- as.data.frame(unclass(hd[[i]]))
    data.frame(chain = i, parameter = rownames(h), h, row.names = NULL)
  }))

  # Gelman-Rubin PSRF (warmup already removed by tmbstan, so no auto burn-in)
  gr <- tryCatch(coda::gelman.diag(mc, autoburnin = FALSE, multivariate = FALSE)$psrf,
                 error = function(e) NULL)
  gelman <- if (is.null(gr)) NULL else
    data.frame(parameter = rownames(gr), point_est = gr[, 1], upper_ci = gr[, 2], row.names = NULL)

  zcols <- grep("^chain", names(geweke))
  summ <- data.frame(
    chain = seq_len(nch),
    geweke_prop_fail   = vapply(zcols, function(j) mean(abs(geweke[[j]]) > 1.96, na.rm = TRUE), 1),
    heidel_stationarity_fail = vapply(seq_len(nch), function(i) sum(heidel$stest[heidel$chain == i] == 0, na.rm = TRUE), 1),
    heidel_halfwidth_fail    = vapply(seq_len(nch), function(i) sum(heidel$htest[heidel$chain == i] == 0, na.rm = TRUE), 1)
  )
  summ$geweke_flag <- .flag(summ$geweke_prop_fail > thr$geweke_prop)
  list(geweke = geweke, heidel = heidel, gelman = gelman, summary = summ,
       n_params = length(unique(heidel$parameter)))
}


# 6. POSTERIOR PREDICTIVE FIT ####
# derived = output of derived_post() (needs deripost_full$logRS_pred and $tauobs)
# dat     = your `dat` list (needs dat$logRS and dat$srdat$Stocknumber / $Name)
# Simulates new logRS (adding observation error), then compares the mean and SD of
# observed vs simulated logRS overall and per stock (posterior predictive p-values).
# Also reports lag-1 autocorrelation of the median residuals per stock.
ppc_check <- function(derived, dat, ndraw = 1000, thr = diag_thresholds(), plot = TRUE,
                      show = TRUE, pager = TRUE, seed = NULL, acf_lags = 5) {
  if (!is.null(seed)) set.seed(seed)
  pred <- derived$deripost_full$logRS_pred
  tau  <- derived$deripost_full$tauobs
  y    <- dat$logRS
  stk  <- dat$srdat$Stocknumber + 1
  nm   <- as.character(tapply(as.character(dat$srdat$Name), stk, `[`, 1))
  ns   <- length(nm)
  if (ncol(pred) != length(y)) stop("ncol(logRS_pred) != length(dat$logRS): fit/derived/dat mismatch.")

  sim <- pred + matrix(rnorm(length(pred)), nrow(pred)) * sqrt(1 / tau[, stk, drop = FALSE])

  # Overall
  p_mean_all <- mean(rowMeans(sim) > mean(y))
  p_sd_all   <- mean(apply(sim, 1, sd) > sd(y))

  # Per stock + residual ACF
  res <- y - apply(pred, 2, median)
  stock_tab <- do.call(rbind, lapply(seq_len(ns), function(s) {
    idx <- which(stk == s)
    n <- length(idx)
    r1 <- if (n >= 5) acf(res[idx], lag.max = 1, plot = FALSE)$acf[2] else NA
    data.frame(stock = nm[s], n = n,
               p_mean = mean(rowMeans(sim[, idx, drop = FALSE]) > mean(y[idx])),
               p_sd   = if (n > 2) mean(apply(sim[, idx, drop = FALSE], 1, sd) > sd(y[idx])) else NA,
               acf_lag1 = r1,
               acf_limit = thr$acf_z / sqrt(n))
  }))
  ext <- function(p) !is.na(p) & (p < thr$ppp[1] | p > thr$ppp[2])
  stock_tab$ppp_flag <- .flag(ext(stock_tab$p_mean) | ext(stock_tab$p_sd))
  stock_tab$acf_flag <- .flag(abs(stock_tab$acf_lag1) > stock_tab$acf_limit)

  plots <- NULL
  if (plot) {
    idx <- sample(nrow(sim), min(ndraw, nrow(sim)))
    grp <- factor(nm[stk], levels = nm)
    plots <- list(
      "ppc: mean log(R/S)" = bayesplot::ppc_stat(y, sim[idx, ], stat = "mean") +
        ggplot2::ggtitle("PPC: mean log(R/S)"),
      "ppc: mean log(R/S) by stock" = bayesplot::ppc_stat_grouped(y, sim[idx, ], group = grp, stat = "mean") +
        ggplot2::ggtitle("PPC: mean log(R/S) by stock"))

    # Residual ACF by stock (lags 1..acf_lags); dashed lines = +/- acf_z / sqrt(n)
    acf_df <- do.call(rbind, lapply(seq_len(ns), function(s) {
      i <- which(stk == s); n <- length(i)
      if (n < 5) return(NULL)
      a <- acf(res[i], lag.max = min(acf_lags, n - 2), plot = FALSE)
      data.frame(stock = factor(nm[s], levels = nm), lag = as.numeric(a$lag[-1]),
                 acf = as.numeric(a$acf[-1]), limit = thr$acf_z / sqrt(n))
    }))
    if (!is.null(acf_df)) {
      plots[["ppc: residual ACF by stock"]] <-
        ggplot2::ggplot(acf_df, ggplot2::aes(x = lag, y = acf)) +
        ggplot2::geom_hline(yintercept = 0) +
        ggplot2::geom_hline(ggplot2::aes(yintercept = limit), linetype = "dashed") +
        ggplot2::geom_hline(ggplot2::aes(yintercept = -limit), linetype = "dashed") +
        ggplot2::geom_segment(ggplot2::aes(xend = lag, yend = 0)) +
        ggplot2::geom_point() +
        ggplot2::facet_wrap(~stock) +
        ggplot2::labs(title = "Residual autocorrelation by stock (median residuals)",
                      x = "Lag (years)", y = "ACF")
    }
    if (show) .page(plots, pager)
  }
  list(overall = data.frame(p_mean = p_mean_all, p_sd = p_sd_all),
       by_stock = stock_tab, plots = plots)
}


# 7. ONE-CALL WRAPPER ####
check_fit <- function(fit, derived = NULL, dat = NULL, name = NULL,
                      thr = diag_thresholds(), plots = FALSE, pager = TRUE,
                      verbose = TRUE, top = 8) {
  samp <- sampler_diagnostics(fit, thr)
  re   <- rhat_ess(fit, thr)
  cd   <- coda_diagnostics(fit, thr)
  pp   <- if (!is.null(derived) && !is.null(dat))
            ppc_check(derived, dat, thr = thr, plot = plots, show = FALSE) else NULL

  ess_min <- attr(re, "ess_min")
  g <- cd$gelman
  summary_row <- data.frame(
    run = .or(name, "fit"),
    chains = nrow(samp), draws_per_chain = samp$n_draws[1],
    divergences = sum(samp$divergent),
    max_treedepth_hits = sum(samp$max_td_hits),
    min_bfmi = min(samp$bfmi),
    max_rhat = max(re$rhat, na.rm = TRUE),
    min_ess_bulk = min(re$ess_bulk, na.rm = TRUE),
    min_ess_tail = min(re$ess_tail, na.rm = TRUE),
    max_mcse_ratio = max(re$mcse_ratio, na.rm = TRUE),
    n_rhat_ess_flagged = sum(re$flag == "CHECK"),
    max_gelman = if (is.null(g)) NA else max(g$point_est, na.rm = TRUE),
    geweke_max_prop_fail = max(cd$summary$geweke_prop_fail),
    heidel_stationarity_fail = max(cd$summary$heidel_stationarity_fail),
    heidel_halfwidth_fail = max(cd$summary$heidel_halfwidth_fail),
    ppp_mean_overall = if (is.null(pp)) NA else pp$overall$p_mean,
    n_stocks_ppp_flag = if (is.null(pp)) NA else sum(pp$by_stock$ppp_flag == "CHECK"),
    n_stocks_acf_flag = if (is.null(pp)) NA else sum(pp$by_stock$acf_flag == "CHECK")
  )
  summary_row$sampler_ok <- with(summary_row, divergences == 0 & max_treedepth_hits == 0 & min_bfmi >= thr$bfmi)
  summary_row$mixing_ok  <- with(summary_row, max_rhat <= thr$rhat & min_ess_bulk >= ess_min & min_ess_tail >= ess_min)

  if (verbose) {
    .hdr(paste0("Sampler (NUTS): ", .or(name, "fit")))
    print(samp, digits = 3, row.names = FALSE)
    cat(sprintf("Total divergences: %d | max-treedepth hits: %d | min E-BFMI: %.2f  [%s]\n",
                summary_row$divergences, summary_row$max_treedepth_hits, summary_row$min_bfmi,
                .flag(!summary_row$sampler_ok)))

    .hdr("Rhat / ESS")
    cat(sprintf("max Rhat = %.3f (threshold %.2f) | min ESS bulk = %.0f | min ESS tail = %.0f (threshold %d) | %d of %d parameters flagged  [%s]\n",
                summary_row$max_rhat, thr$rhat, summary_row$min_ess_bulk, summary_row$min_ess_tail,
                ess_min, summary_row$n_rhat_ess_flagged, nrow(re), .flag(!summary_row$mixing_ok)))
    cat(sprintf("max MCSE(mean)/sd = %.3f (about 0.05 or less is comfortable; ESS ~400 gives 0.05)\n",
                summary_row$max_mcse_ratio))
    worst <- re[order(-re$rhat), ]
    worst <- head(worst[worst$flag == "CHECK", ], top)
    if (nrow(worst)) { cat("Worst flagged parameters (by Rhat):\n"); print(worst, digits = 3, row.names = FALSE) }

    .hdr("coda: Geweke / Heidelberger-Welch / Gelman (supplementary - prefer Rhat/ESS above)")
    print(cd$summary, digits = 3, row.names = FALSE)
    cat(sprintf("(Geweke: ~5%% of |z|>1.96 expected by chance. Heidel halfwidth tests often fail for near-zero-mean parameters such as random effects. %d parameters tested.)\n", cd$n_params))
    if (!is.null(g)) cat(sprintf("Gelman PSRF: max point est = %.3f (threshold %.2f) [%s]\n",
                                 summary_row$max_gelman, thr$gelman, .flag(summary_row$max_gelman > thr$gelman)))

    if (!is.null(pp)) {
      .hdr("Posterior predictive fit (logRS)")
      cat(sprintf("Overall PPP: mean = %.3f, sd = %.3f (extremes near 0 or 1 indicate misfit)\n",
                  pp$overall$p_mean, pp$overall$p_sd))
      bad <- pp$by_stock[pp$by_stock$ppp_flag == "CHECK" | pp$by_stock$acf_flag == "CHECK", ]
      if (nrow(bad)) { cat("Stocks with extreme PPP or residual lag-1 ACF:\n"); print(bad, digits = 3, row.names = FALSE) }
      else cat("No stocks flagged for PPP or residual ACF.\n")
    }
  }

  # Plots last, so the text summary is not buried: trace + rank (per group), pairs, ACF, PPC - one at a time
  all_plots <- NULL
  if (plots) {
    all_plots <- c(plot_trace(fit, show = FALSE),
                   list("pairs: hyperparameters" = plot_pairs(fit, show = FALSE),
                        "acf: hyperparameters" = plot_acf(fit, show = FALSE)),
                   if (!is.null(pp)) pp$plots)
    .page(all_plots, pager)
  }

  invisible(list(summary = summary_row, sampler = samp, rhat_ess = re,
                 coda = cd, ppc = pp, plots = all_plots, thresholds = thr))
}


# 8. COMPARE SEVERAL RUNS ####
# fits    = named list of tmbstan fits
# derived = optional named list (same names) of derived_post() outputs
# dat     = optional dat list (used for every run; needs same observations in each)
compare_fits <- function(fits, derived = NULL, dat = NULL, thr = diag_thresholds()) {
  stopifnot(is.list(fits), !is.null(names(fits)))
  rows <- lapply(names(fits), function(n)
    check_fit(fits[[n]], derived[[n]], dat, name = n, thr = thr, verbose = FALSE)$summary)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


# 9. COMPARE POSTERIORS ACROSS RUNS (prior sensitivity) ####
# Question answered: "did changing the prior change the posterior?" (compare_fits() only
# compares convergence/fit). Default parameters = the hyperparameters, which include the
# sd parameters carrying the priors (logSMAX_sd / logSREP_sd, Alpha_sd).

# Save a small file of hyperparameter draws from a fit, so runs can be fitted one at a time
# and compared later without keeping the (large) fit objects.
save_hyper_draws <- function(fit, file = NULL, pars = NULL) {
  d <- posterior::as_draws_df(fit)
  vars <- posterior::variables(d)
  if (is.null(pars)) pars <- intersect(.hyper_groups, unique(.base(vars)))
  sel <- setdiff(vars[.base(vars) %in% pars | vars %in% pars], "lp__")
  out <- posterior::subset_draws(d, variable = sel)
  if (!is.null(file)) saveRDS(out, file)
  invisible(out)
}

# fits   = named list (>= 2). Each element: a stanfit, a draws object, or the path of an .rds
#          file written by save_hyper_draws().
# base   = run (name or position) the others are compared with.
# priors = optional: list(<run> = list(<variable> = function(x) prior density)), drawn as dashed
#          lines over the posterior densities (variable = exact name, e.g. "logSMAX_sd").
# Returns list(table, vs_base, plots).
#   table   : mean, sd, 2.5%, median, 97.5% per run and parameter
#   vs_base : shift_sd = (mean - base mean) / base sd; median_shift_sd (same for the median, better
#             for skewed sd parameters); sd_ratio and width_ratio (95% interval width) vs base
compare_posteriors <- function(fits, pars = NULL, base = 1, priors = NULL,
                               thr = diag_thresholds(), show = TRUE, pager = TRUE, verbose = TRUE) {
  stopifnot(is.list(fits), !is.null(names(fits)), length(fits) >= 2)
  if (is.numeric(base)) base <- names(fits)[base]
  if (!base %in% names(fits)) stop("`base` must be one of: ", paste(names(fits), collapse = ", "))

  drs <- lapply(fits, function(x) {
    if (is.character(x) && length(x) == 1) x <- readRDS(x)
    posterior::as_draws_df(x)
  })
  common <- Reduce(intersect, lapply(drs, posterior::variables))
  if (is.null(pars)) pars <- intersect(.hyper_groups, unique(.base(common)))
  sel <- setdiff(common[.base(common) %in% pars | common %in% pars], "lp__")
  if (!length(sel)) stop("No parameters in common across runs matching `pars`.")
  mats <- lapply(drs, function(d) posterior::as_draws_matrix(d)[, sel, drop = FALSE])

  q <- function(m, p) apply(m, 2, stats::quantile, probs = p, names = FALSE)
  tab <- do.call(rbind, lapply(names(mats), function(r) {
    m <- mats[[r]]
    data.frame(run = r, variable = colnames(m), mean = colMeans(m), sd = apply(m, 2, stats::sd),
               q025 = q(m, 0.025), median = q(m, 0.5), q975 = q(m, 0.975), row.names = NULL)
  }))

  b <- tab[tab$run == base, ]
  vs <- do.call(rbind, lapply(setdiff(names(mats), base), function(r) {
    a <- tab[tab$run == r, ]
    i <- match(a$variable, b$variable)
    data.frame(run = r, base = base, variable = a$variable,
               shift_sd        = (a$mean - b$mean[i]) / b$sd[i],
               median_shift_sd = (a$median - b$median[i]) / b$sd[i],
               sd_ratio        = a$sd / b$sd[i],
               width_ratio     = (a$q975 - a$q025) / (b$q975[i] - b$q025[i]), row.names = NULL)
  }))
  vs$flag <- .flag(abs(vs$shift_sd) > thr$shift_sd |
                   vs$sd_ratio < thr$sd_ratio[1] | vs$sd_ratio > thr$sd_ratio[2])
  vs <- vs[order(vs$run, -abs(vs$shift_sd)), ]

  # Density overlay, one plot per parameter group. sd parameters are bounded at 0, so their
  # densities use bounds = c(0, Inf) (needs ggplot2 >= 3.5.0; older versions just ignore it).
  plots <- list()
  groups <- .groups(sel)
  for (g in names(groups)) {
    v <- groups[[g]]
    long <- do.call(rbind, lapply(names(mats), function(r)
      data.frame(run = r, variable = rep(v, each = nrow(mats[[r]])),
                 value = as.vector(mats[[r]][, v, drop = FALSE]))))
    long$variable <- factor(long$variable, levels = v)
    long$run <- factor(long$run, levels = names(mats))
    bnd <- if (grepl("_sd$", g)) c(0, Inf) else c(-Inf, Inf)
    p <- ggplot2::ggplot(long, ggplot2::aes(x = value, colour = run, fill = run)) +
      suppressWarnings(ggplot2::geom_density(alpha = 0.15, bounds = bnd)) +
      ggplot2::facet_wrap(~variable, scales = "free", ncol = min(4, length(v))) +
      ggplot2::labs(x = NULL, y = "Density", title = paste(g, "- posterior by run"))
    if (!is.null(priors)) {
      pr <- do.call(rbind, lapply(intersect(names(priors), names(mats)), function(r)
        do.call(rbind, lapply(intersect(names(priors[[r]]), v), function(vn) {
          x <- long$value[long$variable == vn]
          xs <- seq(if (grepl("_sd$", vn)) 0 else min(x), max(x), length.out = 200)
          data.frame(run = factor(r, levels = names(mats)), variable = factor(vn, levels = v),
                     value = xs, dens = priors[[r]][[vn]](xs))
        }))))
      if (!is.null(pr))
        p <- p + ggplot2::geom_line(data = pr, ggplot2::aes(x = value, y = dens, colour = run),
                                    linetype = "dashed", inherit.aes = FALSE)
    }
    plots[[paste("posteriors:", g)]] <- p
  }

  if (verbose) {
    .hdr(paste0("Posterior summary by run: ", paste(names(mats), collapse = " / ")))
    print(tab[order(factor(tab$variable, levels = sel), tab$run), ], digits = 3, row.names = FALSE)
    .hdr(paste0("Change relative to base run '", base, "'"))
    print(vs, digits = 3, row.names = FALSE)
    cat(sprintf("(CHECK = |mean shift| > %.2f base posterior sd, or sd ratio outside [%.2f, %.2f]. For skewed sd parameters also read median_shift_sd and width_ratio.)\n",
                thr$shift_sd, thr$sd_ratio[1], thr$sd_ratio[2]))
  }
  if (show) .page(plots, pager)
  invisible(list(table = tab, vs_base = vs, plots = plots))
}