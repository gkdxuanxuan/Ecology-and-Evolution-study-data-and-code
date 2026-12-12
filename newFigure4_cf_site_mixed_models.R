setwd("D:/A_师姐文章/原始处理数据/111")
# Figure 4c,f: site random-intercept models
# Put this script and the two input CSVs in the same working directory.
pkgs <- c("lme4", "lmerTest", "ggplot2", "patchwork")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
out <- "Figure4_cf_mixed_models"
dir.create(out, showWarnings = FALSE)
a <- read.csv("Figure4_alpha_diversity_per_sample_R.csv", check.names = FALSE)
g <- read.csv("3.group.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM")
stopifnot(!anyDuplicated(g$ID), !anyDuplicated(a[c("ID", "Method")]))
z <- merge(a, g, by = "ID", suffixes = c("", "_check"))
stopifnot(nrow(z) == nrow(a), all(z$site == z$site_check),
          all(z$season == z$season_check))
e <- subset(a, Method == "eDNA")
m <- subset(a, Method == "Morphological identification")
d <- merge(e, m, by = c("ID", "site", "season"), suffixes = c("_e", "_m"))
stopifnot(nrow(d) == 39)
d$site <- factor(d$site)
plots <- list(); results <- list(); fits <- list()
for (metric in c("Genus_richness", "Shannon")) {
  dat <- data.frame(ID = d$ID, site = d$site, Period = factor(d$season),
                    x = d[[paste0(metric, "_e")]], y = d[[paste0(metric, "_m")]])
  stopifnot(all(is.finite(dat$x)), all(is.finite(dat$y)))
  fit <- lmerTest::lmer(y ~ x + (1 | site), data = dat, REML = TRUE)
  fits[[metric]] <- fit
  s <- coef(summary(fit))["x", ]
  # Satterthwaite df for slope inference and its t-based confidence interval.
  ci <- s["Estimate"] + c(-1, 1) * qt(.975, s["df"]) * s["Std. Error"]
  vc <- as.data.frame(lme4::VarCorr(fit))
  site_var <- vc$vcov[vc$grp == "site"]
  residual_var <- sigma(fit)^2
  fixed_var <- var(as.vector(model.matrix(fit) %*% lme4::fixef(fit)))
  total_var <- fixed_var + site_var + residual_var
  results[[metric]] <- data.frame(
    Metric = metric, N = nrow(dat), Sites = nlevels(dat$site),
    Slope = s["Estimate"], SE = s["Std. Error"], df = s["df"],
    t = s["t value"], P = s["Pr(>|t|)"], CI_low = ci[1], CI_high = ci[2],
    Site_variance = site_var, Residual_variance = residual_var,
    R2_marginal = fixed_var / total_var,
    R2_conditional = (fixed_var + site_var) / total_var,
    Singular = lme4::isSingular(fit), row.names = NULL)
  # Fixed-effect mean curve; pointwise approximate 95% Wald confidence band.
  grid <- data.frame(x = seq(min(dat$x), max(dat$x), length.out = 200))
  X <- model.matrix(~ x, grid)
  grid$fit <- as.vector(X %*% lme4::fixef(fit))
  grid$se <- sqrt(rowSums((X %*% as.matrix(vcov(fit))) * X))
  grid$low <- grid$fit - qnorm(.975) * grid$se
  grid$high <- grid$fit + qnorm(.975) * grid$se
  ptext <- if (s["Pr(>|t|)"] < .001) "P < 0.001" else sprintf("P = %.3f", s["Pr(>|t|)"])
  label <- paste0(sprintf("Slope = %.3f", s["Estimate"]), "\n", ptext)
  title <- if (metric == "Genus_richness") "(c) Genus richness" else "(f) Shannon-Wiener index"
  plots[[metric]] <- ggplot2::ggplot(dat, ggplot2::aes(x, y)) +
    ggplot2::geom_ribbon(data = grid,
                        inherit.aes = FALSE, mapping = ggplot2::aes(x = x, ymin = low, ymax = high),
                        fill = "#F7CBD0", alpha = .45) +
    ggplot2::geom_line(data = grid, ggplot2::aes(x, fit), inherit.aes = FALSE,
                      color = "#E98792", linewidth = .9) +
    ggplot2::geom_point(color = "#2677A6", size = 2.7) +
    ggplot2::annotate("text", x = Inf, y = Inf, label = label,
                     hjust = 1.08, vjust = 1.15, size = 4.5) +
    ggplot2::labs(title = title, x = "eDNA", y = "Morphological identification") +
    ggplot2::theme_classic(base_size = 14)
  pdf(file.path(out, paste0(metric, "_diagnostics.pdf")), width = 8, height = 4)
  par(mfrow = c(1, 2))
  plot(fitted(fit), resid(fit), xlab = "Fitted", ylab = "Residuals"); abline(h = 0, lty = 2)
  qqnorm(resid(fit)); qqline(resid(fit))
  dev.off()
  # Sensitivity checks for only five sites and shared sampling periods.
  sink(file.path(out, paste0(metric, "_model_details.txt")))
  print(summary(fit))
  cat("\nSite fixed-effect sensitivity\n")
  print(summary(lm(y ~ x + site, dat)))
  cat("\nPeriod-adjusted sensitivity (different conditional estimand)\n")
  print(summary(lmerTest::lmer(y ~ x + Period + (1 | site), dat, REML = TRUE)))
  cat("\nResidual Shapiro-Wilk test (interpret with diagnostic plots)\n")
  print(shapiro.test(resid(fit)))
  sink()
}
results <- do.call(rbind, results)
write.csv(results, file.path(out, "Figure4_cf_model_statistics.csv"), row.names = FALSE)
write.csv(d, file.path(out, "Figure4_cf_paired_data.csv"), row.names = FALSE)
saveRDS(fits, file.path(out, "Figure4_cf_models.rds"))
p <- patchwork::wrap_plots(plots, ncol = 2)
ggplot2::ggsave(file.path(out, "Figure4_cf_site_mixed_models.png"), p, width = 10, height = 4.6, dpi = 300)
ggplot2::ggsave(file.path(out, "Figure4_cf_site_mixed_models.pdf"), p, width = 10, height = 4.6)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
print(results)
cat("\nCheck singular fits and residual diagnostics before final reporting.\n")
# Richness model checks
if (!requireNamespace("DHARMa", quietly = TRUE)) {
  install.packages("DHARMa")
}

check_dir <- file.path(out, "Richness_checks")
dir.create(check_dir, recursive = TRUE, showWarnings = FALSE)

dat <- data.frame(
  ID = d$ID,
  site = factor(d$site),
  x = d$Genus_richness_e,
  y = d$Genus_richness_m
)

# 1. Original linear mixed model
fit_lmm <- lmerTest::lmer(
  y ~ x + (1 | site), data = dat, REML = TRUE
)

get_lmm_stats <- function(fit) {
  s <- coef(summary(fit))["x", ]
  data.frame(
    Slope = unname(s["Estimate"]),
    SE = unname(s["Std. Error"]),
    P = unname(s["Pr(>|t|)"]),
    Singular = lme4::isSingular(fit)
  )
}

# 2. Leave-one-sample-out sensitivity
# These refits assess influence; they do not justify deleting samples.
loo <- do.call(rbind, lapply(seq_len(nrow(dat)), function(i) {
  tryCatch({
    fit <- lmerTest::lmer(
      y ~ x + (1 | site), data = dat[-i, ], REML = TRUE
    )
    data.frame(
      Omitted_ID = dat$ID[i],
      get_lmm_stats(fit),
      Error = NA_character_
    )
  }, error = function(e) {
    data.frame(
      Omitted_ID = dat$ID[i],
      Slope = NA_real_, SE = NA_real_, P = NA_real_,
      Singular = NA, Error = conditionMessage(e)
    )
  })
}))

write.csv(
  loo, file.path(check_dir, "Richness_leave_one_out.csv"),
  row.names = FALSE
)

# 3. Poisson random-intercept model for count data
# Centering changes the intercept, not the slope.
dat$x_centered <- dat$x - mean(dat$x)

fit_pois <- lme4::glmer(
  y ~ x_centered + (1 | site),
  data = dat,
  family = poisson(link = "log"),
  control = lme4::glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000)
  )
)

s <- coef(summary(fit_pois))["x_centered", ]
ci <- unname(s["Estimate"]) +
  c(-1, 1) * qnorm(0.975) * unname(s["Std. Error"])

poisson_stats <- data.frame(
  Log_slope = unname(s["Estimate"]),
  SE = unname(s["Std. Error"]),
  P = unname(s["Pr(>|z|)"]),
  Ratio_per_additional_eDNA_genus = exp(unname(s["Estimate"])),
  Ratio_CI_low = exp(ci[1]),
  Ratio_CI_high = exp(ci[2]),
  Singular = lme4::isSingular(fit_pois)
)

write.csv(
  poisson_stats,
  file.path(check_dir, "Richness_Poisson_statistics.csv"),
  row.names = FALSE
)

# 4. Simulation-based Poisson diagnostics
sim <- DHARMa::simulateResiduals(
  fittedModel = fit_pois,
  n = 1000,
  refit = FALSE,
  seed = 20261103
)

pdf(
  file.path(check_dir, "Richness_Poisson_diagnostics.pdf"),
  width = 9, height = 5
)
plot(sim)
dev.off()

# 5. Save model summaries and diagnostic tests
capture.output({
  cat("Original linear mixed model\n")
  print(summary(fit_lmm))
  
  cat("\nLeave-one-sample-out results\n")
  print(loo)
  
  cat("\nPoisson mixed model\n")
  print(summary(fit_pois))
  
  cat("\nPoisson convergence messages\n")
  print(fit_pois@optinfo$conv)
  
  cat("\nDHARMa uniformity test\n")
  print(DHARMa::testUniformity(sim))
  
  cat("\nDHARMa dispersion test\n")
  print(DHARMa::testDispersion(sim))
  
  cat("\nDHARMa outlier test\n")
  print(DHARMa::testOutliers(sim))
}, file = file.path(check_dir, "Richness_check_details.txt"))

cat("\n检查结果保存于：\n")
print(normalizePath(check_dir))
print(get_lmm_stats(fit_lmm))
print(poisson_stats)
