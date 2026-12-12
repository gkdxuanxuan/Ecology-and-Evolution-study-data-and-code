# Run with Rscript rarefaction_sensitivity.R INPUT_DIRECTORY OUTPUT_DIRECTORY
# Or source in R after setting input_dir to the folder containing the CSV files.
args <- commandArgs(trailingOnly = TRUE)
if (!exists("input_dir")) input_dir <- if (length(args)) args[1] else getwd()
out_dir <- if (length(args) >= 2) args[2] else file.path(input_dir, "未抽平敏感性分析")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (pkg in c("vegan", "lmerTest")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Please install package: ", pkg)
}
read_input <- function(name) {
  read.csv(file.path(input_dir, name), check.names = FALSE, fileEncoding = "UTF-8-BOM")
}
group <- read_input("3.group.csv")
periods <- c("14_Spring", "14_Summer", "14_Autumn", "14_Winter",
             "15_Spring", "15_Summer", "15_Autumn", "15_Winter")
group$Period <- factor(group$season, levels = periods)
group$site <- factor(group$site)
ids <- as.character(group$ID)
events <- as.integer(group$Period)
stopifnot(length(ids) == 39, !anyDuplicated(ids), !anyNA(events), nlevels(group$site) == 5)
tax <- read_input("2.Dphyto_tax_filtered.csv")
micro_tax <- read_input("2.DTAXA-JJ-ZH_规范化.csv")
raw <- read_input("1.D重新筛选_ASV丰度表_未抽平.csv")
rare <- read_input("2.D_ASV丰度表_856reads抽平_329ASV_Richness显著.csv")
micro <- read_input("2.D原始镜检-细胞丰度.csv")
clean_genus <- function(x) {
  x <- sub("^g__", "", trimws(as.character(x)))
  x[is.na(x) | x == "" | grepl("^(norank|unclassified|uncultured|unknown|NA)$", x, ignore.case = TRUE)] <- NA_character_
  x
}
make_matrix <- function(abund, taxonomy) {
  stopifnot(!anyDuplicated(abund[[1]]), !anyDuplicated(taxonomy[[1]]), all(ids %in% names(abund)))
  idx <- match(abund[[1]], taxonomy[[1]])
  if (anyNA(idx)) stop("Unmatched taxonomy IDs: ", paste(abund[[1]][is.na(idx)], collapse = ", "))
  genus <- clean_genus(taxonomy$Genus[idx])
  counts <- as.matrix(abund[, ids, drop = FALSE])
  storage.mode(counts) <- "numeric"
  stopifnot(all(is.finite(counts)), all(counts >= 0))
  keep <- !is.na(genus)
  mat <- t(rowsum(counts[keep, , drop = FALSE], genus[keep], reorder = TRUE))
  stopifnot(all(rowSums(mat) > 0))
  mat
}
stopifnot(nrow(raw) == 380, nrow(rare) == 329,
          all(colSums(rare[, ids]) == 856), all(rare[[1]] %in% raw[[1]]))
raw_matched <- as.matrix(raw[match(rare[[1]], raw[[1]]), ids])
stopifnot(all(as.matrix(rare[, ids]) <= raw_matched))
matrices <- list(Rarefied = make_matrix(rare, tax), Non_rarefied = make_matrix(raw, tax),
                 Morphology = make_matrix(micro, micro_tax))
depth <- data.frame(ID = ids, Site = group$site, Period = group$Period,
                    Non_rarefied_reads = colSums(raw[, ids]), Rarefied_reads = colSums(rare[, ids]))
alpha <- lapply(matrices, function(mat) data.frame(ID = ids, Site = group$site,
                 Period = group$Period, Genus_richness = rowSums(mat > 0),
                 Shannon = vegan::diversity(mat)))
alpha_all <- do.call(rbind, lapply(names(alpha), function(nm) cbind(Dataset = nm, alpha[[nm]])))
alpha_summary <- do.call(rbind, lapply(names(alpha), function(nm) {
  do.call(rbind, lapply(c("Genus_richness", "Shannon"), function(metric) {
    do.call(rbind, lapply(periods, function(period) {
      values <- alpha[[nm]][alpha[[nm]]$Period == period, metric]
      data.frame(Dataset = nm, Metric = metric, Period = period, N = length(values),
                 Mean = mean(values), SD = sd(values))
    }))
  }))
}))
anova_results <- list()
lmm_results <- list()
models <- list()
for (nm in names(alpha)) {
  for (metric in c("Genus_richness", "Shannon")) {
    dat <- data.frame(y = alpha[[nm]][[metric]], Period = group$Period)
    fit <- aov(y ~ Period, data = dat)
    tab <- summary(fit)[[1]]
    anova_results[[paste(nm, metric)]] <- data.frame(Dataset = nm, Metric = metric,
      F_value = tab$`F value`[1], df1 = tab$Df[1], df2 = tab$Df[2], P_value = tab$`Pr(>F)`[1])
    if (nm != "Morphology") {
      dat <- data.frame(y = alpha$Morphology[[metric]], x = alpha[[nm]][[metric]], site = group$site)
      fit <- lmerTest::lmer(y ~ x + (1 | site), data = dat, REML = TRUE)
      slope <- lmerTest::contest1D(fit, c(0, 1), confint = TRUE)
      lmm_results[[paste(nm, metric)]] <- data.frame(Dataset = nm, Metric = metric,
        N = nrow(dat), N_sites = nlevels(dat$site), Slope = slope$Estimate,
        CI_low = slope$lower, CI_high = slope$upper, P_value = slope$`Pr(>|t|)`,
        DF = slope$df, Singular = lme4::isSingular(fit))
      models[[paste(nm, metric)]] <- fit
    }
  }
}
anova_results <- do.call(rbind, anova_results)
lmm_results <- do.call(rbind, lmm_results)
# Reuse identical sample-level, within-site permutations across datasets.
set.seed(20260909)
permutations <- permute::shuffleSet(nrow(group), nset = 9999,
  control = permute::how(blocks = group$site))
distances <- lapply(matrices, function(mat) vegan::vegdist(sqrt(vegan::decostand(mat, "total")), "bray"))
permanova <- do.call(rbind, lapply(names(distances), function(nm) {
  d <- distances[[nm]]
  tab <- vegan::adonis2(d ~ Period, data = group, permutations = permutations)
  data.frame(Dataset = nm, R2 = tab$R2[1], F_value = tab$F[1], P_value = tab$`Pr(>F)`[1],
             Permutations = 9999, Seed = 20260909)
}))
site_rows <- split(seq_len(nrow(group)), group$site)
pairs <- do.call(cbind, lapply(unique(as.character(group$site)), function(st) {
  combn(which(as.character(group$site) == st), 2)
}))
first <- pairs[1, ]; second <- pairs[2, ]
interval <- abs(events[first] - events[second])
stopifnot(length(interval) == 133)
set.seed(20261109)
permuted_intervals <- replicate(9999, {
  e <- events
  for (rows in site_rows) e[rows] <- events[rows[sample.int(length(rows))]]
  abs(e[first] - e[second])
})
mantel <- do.call(rbind, lapply(names(distances), function(nm) {
  d <- as.matrix(distances[[nm]])
  values <- d[cbind(first, second)]
  r <- cor(interval, values)
  perm_r <- drop(cor(permuted_intervals, values))
  data.frame(Dataset = nm, N_samples = length(ids), N_sites = 5, N_pairs = length(values),
    Mantel_r = r, P_value = (1 + sum(abs(perm_r) >= abs(r) - 1e-12))/10000,
    Permutations = 9999, Seed = 20261109, Alternative = "two-sided")
}))
consistency <- do.call(rbind, lapply(c("Genus_richness", "Shannon"), function(metric) {
  data.frame(Metric = metric,
    Sample_Spearman_rho = cor(alpha$Rarefied[[metric]], alpha$Non_rarefied[[metric]], method = "spearman"),
    Period_mean_Spearman_rho = cor(tapply(alpha$Rarefied[[metric]], group$Period, mean),
                                tapply(alpha$Non_rarefied[[metric]], group$Period, mean), method = "spearman"))
}))
audit <- data.frame(Check = c("Raw ASVs", "Rarefied ASVs", "Raw total reads", "Raw minimum depth", "Raw maximum depth",
                             "Raw identified genera", "Rarefied identified genera", "Rarefied counts bounded by raw counts"),
  Value = as.character(c(nrow(raw), nrow(rare), sum(depth$Non_rarefied_reads), min(depth$Non_rarefied_reads),
                        max(depth$Non_rarefied_reads), ncol(matrices$Non_rarefied), ncol(matrices$Rarefied), TRUE)))
outputs <- list(Data_audit = audit, Read_depth = depth, Alpha_per_sample = alpha_all,
                Alpha_period_summary = alpha_summary, Alpha_ANOVA = anova_results,
                Between_method_LMM = lmm_results, PERMANOVA = permanova,
                Within_site_Mantel = mantel, Alpha_consistency = consistency)
for (nm in names(outputs)) write.csv(outputs[[nm]], file.path(out_dir, paste0(nm, ".csv")), row.names = FALSE)
saveRDS(models, file.path(out_dir, "LMM_models.rds"))
pdf(file.path(out_dir, "Alpha_temporal_trends.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2), mar = c(7, 4, 2, 1))
for (metric in c("Genus_richness", "Shannon")) {
  means <- sapply(alpha[c("Rarefied", "Non_rarefied")], function(z) tapply(z[[metric]], z$Period, mean))
  matplot(seq_len(8), means, type = "b", pch = c(16, 17), lty = 1, col = c("#4068B2", "#D65D32"),
          xaxt = "n", xlab = "", ylab = metric)
  axis(1, at = 1:8, labels = periods, las = 2, cex.axis = .8)
  legend("topleft", legend = colnames(means), col = c("#4068B2", "#D65D32"), pch = c(16, 17), lty = 1, bty = "n")
}
dev.off()
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
print(audit); print(lmm_results); print(permanova); print(mantel); print(consistency)
