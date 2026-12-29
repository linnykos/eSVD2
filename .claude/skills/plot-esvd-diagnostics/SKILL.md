---
name: plot-esvd-diagnostics
description: Use when checking or plotting a finished eSVD-DE fit (an `eSVD` object of the `eSVD2` package) — diagnostic plots, whether a fit looks right, genes at the over-dispersion cap, calibration of the p-values, sensitivity to `cap_multiplier`, or a volcano plot of the results. Fitting and tuning are in fit-esvd.
---

# Diagnostic plots for eSVD-DE

The diagnostics answer four questions in order: did the fit converge, is the
over-dispersion set by the data or by the cap, does the assumed variance cover
the counts, and do the calls survive the choices made. A check that fails
changes how the later plots read, so keep the order.

- **State the number beside each plot**, compared with its reference value below.
  A plot alone does not support a verdict.
- **Reference values are guides.** They come from simulations and from one real
  cohort, the ASD article (31 donors, 13,302 cells, 6,599 genes, `k = 30`), and
  they are not pass marks.
- **`seurat_obj` is the object that was fitted.** A default fit holds no counts, so
  sections 3 and 6 rebuild them from it, and stop if its metadata changed.
- **Leave out genes that were not analyzed.** They carry `NA` estimates and a
  placeholder p-value of 1, and naming one in `genes =` is an error.

Install `ggplot2` and `ggrepel` if missing:
`install.packages(c("ggplot2", "ggrepel"))`. Save a figure with
`ggplot2::ggsave("name.png", plot1, width = 7, height = 5)`, and look at every
saved figure before describing it.

## Setup

```r
fit <- esvd_obj[[esvd_obj$latest_Fit]]
result_df <- eSVD2::report_results(esvd_obj)
result_df <- result_df[!is.na(result_df$nuisance_status), ]  # analyzed genes
result_df <- result_df[order(result_df$log10pvalue, decreasing = TRUE), ]
```

If `nuisance_status` is `NA` for every gene, the object predates eSVD2 1.2.0:
stop, and tell the user that it has to be refitted.

## 1. Convergence

```r
loss_vec <- fit$loss
num_iter <- length(loss_vec)
c(num_iter = num_iter,
  max_iter = esvd_obj$param$fit_Second_max_iter,
  last_change = abs(diff(utils::tail(loss_vec, 2))) /
    max(1, abs(loss_vec[num_iter - 1])))
```

Healthy: fewer iterations than `max_iter`, or all of them with a last change
within 10 times `tol` (1e-6). Above that, refit with a larger `max_iter`.
In a simulated cohort that stopped at 2 times `tol`, running to convergence gave the same
calls.

## 2. Over-dispersion against the cap

```r
prop.table(table(result_df$nuisance_status))

for(x_axis in c("mean_expression", "sparsity", "log10pvalue")){
  plot1 <- eSVD2::plot_nuisance(input_obj = esvd_obj, x_axis = x_axis)
  plot(plot1)
}
```

Each point is a gene. The y-axis is its rate over its median library size, and
**higher is less over-dispersed**. The dashed line is the cap.

| Look at | Healthy | Concern |
|---|---|---|
| Share `capped` or `boundary` | A minority (about 11% in simulations) | A majority: the cap sets the over-dispersion, not the data. The ASD article had 73% |
| `mean_expression`, `sparsity` | Genes on the line are lowly expressed and sparse | Genes on the line at every expression level |
| `log10pvalue` | The most significant genes are below the line | The top genes sit on the line, so their significance depends on the cap |
| `failed` | None | Any: the rate is the floor and not an estimate. List the genes |

`plot_nuisance(..., bool_uncapped = TRUE)` shows how far above the cap the
estimates ran. On a concern, section 6 becomes the main evidence, and a refit at a
smaller `k` is worth trying: a large `k` can absorb over-dispersion into the fit.

## 3. Fitted against observed counts

```r
plot1 <- eSVD2::plot_fitted_vs_observed(input_obj = esvd_obj,
                                        seurat_obj = seurat_obj,
                                        max_points = 50000)
plot(plot1)
mean(plot1$data$bool_outside)  # share of red points

plot1 <- eSVD2::plot_fitted_vs_observed(input_obj = esvd_obj,
                                        seurat_obj = seurat_obj,
                                        genes = result_df$genes[1:4],
                                        bool_draw_bars = TRUE)
plot(plot1)
tapply(plot1$data$bool_outside, plot1$data$gene, mean)
```

Each point is a cell and a gene. It is red when its count is more than 3 model
standard deviations from its fit.

| Share of red points | Reading |
|---|---|
| 1 to 2% | As expected of counts drawn from the model |
| About 5% or more | Over-dispersion is **under**estimated (the rate is too large): p-values are too small |
| Under 0.1% | Over-dispersion is **over**estimated: the test loses power |

Points that leave the diagonal together, on one side, are a problem of the fit
(`k`, or a missing covariate) and not of the over-dispersion. For the gene panels, add any
gene that the user cares about and the top gene with status `estimated`.

## 4. Calibration of the p-values

```r
z_vec <- esvd_obj$pvalue_list$gaussian_teststat[result_df$genes]
null_mean <- esvd_obj$pvalue_list$null_mean
null_sd <- esvd_obj$pvalue_list$null_sd

plot_df <- data.frame(z = z_vec)
null_df <- data.frame(z = seq(min(z_vec), max(z_vec), length.out = 500))
null_df$empirical <- stats::dnorm(null_df$z, mean = null_mean, sd = null_sd)
null_df$theoretical <- stats::dnorm(null_df$z)

plot1 <- ggplot2::ggplot(plot_df, ggplot2::aes(x = z))
plot1 <- plot1 + ggplot2::geom_histogram(
  ggplot2::aes(y = ggplot2::after_stat(density)), bins = 60, fill = "gray75"
)
plot1 <- plot1 + ggplot2::geom_line(
  data = null_df,
  mapping = ggplot2::aes(y = empirical, linetype = "Empirical null")
)
plot1 <- plot1 + ggplot2::geom_line(
  data = null_df,
  mapping = ggplot2::aes(y = theoretical, linetype = "N(0, 1)")
)
plot1 <- plot1 + ggplot2::labs(x = "Gaussianized test statistic",
                               y = "Density", linetype = NULL)
plot1 <- plot1 + ggplot2::theme_bw()
plot(plot1)

pvalue_theoretical <- 2 * stats::pnorm(-abs(z_vec))
c(method = esvd_obj$pvalue_list$method,
  null_mean = signif(null_mean, 3),
  null_sd = signif(null_sd, 3),
  num_empirical = sum(result_df$pvalue_adj <= 0.05),
  num_theoretical = sum(stats::p.adjust(pvalue_theoretical, "BH") <= 0.05))
```

Healthy: `method` is `"locfdr"`, and the empirical null follows the center of the
histogram, with the signal in the tails.

- **`null_sd` below 1 is common** (0.42 in the ASD article) and makes more genes
  significant than N(0, 1) would. Report both counts. When most calls exist
  only under the empirical null, mark this section a concern, say that the number of
  discoveries rests on that null, and name the genes that pass under both.
- A `null_mean` far from 0 relative to `null_sd` is a shift shared by most
  genes: suspect a missing covariate or confounding with depth.
- Any other `method` means that `locfdr` failed: the p-values are approximate.

## 5. Fold changes

```r
fold_df <- result_df
fold_df$mean_count <- fit$gene_mean_count_vec[fold_df$genes]
fold_df$significant <- factor(fold_df$pvalue_adj <= 0.05,
                              levels = c(FALSE, TRUE),
                              labels = c("FDR > 0.05", "FDR <= 0.05"))

# Standard error against expression
plot1 <- ggplot2::ggplot(fold_df, ggplot2::aes(x = mean_count, y = logFC_se,
                                               color = nuisance_status))
plot1 <- plot1 + ggplot2::geom_point(alpha = 0.5, size = 1)
plot1 <- plot1 + ggplot2::scale_x_log10()
plot1 <- plot1 + ggplot2::scale_y_log10()
plot1 <- plot1 + ggplot2::labs(x = "Mean count of the gene",
                               y = "Standard error of log2 fold change",
                               color = "Nuisance status")
plot1 <- plot1 + ggplot2::theme_bw()
plot(plot1)

mean_count_cuts <- stats::quantile(fold_df$mean_count, seq(0, 1, by = 0.2))
expression_fifth <- cut(fold_df$mean_count, breaks = mean_count_cuts,
                        include.lowest = TRUE)
tapply(fold_df$logFC_se, expression_fifth, stats::median, na.rm = TRUE)

# Volcano
label_df <- fold_df[seq_len(min(15, sum(fold_df$pvalue_adj <= 0.05))), ]
plot1 <- ggplot2::ggplot(fold_df, ggplot2::aes(x = logFC, y = log10pvalue))
plot1 <- plot1 + ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                                     color = "gray50")
plot1 <- plot1 + ggplot2::geom_point(ggplot2::aes(color = significant),
                                     alpha = 0.6, size = 1.2)
plot1 <- plot1 + ggplot2::scale_color_manual(
  values = c("FDR > 0.05" = "gray60", "FDR <= 0.05" = "#e34948"),
  drop = FALSE
)
plot1 <- plot1 + ggrepel::geom_text_repel(data = label_df,
                                          ggplot2::aes(label = genes),
                                          size = 3)
plot1 <- plot1 + ggplot2::labs(x = "log2 fold change (case over control)",
                               y = "-log10 p-value", color = NULL)
plot1 <- plot1 + ggplot2::theme_bw()
plot(plot1)

# Significant genes whose fold change has the opposite sign to the statistic
sig_genes <- fold_df$genes[fold_df$pvalue_adj <= 0.05]
sig_genes[sign(fold_df[sig_genes, "logFC"]) !=
            sign(esvd_obj$teststat_vec[sig_genes])]
```

Healthy: the standard error falls as expression rises (from 0.41 to 0.15 between
the lowest and highest fifth of genes in the ASD article), and no significant
gene is in the last list.

The two axes of the volcano are **different estimators**, so its points do not lie on the usual
funnel and a significant gene may have a small fold change. Name such genes to
the user. If every `logFC` is `NA`, the reason is in
`esvd_obj$param$log2fc_error`; skip this section.

## 6. Sensitivity to the cap

The factorization does not depend on the cap, so this needs no refit.

```r
default_genes <- result_df$genes[result_df$pvalue_adj <= 0.05]
analyzed_genes <- result_df$genes

cap_list <- lapply(c(1, 3, 10, 30, Inf), function(cap_multiplier){
  cap_obj <- eSVD2::recompute_pvalue(input_obj = esvd_obj,
                                     cap_multiplier = cap_multiplier,
                                     seurat_obj = seurat_obj)
  fdr_vec <- cap_obj$pvalue_list$fdr_vec[analyzed_genes]
  cap_genes <- analyzed_genes[fdr_vec <= 0.05]
  summary_df <- data.frame(
    cap_multiplier = cap_multiplier,
    num_capped = cap_obj$param$nuisance_num_capped,
    num_significant = length(cap_genes),
    num_shared = length(intersect(cap_genes, default_genes)),
    null_sd = cap_obj$pvalue_list$null_sd,
    cor_teststat = stats::cor(cap_obj$teststat_vec[analyzed_genes],
                              esvd_obj$teststat_vec[analyzed_genes])
  )
  list(genes = cap_genes, summary_df = summary_df)
})
do.call(rbind, lapply(cap_list, function(res){ res$summary_df }))

# Significant at the default, but not at every cap
stable_genes <- Reduce(intersect, lapply(cap_list, function(res){ res$genes }))
setdiff(default_genes, stable_genes)
```

Read `num_shared`, not only `num_significant`: similar counts can hide different
genes. Every cap above the largest estimated rate gives identical results. In the ASD article the default gave 244 genes and no cap gave 304, with 142 shared.
When the calls move, name the genes that do not hold at every cap. Keep the cap at its default
unless there is a reason other than the number of discoveries.

## Verdict

End with one line per section (the number, its reference value, and fine or
concern), then an overall verdict, then the next step for each concern: a
larger `max_iter`, another `k`, a missing covariate, or genes to report as
provisional. The verdict is complete when all six sections are accounted for,
including any that was skipped and why.
