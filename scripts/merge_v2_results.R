#!/usr/bin/env Rscript
# Merge sharded Plan 1 simulation outputs from results/v2/, generate summary
# tables (including the Disagreement Quadrant and practitioner rules of thumb),
# and create Plan 1 publication figures.
#
# Usage:
#   Rscript scripts/merge_v2_results.R --reps 200 --dir results/v2

parse_cli <- function(args) {
  opts <- list(reps = 200L, dir = file.path("results", "v2"))
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--reps" && i < length(args)) {
      opts$reps <- as.integer(args[i + 1L]); i <- i + 2L
    } else if (args[i] == "--dir" && i < length(args)) {
      opts$dir <- args[i + 1L]; i <- i + 2L
    } else {
      stop("Unknown argument: ", args[i])
    }
  }
  opts
}

opts <- parse_cli(commandArgs(trailingOnly = TRUE))
all_scenarios <- c("S1", "S2", "S3", "S4", "S5")
scenario_labels <- c(
  S1 = "S1: No heterogeneity",
  S2 = "S2: Covariate shift only",
  S3 = "S3: Slope heterogeneity only",
  S4 = "S4: Combined heterogeneity",
  S5 = "S5: Nonlinear + covariate shift"
)

merge_suite <- function(prefix, reps, dir) {
  files <- file.path(dir, sprintf("%s_%s_mc%d.csv", prefix, tolower(all_scenarios), reps))
  present <- files[file.exists(files)]
  if (length(present) == 0L) {
    all_path <- file.path(dir, sprintf("%s_all_mc%d.csv", prefix, reps))
    if (file.exists(all_path)) return(read.csv(all_path, stringsAsFactors = FALSE))
    return(NULL)
  }
  df <- do.call(rbind, lapply(present, read.csv, stringsAsFactors = FALSE))
  df$scenario_id <- factor(df$scenario_id, levels = all_scenarios)
  df <- df[order(df$scenario_id, df$p, df$rho, df$G, df$total_n, df$pattern), ]
  df$scenario_id <- as.character(df$scenario_id)
  out_file <- file.path(dir, sprintf("%s_all_mc%d.csv", prefix, reps))
  write.csv(df, out_file, row.names = FALSE)
  cat(sprintf("Merged %d rows -> %s\n", nrow(df), out_file))
  df
}

main_df <- merge_suite("main_grid", opts$reps, opts$dir)
pext_df <- merge_suite("p_extension", opts$reps, opts$dir)
mix_df  <- merge_suite("mixed_benchmark", opts$reps, opts$dir)

md_lines <- c(
  sprintf("# Plan 1 Simulation Summary (mc%d)", opts$reps),
  ""
)

fmt_table <- function(df, digits = 3L) {
  out <- df
  for (nm in names(out)) {
    if (is.numeric(out[[nm]])) out[[nm]] <- round(out[[nm]], digits)
  }
  c("```", capture.output(print(out, row.names = FALSE)), "```", "")
}

if (!is.null(main_df)) {
  ret <- main_df[!main_df$degenerate, ]
  # Overall scenario summary (medians across retained settings).
  s_rows <- lapply(all_scenarios, function(sc) {
    d <- ret[ret$scenario_id == sc, ]
    if (nrow(d) == 0L) return(NULL)
    data.frame(
      scenario = sc,
      retained = nrow(d),
      med_z_drift = median(d$mean_z_drift, na.rm = TRUE),
      med_prac_drift = median(d$mean_prac_drift, na.rm = TRUE),
      med_css = median(d$mean_css, na.rm = TRUE),
      med_tpg_oos_m1 = median(d$mean_tpg_oos_m1, na.rm = TRUE),
      med_ssr = median(d$mean_ssr, na.rm = TRUE),
      share_ssr_lt1 = mean(d$share_ssr_below_1, na.rm = TRUE),
      mean_f_rej = mean(d$f_rejection_rate, na.rm = TRUE),
      disagree_f_only = mean(d$disagree_f_only, na.rm = TRUE),
      disagree_diag_only = mean(d$disagree_diag_only, na.rm = TRUE)
    )
  })
  overall_tab <- do.call(rbind, s_rows)
  write.csv(overall_tab, file.path(opts$dir, "table1_main_scenario_summary.csv"), row.names = FALSE)
  md_lines <- c(md_lines, "## 1. Main Grid Scenario Summary (p = 2, rho = 0.2)", fmt_table(overall_tab, 4L))

  # Rules of thumb: S1 sign-flip risk and Z-drift by minimum group size bins.
  s1 <- ret[ret$scenario_id == "S1", ]
  s1$min_n_bin <- cut(
    s1$min_group_size,
    breaks = c(0, 10, 25, 50, 100, 500, Inf),
    labels = c("5-10", "11-25", "26-50", "51-100", "101-500", "500+")
  )
  rot_rows <- lapply(levels(s1$min_n_bin), function(b) {
    d <- s1[s1$min_n_bin == b, ]
    if (nrow(d) == 0L) return(NULL)
    data.frame(
      min_n_bin = b,
      settings = nrow(d),
      med_z_drift = median(d$mean_z_drift, na.rm = TRUE),
      med_prac_drift = median(d$mean_prac_drift, na.rm = TRUE),
      mean_sign_flip_prob = mean(d$share_ssr_below_1, na.rm = TRUE),
      med_tpg_oos_m1 = median(d$mean_tpg_oos_m1, na.rm = TRUE)
    )
  })
  rot_tab <- do.call(rbind, rot_rows)
  write.csv(rot_tab, file.path(opts$dir, "table_rules_of_thumb_s1.csv"), row.names = FALSE)
  md_lines <- c(md_lines, "## 2. Practitioner Rules of Thumb (S1 Common-Slope Baseline by min n_g)", fmt_table(rot_tab, 4L))

  # Disagreement quadrant breakdown across n and scenario.
  dq_rows <- lapply(c("S1", "S2", "S3", "S4", "S5"), function(sc) {
    do.call(rbind, lapply(c(300L, 3000L, 30000L, 200000L), function(nv) {
      d <- ret[ret$scenario_id == sc & ret$total_n == nv, ]
      if (nrow(d) == 0L) return(NULL)
      data.frame(
        scenario = sc,
        total_n = nv,
        f_rej = mean(d$f_rejection_rate, na.rm = TRUE),
        med_z_drift = median(d$mean_z_drift, na.rm = TRUE),
        med_prac_drift = median(d$mean_prac_drift, na.rm = TRUE),
        med_tpg_oos = median(d$mean_tpg_oos_m1, na.rm = TRUE),
        disagree_f_only = mean(d$disagree_f_only, na.rm = TRUE),
        disagree_diag_only = mean(d$disagree_diag_only, na.rm = TRUE)
      )
    }))
  })
  dq_tab <- do.call(rbind, dq_rows)
  write.csv(dq_tab, file.path(opts$dir, "table_disagreement_quadrant.csv"), row.names = FALSE)
  md_lines <- c(md_lines, "## 3. F-Test vs. Diagnostic Disagreement by Scenario and Sample Size", fmt_table(dq_tab, 4L))
}

if (!is.null(pext_df)) {
  ret_p <- pext_df[!pext_df$degenerate, ]
  p_rows <- do.call(rbind, lapply(all_scenarios, function(sc) {
    do.call(rbind, lapply(sort(unique(ret_p$p)), function(pv) {
      do.call(rbind, lapply(sort(unique(ret_p$rho)), function(rv) {
        d <- ret_p[ret_p$scenario_id == sc & ret_p$p == pv & ret_p$rho == rv, ]
        if (nrow(d) == 0L) return(NULL)
        data.frame(
          scenario = sc,
          p = pv,
          rho = rv,
          med_z_drift_x1 = median(d$mean_z_drift_x1, na.rm = TRUE),
          med_z_drift_max = median(d$mean_z_drift_max, na.rm = TRUE),
          med_prac_x1 = median(d$mean_prac_drift_x1, na.rm = TRUE),
          med_tpg_oos = median(d$mean_tpg_oos_m1, na.rm = TRUE),
          mean_f_rej = mean(d$f_rejection_rate, na.rm = TRUE)
        )
      }))
    }))
  }))
  write.csv(p_rows, file.path(opts$dir, "table_p_extension_summary.csv"), row.names = FALSE)
  md_lines <- c(md_lines, "## 4. Higher-Dimension & Collinearity Extension (p in {2, 5, 10}, rho in {0.2, 0.7})", fmt_table(p_rows, 4L))
}

if (!is.null(mix_df)) {
  ret_m <- mix_df[!mix_df$degenerate, ]
  m_rows <- do.call(rbind, lapply(all_scenarios, function(sc) {
    do.call(rbind, lapply(sort(unique(ret_m$p)), function(pv) {
      d <- ret_m[ret_m$scenario_id == sc & ret_m$p == pv, ]
      if (nrow(d) == 0L) return(NULL)
      data.frame(
        scenario = sc,
        p = pv,
        rmse_pooled_m1 = mean(d$mean_rmse_m1, na.rm = TRUE),
        rmse_fe_m2 = mean(d$mean_rmse_m2, na.rm = TRUE),
        rmse_separate_m4 = mean(d$mean_rmse_m4, na.rm = TRUE),
        rmse_pretest = mean(d$mean_rmse_pretest, na.rm = TRUE),
        rmse_mixed_m5 = mean(d$mean_rmse_m5, na.rm = TRUE),
        re_sd_x1 = mean(d$mean_re_slope_sd_x1, na.rm = TRUE),
        f_rej = mean(d$f_rejection_rate, na.rm = TRUE),
        lmer_conv = mean(d$lmer_conv_rate, na.rm = TRUE)
      )
    }))
  }))
  write.csv(m_rows, file.path(opts$dir, "table_mixed_strategy_comparison.csv"), row.names = FALSE)
  md_lines <- c(md_lines, "## 5. Four-Strategy & Mixed-Model Comparison (Out-of-Sample RMSE)", fmt_table(m_rows, 4L))
}

writeLines(md_lines, file.path(opts$dir, "summary_plan1.md"))
cat("Wrote summary ->", file.path(opts$dir, "summary_plan1.md"), "\n")

# Generate publication figures if ggplot2 is available.
if (requireNamespace("ggplot2", quietly = TRUE)) {
  suppressPackageStartupMessages(library(ggplot2))
  fig_dir <- file.path(opts$dir, "figures")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  theme_pub <- theme_minimal(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold")
    )

  sc_pal <- c(
    S1 = "#1B9E77",
    S2 = "#7570B3",
    S3 = "#D95F02",
    S4 = "#E7298A",
    S5 = "#E6AB02"
  )

  if (!is.null(main_df)) {
    ret <- main_df[!main_df$degenerate, ]
    ret$scenario_id <- factor(ret$scenario_id, levels = all_scenarios)

    # Figure 1: 2x2 Diagnostic Map (Covariate Shift vs Exact-SE Z-Drift).
    p_quad <- ggplot(ret, aes(x = mean_css, y = mean_z_drift, colour = scenario_id)) +
      geom_hline(yintercept = 3.0, linetype = "dashed", colour = "grey45") +
      geom_vline(xintercept = 0.25, linetype = "dashed", colour = "grey45") +
      geom_point(alpha = 0.65, size = 1.6) +
      scale_y_log10() +
      scale_colour_manual(values = sc_pal, labels = scenario_labels) +
      labs(
        x = "Covariate shift summary (CSS)",
        y = "Exact-SE Z-drift (log scale)",
        title = "2x2 Diagnostic Separation Across Five Data-Generating Mechanisms"
      ) +
      theme_pub +
      guides(colour = guide_legend(nrow = 2))
    ggsave(file.path(fig_dir, "fig1_diagnostic_map_v2.png"), p_quad, width = 7.6, height = 4.6, dpi = 300)

    # Figure 2: Out-of-Sample Prediction Gap (TPG_oos) by Scenario and Sample Size.
    tpg_agg <- aggregate(mean_tpg_oos_m1 ~ scenario_id + total_n, data = ret, FUN = median)
    p_tpg <- ggplot(tpg_agg, aes(x = factor(total_n), y = mean_tpg_oos_m1, colour = scenario_id, group = scenario_id)) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
      geom_line(linewidth = 0.8) +
      geom_point(size = 2.0) +
      scale_colour_manual(values = sc_pal, labels = scenario_labels) +
      labs(
        x = "Total sample size (n)",
        y = "Median out-of-sample TPG (Pooled RMSE - Group RMSE)",
        title = "Out-of-Sample Prediction Cost of Pooling vs. Subgroup Overfitting"
      ) +
      theme_pub +
      guides(colour = guide_legend(nrow = 2))
    ggsave(file.path(fig_dir, "fig2_oos_tpg_v2.png"), p_tpg, width = 7.6, height = 4.4, dpi = 300)

    # Figure 3: Practical Drift vs Statistical Z-Drift across sample size (why F-test != practical impact).
    ret_sub <- ret[ret$scenario_id %in% c("S1", "S3", "S5") & ret$G == 5L & ret$pattern == "balanced", ]
    if (nrow(ret_sub) > 0L) {
      p_stat_prac <- ggplot(ret_sub, aes(x = factor(total_n), y = mean_prac_drift, colour = scenario_id, group = scenario_id)) +
        geom_line(linewidth = 0.85) +
        geom_point(size = 2.2) +
        scale_colour_manual(values = sc_pal, labels = scenario_labels) +
        labs(
          x = "Total sample size (n)",
          y = "Scale-free practical drift (SD units)",
          title = "Practical Drift Converges to Structural Shift While Z-Drift Grows with n (G = 5, balanced)"
        ) +
        theme_pub
      ggsave(file.path(fig_dir, "fig3_practical_drift_v2.png"), p_stat_prac, width = 7.4, height = 4.2, dpi = 300)
    }
  }

  if (!is.null(mix_df)) {
    ret_m <- mix_df[!mix_df$degenerate & mix_df$p == 2L, ]
    if (nrow(ret_m) > 0L) {
      long_m <- rbind(
        data.frame(scenario_id = ret_m$scenario_id, total_n = ret_m$total_n, G = ret_m$G,
                   strategy = "Pooled (M1)", rmse = ret_m$mean_rmse_m1),
        data.frame(scenario_id = ret_m$scenario_id, total_n = ret_m$total_n, G = ret_m$G,
                   strategy = "Group FE (M2)", rmse = ret_m$mean_rmse_m2),
        data.frame(scenario_id = ret_m$scenario_id, total_n = ret_m$total_n, G = ret_m$G,
                   strategy = "Separate OLS (M4)", rmse = ret_m$mean_rmse_m4),
        data.frame(scenario_id = ret_m$scenario_id, total_n = ret_m$total_n, G = ret_m$G,
                   strategy = "F-Pre-Test", rmse = ret_m$mean_rmse_pretest),
        data.frame(scenario_id = ret_m$scenario_id, total_n = ret_m$total_n, G = ret_m$G,
                   strategy = "Random-Slopes Mixed (M5)", rmse = ret_m$mean_rmse_m5)
      )
      agg_m <- aggregate(rmse ~ scenario_id + total_n + strategy, data = long_m, FUN = mean, na.rm = TRUE)
      agg_m$scenario_id <- factor(agg_m$scenario_id, levels = all_scenarios)
      p_mix <- ggplot(agg_m, aes(x = factor(total_n), y = rmse, colour = strategy, group = strategy)) +
        geom_line(linewidth = 0.8) +
        geom_point(size = 1.9) +
        facet_wrap(~ scenario_id, nrow = 1, scales = "free_y") +
        labs(
          x = "Total sample size (n)",
          y = "Mean out-of-sample RMSE",
          title = "Out-of-Sample Prediction Risk Across Modeling Strategies (p = 2)"
        ) +
        theme_pub +
        theme(axis.text.x = element_text(angle = 35, hjust = 1))
      ggsave(file.path(fig_dir, "fig4_strategy_rmse_v2.png"), p_mix, width = 10.5, height = 3.8, dpi = 300)
    }
  }
  cat("Saved figures ->", fig_dir, "\n")
}
