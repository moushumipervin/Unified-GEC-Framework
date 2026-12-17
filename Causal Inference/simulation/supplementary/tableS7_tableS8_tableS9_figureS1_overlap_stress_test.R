###############################################################################
# SUPPLEMENTARY SEVERE-OVERLAP STRESS TEST
#
# Produces:
#   Table S7: True propensity-score diagnostics
#   Table S8: Complete estimator performance
#   Table S9: Growth of maximum treated-arm weights
#   Figure S1: Mean maximum treated-arm weight
###############################################################################

rm(list = ls())


###############################################################################
# 1. SOURCE FUNCTIONS
###############################################################################

source(
  "Causal Inference/functions/stress_test_functions.R"
)

A2_methods <- c("IPW", "AIPW_LM", "AIPW_GAM", "EL", "ET", "HD", "CE")

###############################################################################
# 2. SETTINGS
###############################################################################

# Desired target treatment rates
A2_rates <- c(
  0.50,
  0.25,
  0.10
)

# Propensity-score slope strength used for severe-overlap stress test
A2_ps_strength <- 2

# Monte Carlo replications
M <- 1000

# Cross-fitting folds
K <- 4

# True ATE under OR2
A2_true_ATE <- 10


###############################################################################
# 3. CALIBRATE PROPENSITY-SCORE INTERCEPTS
###############################################################################

A2_intercepts <-
  sapply(
    A2_rates,
    find_ps1_intercept,
    ps_strength = A2_ps_strength
  )

names(A2_intercepts) <-
  as.character(
    A2_rates
  )


###############################################################################
# 4. FULL STRESS-TEST GRID
###############################################################################

A2_grid <-
  expand.grid(
    N = c(
      500,
      2000,
      8000
    ),
    target_rate = c(
      0.10,
      0.25,
      0.50
    ),
    stringsAsFactors = FALSE
  )


###############################################################################
# 5. RUN MONTE CARLO SIMULATION
###############################################################################

A2_all_list <-
  vector(
    "list",
    nrow(A2_grid)
  )


for (j in seq_len(nrow(A2_grid))) {

  cat(
    "\n========================================\n",
    "A2 CONDITION\n",
    "N = ",
    A2_grid$N[j],
    ", target rate = ",
    A2_grid$target_rate[j],
    "\n========================================\n",
    sep = ""
  )


  A2_all_list[[j]] <-
    run_A2_stress_condition(

      N =
        A2_grid$N[j],

      target_rate =
        A2_grid$target_rate[j],

      M =
        M,

      ps_strength =
        A2_ps_strength,

      K =
        K,

      numerical_jacobian =
        FALSE
    )
}


A2_all_results <-
  dplyr::bind_rows(
    A2_all_list
  )


###############################################################################
# 6. CONVERT RESULTS TO LONG FORMAT
###############################################################################

A2_long <-
  dplyr::bind_rows(
    lapply(
      A2_methods,
      function(m) {

        make_A2_method_rows(
          A2_all_results,
          m
        )
      }
    )
  )


###############################################################################
# 7. DEFINE VALID REPLICATIONS
###############################################################################

A2_long <-
  A2_long %>%
  dplyr::mutate(

    # Valid point estimate
    est_ok =
      is.finite(
        Estimate
      ),

    # Valid analytic inference
    analytic_ok =
      is.finite(
        Estimate
      ) &
      is.finite(
        SE
      ) &
      Success == 1,

    # Valid treated-arm weight diagnostics
    weight1_ok =
      is.finite(
        ESS1
      ) &
      is.finite(
        MAXW1
      ),

    # Valid control-arm weight diagnostics
    weight0_ok =
      is.finite(
        ESS0
      ) &
      is.finite(
        MAXW0
      )
  )


###############################################################################
# 8. COMPLETE A2 SUMMARY
###############################################################################
A2_long <- A2_long %>%
  dplyr::mutate(cover = Coverage,
                ok = is.finite(Estimate) & is.finite(SE) & Success %in% 1 &
                  is.finite(ESS1) & is.finite(MAXW1) & is.finite(ESS0) & is.finite(MAXW0))

A2_summary <- A2_long %>%
  dplyr::group_by(N, target_rate, method) %>%
  dplyr::summarise(
    N_ok         = sum(ok),
    Failure_Rate = 1 - N_ok / M,          # replications that crashed entirely count as failures too
    Bias         = mean(Estimate[ok]) - A2_true_ATE,
    MC_SD        = sd(Estimate[ok]),
    RMSE         = sqrt(mean((Estimate[ok] - A2_true_ATE)^2)),
    Avg_SE       = mean(SE[ok]),
    SE_MC_Ratio  = Avg_SE / MC_SD,
    Coverage     = mean(cover[ok]),
    Mean_ESS1    = mean(ESS1[ok]),   Mean_ESS0  = mean(ESS0[ok]),
    Mean_MAXW1   = mean(MAXW1[ok]),  Mean_MAXW0 = mean(MAXW0[ok]),
    Median_MAXW1 = median(MAXW1[ok]), Worst_MAXW1 = max(MAXW1[ok]),
    .groups = "drop")




###############################################################################
# 9. OUTPUT DIRECTORIES
###############################################################################

results_root <-
  "Causal Inference/results/overlap_stress_test"

tableS8_dir <-
  file.path(
    results_root,
    "tableS8"
  )

tableS7_dir <-
  file.path(
    results_root,
    "tableS7"
  )

figure_dir <-
  file.path(
    results_root,
    "figures"
  )

diagnostics_dir <-
  file.path(
    results_root,
    "diagnostics"
  )


dir.create(
  tableS8_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  tableS7_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  diagnostics_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

###############################################################################
# SAVE RAW MONTE CARLO RESULTS
###############################################################################

saveRDS(
  A2_all_results,
  file.path(
    diagnostics_dir,
    "overlap_stress_raw.rds"
  )
)



###############################################################################
# 11. SUPPLEMENTARY TABLE S7
# TRUE PROPENSITY-SCORE DIAGNOSTICS
###############################################################################

tableS7 <-
  A2_all_results %>%

  dplyr::group_by(
    N_DESIGN,
    RATE_DESIGN
  ) %>%

  dplyr::summarise(

    Mean_PS =
      mean(
        TRUE_PS_MEAN,
        na.rm = TRUE
      ),

    Mean_Min_PS =
      mean(
        TRUE_PS_MIN,
        na.rm = TRUE
      ),

    Mean_P001 =
      mean(
        TRUE_PS_P001,
        na.rm = TRUE
      ),

    Mean_P01 =
      mean(
        TRUE_PS_P01,
        na.rm = TRUE
      ),

    Mean_P05 =
      mean(
        TRUE_PS_P05,
        na.rm = TRUE
      ),

    .groups =
      "drop"
  ) %>%

  dplyr::mutate(

    RATE_DESIGN =
      factor(
        RATE_DESIGN,
        levels = c(
          0.50,
          0.25,
          0.10
        )
      )
  ) %>%

  dplyr::arrange(
    RATE_DESIGN,
    N_DESIGN
  ) %>%

  dplyr::rename(
    N =
      N_DESIGN,
    Rate =
      RATE_DESIGN
  )


write.csv(
  tableS7,
  file.path(
    tableS7_dir,
    "tableS7_propensity_diagnostics.csv"
  ),
  row.names = FALSE
)

###############################################################################
# 12. SUPPLEMENTARY TABLE S8
# COMPLETE ESTIMATOR PERFORMANCE
###############################################################################

tableS8 <-
  A2_summary %>%

  dplyr::mutate(

    target_rate =
      factor(
        target_rate,
        levels = c(
          0.50,
          0.25,
          0.10
        )
      ),

    method =
      factor(
        method,
        levels = c(
          "IPW",
          "AIPW_GAM",
          "AIPW_LM",
          "EL",
          "ET",
          "HD",
          "CE"
        )
      )
  ) %>%

  dplyr::arrange(
    target_rate,
    N,
    method
  ) %>%

  dplyr::mutate(

    Method =
      dplyr::recode(
        as.character(method),

        "IPW" =
          "IPW",

        "AIPW_GAM" =
          "AIPW-GAM",

        "AIPW_LM" =
          "AIPW-LM",
        "EL" =
          "EL",

        "ET" =
          "ET",

        "HD" =
          "HD",

        "CE" =
          "CE"
      ),

    Bias =
      round(
        Bias,
        4
      ),

    RMSE =
      round(
        RMSE,
        4
      ),

    Coverage =
      round(
        Coverage,
        3
      ),

    ESS1 =
      round(
        Mean_ESS1,
        1
      ),

    MaxW1 =
      round(
        Mean_MAXW1,
        1
      ),

    Failure =
      round(
        Failure_Rate,
        3
      )
  ) %>%

  dplyr::select(
    N,
    Rate =
      target_rate,
    Method,
    Bias,
    RMSE,
    Coverage,
    ESS1,
    MaxW1,
    Failure
  )


###############################################################################
# SAVE SUPPLEMENTARY TABLE S8
###############################################################################

write.csv(
  tableS8,
  file.path(
    tableS8_dir,
    "tableS8_complete_performance.csv"
  ),
  row.names = FALSE
)

###############################################################################
# SAVE SUPPLEMENTARY TABLE S9
###############################################################################
tableS9_dir <- file.path(results_root, "tableS9")
dir.create(tableS9_dir, recursive = TRUE, showWarnings = FALSE)

tableS9 <- A2_summary %>%
  dplyr::filter(method %in% c("IPW", "EL", "CE")) %>%
  dplyr::mutate(
    MaxW1_sqrtN = Mean_MAXW1 / sqrt(N),
    target_rate = factor(sprintf("%.2f", target_rate), levels = c("0.50", "0.25", "0.10")),
    method      = factor(method, levels = c("IPW", "EL", "CE"))) %>%
  dplyr::arrange(target_rate, N, method) %>%
  dplyr::transmute(
    Target_Rate = target_rate, N, method,
    Mean_MAXW1  = round(Mean_MAXW1, 1),
    MaxW1_sqrtN = round(MaxW1_sqrtN, 2)) %>%
  tidyr::pivot_wider(names_from = method,
                     values_from = c(Mean_MAXW1, MaxW1_sqrtN),
                     names_glue = "{method}_{.value}")

write.csv(tableS9, file.path(tableS9_dir, "tableS9_overlap_weight_growth.csv"), row.names = FALSE)
print(tableS9)

###############################################################################
# 13. SUPPLEMENTARY FIGURE
# MEAN MAXIMUM TREATED-ARM WEIGHT
###############################################################################

A2_plot_data <-
  A2_summary %>%

  dplyr::filter(
    !method %in% c(
      "AIPW_LM",
      "AIPW_GAM"
    )
  )


figureS_overlap <-
  ggplot(
    A2_plot_data,
    aes(
      x = N,
      y = Mean_MAXW1,
      group = method,
      color = method,
      linetype = method,
      shape = method
    )
  ) +

  geom_line(
    linewidth = 1
  ) +

  geom_point(
    size = 3
  ) +

  facet_wrap(
    ~ target_rate,
    scales = "fixed",
    labeller = label_both
  ) +

  scale_color_manual(
    values = c(
      "IPW" = "#000000",
      "EL"  = "#1B9E77",
      "ET"  = "#D95F02",
      "HD"  = "#377EB8",
      "CE"  = "#A6761D"
    )
  ) +

  scale_shape_manual(
    values = c(
      "IPW" = 16,
      "EL"  = 17,
      "ET"  = 15,
      "HD"  = 3,
      "CE"  = 8
    )
  ) +

  labs(
    x =
      "Sample size",

    y =
      "Mean maximum treated-arm weight",

    color =
      "Method",

    linetype =
      "Method",

    shape =
      "Method"
  ) +

  theme_bw() +

  theme(
    legend.position =
      "right",

    panel.grid.minor =
      element_blank(),

    strip.text =
      element_text(
        face = "bold"
      )
  )


print(
  figureS_overlap
)


###############################################################################
# SAVE SUPPLEMENTARY FIGURE
###############################################################################

ggsave(
  filename =
    file.path(
      figure_dir,
      "figure_overlap_max_weight.pdf"
    ),

  plot =
    figureS_overlap,

  width = 8,
  height = 5
)
