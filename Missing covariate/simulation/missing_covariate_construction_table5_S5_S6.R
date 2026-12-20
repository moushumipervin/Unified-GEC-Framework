###############################################################################
# construction_tables.R
#
# Reproduces the missing-covariate simulation on constructions of the
# calibration function (Section 5.2):
#
#   Table 5  (main paper)  : beta_2 only, OR1PS3, N = 1,000 and 4,000
#   Table S5 (supplement)  : beta_0, beta_1, beta_2, OR1PS3, N = 1,000 and 4,000
#   Table S6 (supplement)  : plug-in and exact constructions, OR1PS1 and OR2PS1,
#                            N = 1,000, including AIPW-opt
#
# Constructions: (a) plug-in, (b) exact, (c) direct (random forest),
#                (c') direct, structured.
# Methods: AIPW, ET, HD, CE (and AIPW-opt in Table S6).
# Bias, MC SD and RMSE are multiplied by 10. Cov. = coverage of 95% intervals.
#
# Run from the folder that contains this file:
#   Rscript construction_tables.R
#
# The simulation (5 settings x 1,000 replications) takes a while. Its results
# are saved in results/res_construction_B1000.rds; if that file exists, the
# script loads it and only rebuilds the tables. Set RUN_SIMULATION <- TRUE to
# force a new run.
#
# Every replication sets its own seed, so the results are the same whether the
# replications run in parallel (Mac/Linux) or one after another (Windows).
#
# Requires the randomForest package.
###############################################################################

rm(list = ls())
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
source("Missing covariate/functions/missing_covariate_construction_functions.R")

###############################################################################
# 1. SETTINGS
###############################################################################

B              <- 1000                                   # Monte Carlo replications
cores          <- max(1,parallel::detectCores() - 4)    # used on Mac/Linux only
results_dir    <- "Missing covariate/results"
rds_file       <- file.path(results_dir, sprintf("res_construction_B%d.rds", B))
RUN_SIMULATION <- !file.exists(rds_file)                 # TRUE forces a new run

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)


###############################################################################
# 2. RUN THE SIMULATION (OR LOAD SAVED RESULTS)
###############################################################################

settings <- list(
  c("OR1", "PS1", 1000),   # Table S6
  c("OR2", "PS1", 1000),   # Table S6
  c("OR1", "PS3", 1000),   # Table 5 and Table S5
  c("OR1", "PS5", 1000),   # not used in the tables
  c("OR1", "PS3", 4000)    # Table 5 and Table S5
)

if (RUN_SIMULATION) {
  res <- list()
  for (s in settings) {
    res[[paste(s, collapse = "_")]] <- run(s[1], s[2], as.integer(s[3]), B, cores)
    saveRDS(res, rds_file)                # saved after each setting
  }
} else {
  res <- readRDS(rds_file)
}

###############################################################################
# 3. TABLE-BUILDING HELPERS
###############################################################################

construction_labels <- c(a = "(a) Plug-in", b = "(b) Exact",
                         c = "(c) Direct", d = "(c') Direct, structured")
methods <- c("AIPW", "ET", "HD", "CE")

# summaries of one method in one setting for coefficient j (x10 for Bias/SD/RMSE)
summ <- function(setting, key, j) {
  v <- res[[setting]][[key]]
  c(Bias = 10 * v$bias[[j]], SD = 10 * v$sd[[j]], RMSE = 10 * v$rmse[[j]],
    Cov  = if (is.null(v$cov)) NA else v$cov[[j]], Fail = v$fail)
}

round_table <- function(out) {
  num <- grepl("Bias|SD|RMSE", names(out)); out[num] <- round(out[num], 2)
  cov <- grepl("Cov", names(out));          out[cov] <- round(out[cov], 3)
  rownames(out) <- NULL
  out
}

###############################################################################
# 4. TABLE 5 (MAIN PAPER): beta_2, OR1PS3, N = 1,000 and 4,000 side by side
###############################################################################

make_table5 <- function(set1 = "OR1_PS3_1000", set2 = "OR1_PS3_4000", j = 3) {
  rows <- list()
  for (k in names(construction_labels)) for (m in methods) {
    key <- paste0(m, "-", k)
    a <- summ(set1, key, j); b <- summ(set2, key, j)
    rows[[key]] <- data.frame(
      Construction = construction_labels[[k]], Method = m,
      N1000_Bias = a[["Bias"]], N1000_SD = a[["SD"]], N1000_RMSE = a[["RMSE"]], N1000_Cov = a[["Cov"]],
      N4000_Bias = b[["Bias"]], N4000_SD = b[["SD"]], N4000_RMSE = b[["RMSE"]], N4000_Cov = b[["Cov"]],
      N1000_Fail = a[["Fail"]], N4000_Fail = b[["Fail"]])
  }
  round_table(do.call(rbind, rows))
}

###############################################################################
# 5. TABLES S5 AND S6 (SUPPLEMENT): beta_0, beta_1, beta_2
###############################################################################

make_full_table <- function(setting, cons, add_opt = FALSE) {
  keys <- c(unlist(lapply(cons, function(k) paste0(methods, "-", k))),
            if (add_opt) "AIPWopt-b")
  rows <- list()
  for (key in keys) {
    k  <- if (key == "AIPWopt-b") "b" else sub(".*-", "", key)
    s0 <- summ(setting, key, 1); s1 <- summ(setting, key, 2); s2 <- summ(setting, key, 3)
    rows[[key]] <- data.frame(
      Setting = setting, Construction = construction_labels[[k]],
      Method  = if (key == "AIPWopt-b") "AIPW-opt" else sub("-.*", "", key),
      b0_Bias = s0[["Bias"]], b0_SD = s0[["SD"]], b0_RMSE = s0[["RMSE"]], b0_Cov = s0[["Cov"]],
      b1_Bias = s1[["Bias"]], b1_SD = s1[["SD"]], b1_RMSE = s1[["RMSE"]], b1_Cov = s1[["Cov"]],
      b2_Bias = s2[["Bias"]], b2_SD = s2[["SD"]], b2_RMSE = s2[["RMSE"]], b2_Cov = s2[["Cov"]],
      Fail = s0[["Fail"]])
  }
  round_table(do.call(rbind, rows))
}

table5 <- make_table5()

tableS5 <- rbind(
  make_full_table("OR1_PS3_1000", c("a", "b", "c", "d")),
  make_full_table("OR1_PS3_4000", c("a", "b", "c", "d")))

tableS6 <- rbind(
  make_full_table("OR1_PS1_1000", c("a", "b"), add_opt = TRUE),
  make_full_table("OR2_PS1_1000", c("a", "b"), add_opt = TRUE))

###############################################################################
# 6. SAVE AND PRINT
###############################################################################

write.csv(table5,  file.path(results_dir, "table5_construction_beta2.csv"),     row.names = FALSE)
write.csv(tableS5, file.path(results_dir, "tableS5_construction_OR1PS3.csv"),   row.names = FALSE)
write.csv(tableS6, file.path(results_dir, "tableS6_construction_correct_PS.csv"), row.names = FALSE)

cat("\nTABLE 5: beta_2, OR1PS3 (Bias, MC SD, RMSE x 10)\n");  print(table5)
cat("\nTABLE S5: OR1PS3, all coefficients\n");               print(tableS5)
cat("\nTABLE S6: OR1PS1 and OR2PS1\n");                      print(tableS6)

# for the caption of Table 5: "replications without a solution are excluded (at most ... per cell)"
cat("\nLargest number of failed replications per cell in Table 5:",
    max(table5$N1000_Fail, table5$N4000_Fail), "\n")
