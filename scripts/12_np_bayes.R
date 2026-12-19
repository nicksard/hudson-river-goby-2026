# =============================================================================
# 12_np_bayes.R
#
# Hudson River round goby (Neogobius melanostomus) -- RADseq
# Bayesian estimate of the number of parents (Np) from the primary COLONY run
#
# Author:   Nick Sard
# Coauthor: Claude (Anthropic), coding assistant
# Created:  2026-12-19
#
# Description:
#   The model is the pooled-sex binomial data-augmentation model of Marcy-Quay
#   & Sard (2026), unchanged (scripts/archive/RareEst_Binom_All.txt):
#
#     Pres[j]    ~ Bernoulli(omega)              j = 1 ... L
#     Detects[j] ~ Binomial(Pres[j] * p, n_obs)
#     omega, p   ~ Beta(1, 1);   Np = sum(Pres)
#
#   L is the number of detected parents times Aug_Mult, so Np can never exceed
#   L. The archived function defaults to Aug_Mult = 8 and the paper used 50.
#   With 638 detected parents those cap Np at 5,104 and 31,900, both below
#   where the data put it. Here L is raised until the answer stops changing.
#
#   At those sizes JAGS is slow (one latent state per potential parent), and it
#   is not needed: omega, p and the latent states integrate out exactly.
#   omega ~ Beta(1,1) makes Np uniform on 0 ... L, and
#
#     P(Np | y)  is proportional to  Np!/(Np - D)! * B(T + 1, Np * n_obs - T + 1)
#
#   with D detected parents, T offspring-parent links and B the beta function.
#   Summing this over every Np up to L gives the posterior JAGS samples from.
#   Set run_jags_check <- TRUE to run the original function at Aug_Mult = 8 and
#   compare (needs jagsUI and JAGS; under a minute).
#
#   n_obs is the number of parent slots (2 x offspring), as in the archived
#   function. The paper defines it as the number of offspring; that changes
#   the median by about 0.2%.
#
#   Read the result with the pedigree in mind. The estimate is set by how many
#   parents were seen more than once. The second block repeats it with only the
#   Troy 2024 family, the pairs KING-robust supports (05).
#
# Inputs:   results/06_colony/run_plan.csv, results/06_colony/outputs/<primary>/
# Outputs:  results/12_np_bayes/np_bayes.csv
#
# Usage:    source("scripts/12_np_bayes.R")   # in the RStudio project
#
# References:
#   Marcy-Quay B, Sard NM (2026) Estimation of parental abundance using
#     hierarchical Bayesian modeling with data augmentation. Ecology and
#     Evolution 16:e73131.
# =============================================================================

source("scripts/00_config.R")
need_pkgs(c("dplyr", "readr"))
suppressPackageStartupMessages({ library(dplyr); library(readr) })
log_start("12_np_bayes")

run_jags_check <- FALSE
aug_mults      <- c(8, 50, 200, 1000, 5000)   # L = detected parents x this

output_dir <- project_path("results/12_np_bayes")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
source("scripts/lib/colony_parse.R", local = TRUE)

# Posterior of Np on every integer from D to L: median, 95% equal-tailed and
# 95% highest-density interval (the paper reports the latter)
np_posterior <- function(parent_counts, n_obs, L) {
  D <- length(parent_counts); links <- sum(parent_counts)
  N <- seq(D, L)
  log_post <- lgamma(N + 1) - lgamma(N - D + 1) +
    lgamma(N * n_obs - links + 1) - lgamma(N * n_obs + 2)
  post <- exp(log_post - max(log_post)); post <- post / sum(post)
  cumulative <- cumsum(post)
  at <- function(q) N[which(cumulative >= q)[1]]
  ranked <- order(post, decreasing = TRUE)
  hdi <- range(N[ranked[seq_len(which(cumsum(post[ranked]) >= 0.95)[1])]])
  tibble(median = at(0.5), eq_L95 = at(0.025), eq_U95 = at(0.975), hdi_L95 = hdi[1], hdi_U95 = hdi[2])
}

run_plan    <- read_csv(project_path("results/06_colony/run_plan.csv"), show_col_types = FALSE)
primary_run <- run_plan$run_name[run_plan$is_primary][1]
config_file <- find_output(project_path("results/06_colony/outputs", primary_run), "BestConfig")
need(!is.na(config_file), "Primary COLONY run not found: ", primary_run)
config  <- read_best_config(config_file)
parents <- as.numeric(table(c(config$father, config$mother)))
n_obs   <- 2 * nrow(config)
msg(sprintf("  %s: %d fish, %d parents (f1 = %d, f2 = %d, f3 = %d)", primary_run, nrow(config),
            length(parents), sum(parents == 1), sum(parents == 2), sum(parents == 3)))

# Only parents of three or more kept as shared: the Troy family
troy_only <- c(parents[parents != 2], rep(1, 2 * sum(parents == 2)))

estimate <- function(counts, pedigree) {
  bind_rows(lapply(aug_mults, function(m)
    bind_cols(tibble(pedigree = pedigree, aug_mult = m, L = length(counts) * m),
              np_posterior(counts, n_obs, length(counts) * m))))
}
np_table <- bind_rows(estimate(parents, "primary run (5 half-sib pairs)"),
                      estimate(troy_only, "Troy family only (pairs KING supports)"))
write_csv(np_table, file.path(output_dir, "np_bayes.csv"))
msg_table(as.data.frame(np_table), row.names = FALSE)

if (run_jags_check) {
  need_pkgs("jagsUI")
  source("scripts/archive/PedigreeRare_Func_EstDataAug_Binom_20250411_1.R", local = TRUE)
  original_dir <- setwd(project_path("scripts/archive"))   # the function reads its model file from here
  jags_result  <- tryCatch(est.data_aug_binom(data.frame(mom = paste0("m", config$mother),
                                                         dad = paste0("d", config$father)), Aug_Mult = 8),
                           finally = setwd(original_dir))
  msg("\n  original JAGS function, Aug_Mult = 8:")
  msg_table(jags_result, row.names = FALSE)
}

msg("\n  wrote ", output_dir)
msg("\n=== 12_np_bayes.R complete ===")
log_end()
