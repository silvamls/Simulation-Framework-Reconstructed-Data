#####################################################################################
# How reliable are reconstructed data in stock assessments?                         #
# Simulation experiment: to what extent can reconstructed catch and length-        #
# composition data substitute for observed data in an integrated stock assessment? #
#                                                                                   #
# REVISED VERSION (revision of FISH16223, December 2026)                            #
# Main changes relative to the first submission (each one is explained where it    #
# is implemented):                                                                  #
#  1. The study is a simulation experiment (operating model -> data -> assessment); #
#     no management procedure is tested, so it is not called an MSE.               #
#  2. The assessment model (SS3) was harmonized with the operating model (OM):      #
#     same weight at age, maturity at age, growth timing, selectivity at age,       #
#     recruitment variability (sigmaR = OM sigma) and spawning biomass definition.  #
#     A REPLICA run (SS3 projected with the OM parameters) checks that SS3          #
#     reproduces the OM exactly, and a SELF-TEST run (SS3 estimating parameters     #
#     from error-free OM data) checks that the estimation itself is unbiased.      #
#  3. An abundance index (vulnerable biomass index of the OM) enters SS3, with the  #
#     same gaps as the other data; SS3 handles missing index years, so the index   #
#     is NOT reconstructed.                                                        #
#  4. Reconstructed scenarios keep the observed values in observed years; only the  #
#     gap years are filled (catch: best reconstruction model; length composition:  #
#     lognormal around the reconstructed mean length).                              #
#  5. Reconstruction uses data on both sides of each gap (interpolation), trained   #
#     only on observed years and validated on the removed (gap) years. A naive      #
#     method (mean of the neighbouring observed years) was added.                   #
#  6. Higher observation errors (index CV up to 0.30) and process errors.          #
#  7. Biological reference points (MSY, FMSY, SSBMSY/SSB0, SSB/SSBMSY) compared.    #
#  8. Fewer simulations (nsim_per_scenario) and a quick_test mode to check the     #
#     whole pipeline in a few minutes before the full run.                          #
#                                                                                   #
# Pipeline                                                                          #
#   Section 1  Operating model (MSEtool) -> true population and observed data       #
#   Section 2  Extraction of observed data, truth and biology for SS3               #
#   Section 3  Data-gap scenarios                                                   #
#   Section 4  Reconstruction of catch and mean length (Naive, ARIMA, GAM, NN)      #
#   Section 5  Length compositions for the gap years                                #
#   Section 6  Stock assessments with Stock Synthesis (SS3)                         #
#   Section 7  Bias, reference points and figures                                   #
#                                                                                   #
# Author: Matheus L. S. Silva                                                       #
# Following Silva et al., 2024, França et al., 2026, Silva et al., 2023 methodology #
#####################################################################################

#===================================================================================
# 0. SETTINGS
#===================================================================================
rm(list = ls())
setwd("C:/Matheus/Universidade/Doutorado/Simulation Framework Reconstructed Data")
dir <- getwd()

#--- run size -----------------------------------------------------------------------
# quick_test = TRUE runs TWO simulations per error level (the minimum of MSEtool) with a short neural network
# training: use it first (takes a few minutes) to check that every step works on
# this computer. Then set quick_test = FALSE for the real run.
quick_test        <- FALSE
nsim_per_scenario <- if (quick_test) 2 else 50     # simulated populations per error level (MSEtool needs at least 2)
nn_epochs         <- if (quick_test) 20 else 150  # neural network training epochs
# force_rerun = TRUE ignores every saved file (operating model, reconstructions, SS3 runs) and recomputes all steps.
# Use it ONLY when you changed something other than quick_test / nsim_per_scenario (e.g. CVs or code) and want to
# redo the same folder; otherwise leave FALSE so finished steps are reused.
force_rerun       <- FALSE

#--- paths --------------------------------------------------------------------------
# All new outputs go to "results_v2" so the results of the first submission are kept.
# Each configuration gets its OWN results folder (results_v2_quick, results_v2_n5, results_v2_n30, ...), so a quick test
# and the real runs never overwrite or reuse each other's saved files. Re-running the SAME configuration resumes from the
# files already saved in that folder (useful if a run stops halfway).
run_name  <- if (quick_test) "quick" else paste0("n", nsim_per_scenario)
dir_res   <- file.path(dir, paste0("results_v2_", run_name))
dir_fig   <- file.path(dir_res, "figures")
dir_runs  <- file.path(dir_res, "SS3_runs")       # one folder per SS3 run
ss_exe    <- file.path(dir, "SS3", "input", "ss3.exe")  # SS3 v3.30.23.1 executable
dir.create(dir_fig,  recursive = TRUE, showWarnings = FALSE)
dir.create(dir_runs, recursive = TRUE, showWarnings = FALSE)

years   <- 1950:2025                 # historical period of the operating model
n_years <- length(years)
n_cores <- max(1, parallel::detectCores() - 1)   # leave one core free for the system
set.seed(2026)                       # reproducibility of the whole experiment

#--- packages -----------------------------------------------------------------------
library(MSEtool)     # operating model (openMSE). Tested with MSEtool 3.7.x
library(dplyr)
library(tidyr)
library(ggplot2)
library(mgcv)        # GAM
library(forecast)    # ARIMA
library(parallel)
library(r4ss)        # only used to READ SS3 output (SS_output)
# Neural networks: keras (R) with the TensorFlow back-end. Python 3.11 + keras were
# installed with keras::install_keras(method = "virtualenv", python_version = "3.11")
library(keras)
library(tensorflow)

# SS3 file writers (starter, forecast, data, control, weight at age) and the runner.
# They are in a separate file to keep this script readable.
source(file.path(dir, "SS3_functions.R"))

#--- common figure style (classic theme, large fonts, 300 dpi PNG) -----------------
theme_paper <- theme_classic(base_size = 14) +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 13),
        plot.margin = unit(c(0.1, 0.5, 0.1, 0.1), "cm"))
save_fig <- function(p, name, width = 30, height = 18) {
  ggsave(file.path(dir_fig, name), plot = p, units = "cm",
         width = width, height = height, dpi = 300)
}
scen_colors <- c("Low error" = "#1b9e77", "Low error + small gap" = "#66c2a5",
                 "Low error + big gap" = "#a6d854", "High error" = "#d95f02",
                 "High error + small gap" = "#fc8d62", "High error + big gap" = "#e7298a",
                 "Truth (OM)" = "grey60")

#===================================================================================
# 1. OPERATING MODEL (OM)
# Life history of the Southwest Atlantic king mackerel (Scomberomorus cavalla), as
# compiled in Silva et al. (2025) and Freire et al. (2021).
# Two error levels are simulated. Both share the same biology; they differ only in
# process error (recruitment, effort) and observation error (catch, index, lengths).
#===================================================================================
lh <- data.frame(codsp = "KGM", linf = 137, k = 0.15, t0 = 0.14, m = 0.32, lm50 = 70,
                 tmax = 15, h = 0.68, a = 1e-05, b = 2.95)

#--- error settings of each level (ranges are sampled uniformly for each simulation) -
# Values chosen after the reviewers' comments: index CVs typical of real surveys/CPUE
# (0.15-0.20 for low error) and up to 0.30 for high error; process error in
# recruitment large enough to make SSB trajectories realistic.
error_settings <- list(
  "Low error" = list(
    Perr  = c(0.10, 0.20),   # SD of log recruitment deviations (process error)
    AC    = c(0.5, 0.5),     # lag-1 autocorrelation of recruitment deviations
    LenCV = c(0.05, 0.06),   # CV of length at age
    Esd   = c(0.01, 0.02),   # inter-annual variability of fishing effort
    qcv   = c(0.01, 0.02),   # inter-annual variability of catchability
    Cobs  = c(0.05, 0.10),   # CV of observed catches
    Cbiascv = 0.01,          # persistent bias of reported catches (CV of the bias factor)
    Iobs  = c(0.15, 0.20),   # CV of the abundance index
    CAL_nsamp = c(200, 200), # fish measured per year
    CAL_ESS   = c(100, 100)),# effective sample size of the length compositions
  "High error" = list(
    Perr  = c(0.30, 0.40),
    AC    = c(0.5, 0.5),
    LenCV = c(0.10, 0.15),
    Esd   = c(0.10, 0.15),
    qcv   = c(0.10, 0.15),
    Cobs  = c(0.20, 0.30),
    Cbiascv = 0.10,
    Iobs  = c(0.25, 0.30),
    CAL_nsamp = c(200, 200),
    CAL_ESS   = c(50, 50)))

#--- build_om(): creates the OM object for one error level ---------------------------
build_om <- function(error_level, nsim) {
  es <- error_settings[[error_level]]
  om <- new("OM")
  om@nsim <- nsim
  om@Name <- lh$codsp; om@Common_Name <- "King Mackerel"; om@Species <- "Scomberomorus cavalla"
  om@Source <- "Silva et al., 2025 - Small tunas stock assessment"

  # Stock: biology fixed across simulations. Inter-annual variability in M and growth
  # was switched OFF (Msd = Linfsd = Ksd = 0): process error enters through
  # recruitment, which is the process the assessment model can estimate.
  om@maxage <- lh$tmax          # plus group at age 15
  om@R0     <- 10000            # unfished recruitment (numbers)
  om@M      <- c(lh$m, lh$m);   om@Msd   <- c(0, 0)
  om@h      <- c(lh$h, lh$h);   om@SRrel <- 1        # Beverton-Holt, steepness 0.68
  om@Perr   <- es$Perr;         om@AC    <- es$AC
  om@Linf   <- c(lh$linf, lh$linf); om@Linfsd <- c(0, 0)
  om@K      <- c(lh$k, lh$k);       om@Ksd    <- c(0, 0)
  om@t0     <- c(lh$t0, lh$t0)
  om@LenCV  <- es$LenCV
  om@L50    <- c(lh$lm50, lh$lm50); om@L50_95 <- c(10, 10)   # maturity: L50 = 70, L95 = 80 cm
  om@D      <- c(0.25, 0.45)    # final depletion (SSB2025/SSB0) used to find effort scale
  om@a <- lh$a; om@b <- lh$b
  om@Size_area_1 <- c(0.5, 0.5); om@Frac_area_1 <- c(0.5, 0.5); om@Prob_staying <- c(0.5, 0.5)
  om@Fdisc <- c(0, 0)

  # Fleet: one fleet; relative effort history (expansion, peak, reduction)
  om@nyears <- n_years; om@CurrentYr <- n_years; om@proyears <- 10; om@maxF <- 10
  om@EffYears <- c(0, 0.25, 0.5, 0.7, 0.85, 1)
  om@EffLower <- c(0.1, 0.6, 1.2, 1.7, 0.7, 0.6)
  om@EffUpper <- c(0.2, 0.7, 1.3, 1.8, 0.8, 0.7)
  om@Esd  <- es$Esd; om@qinc <- c(0, 0); om@qcv <- es$qcv
  # Selectivity: 5% selected at 30 cm, fully selected from 70 cm (length at first
  # capture, Table 2), flat top. MSEtool converts it to selectivity at age.
  om@L5 <- c(30, 30); om@LFS <- c(70, 70); om@Vmaxlen <- c(1, 1); om@isRel <- FALSE
  # Retention: ALL selected fish are retained (no discards). In the first version
  # LR5/LFR were equal to L5/LFS, which made retention = selectivity and the
  # realized fishing mortality at age proportional to selectivity squared.
  om@LR5 <- c(1, 1); om@LFR <- c(2, 2); om@Rmaxlen <- c(1, 1); om@DR <- c(0, 0)
  om@Spat_targ <- c(1, 1); om@MPA <- FALSE

  # Observation model
  om@Cobs <- es$Cobs; om@Cbiascv <- es$Cbiascv
  om@CAA_nsamp <- c(200, 200); om@CAA_ESS <- c(100, 100)
  om@CAL_nsamp <- es$CAL_nsamp; om@CAL_ESS <- es$CAL_ESS
  om@Iobs <- es$Iobs
  om@beta <- c(1, 1)   # index proportional to biomass. NOTE: must be a range c(1,1);
                       # the single value used before produced an index full of NA.
  om@Btobs <- c(0.01, 0.02); om@Btbiascv <- 0.01; om@LenMbiascv <- 0.01
  om@Mbiascv <- 0.01; om@Kbiascv <- 0.01; om@t0biascv <- 0.01; om@Linfbiascv <- 0.01
  om@LFCbiascv <- 0.01; om@LFSbiascv <- 0.01; om@FMSY_Mbiascv <- 0.01
  om@BMSY_B0biascv <- 0.01; om@Irefbiascv <- 0.01; om@Brefbiascv <- 0.01
  om@Crefbiascv <- 0.01; om@Dbiascv <- 0.01; om@Dobs <- c(0.01, 0.01); om@hbiascv <- 0.01
  om@Recbiascv <- 0.01; om@sigmaRbiascv <- 0.01; om@Eobs <- c(0.01, 0.02); om@Ebiascv <- 0.01

  # Implementation (not used: no management procedure is projected)
  om@TACFrac <- c(1, 1); om@TACSD <- c(0.1, 0.1); om@TAEFrac <- c(1, 1); om@TAESD <- c(0.1, 0.1)
  om@SizeLimFrac <- c(1, 1); om@SizeLimSD <- c(0.1, 0.1)
  om
}

#--- simulate both error levels and save the Hist objects ----------------------------
# The Hist objects keep everything (truth and observed data). They are saved so that
# the following sections can be re-run without simulating again.
hist_file <- file.path(dir_res, "Hist_OM.rds")
if (force_rerun || !file.exists(hist_file)) {
  hist_list <- lapply(names(error_settings), function(lv) {
    message("Simulating operating model: ", lv)
    MSEtool::Simulate(build_om(lv, nsim_per_scenario), silent = TRUE)
  })
  names(hist_list) <- names(error_settings)
  saveRDS(hist_list, hist_file)
} else {
  hist_list <- readRDS(hist_file)
}

#===================================================================================
# 2. EXTRACTION: observed data, truth, and the biology handed to SS3
#===================================================================================

#--- true_cal(): expected (error-free) catch-at-length of the OM --------------------
# Catch in numbers at age x age-length key (normal length at age with CV = LenCV),
# binned with the OM length bins. Used only by the SELF-TEST runs of SS3.
true_cal <- function(H, s) {
  St   <- H@SampPars$Stock
  bins <- St$CAL_bins
  cbio <- apply(H@AtAge$Removals[s, , 1:n_years, , drop = FALSE], c(2, 3), sum) # biomass at age
  w    <- H@AtAge$Weight[s, , 1:n_years]
  cn   <- ifelse(w > 0, cbio / w, 0)                                             # numbers at age
  out  <- matrix(0, n_years, length(bins) - 1)
  for (y in 1:n_years) {
    la  <- St$Len_age[s, , y]
    sdv <- pmax(St$LenCV[s] * la, 1e-3)
    p   <- sapply(seq_along(la), function(a) diff(pnorm(bins, la[a], sdv[a])))
    out[y, ] <- p %*% cn[, y]
  }
  out
}

#--- extract_sim(): everything needed for one simulated population -------------------
extract_sim <- function(H, s, error_level) {
  St <- H@SampPars$Stock; Fl <- H@SampPars$Fleet; Ob <- H@SampPars$Obs
  maxage <- St$maxage
  bins   <- St$CAL_bins                 # lower and upper edges of the length bins
  mids   <- H@Data@CAL_mids

  # Observed data (with error), as an analyst would receive them
  cal_obs <- H@Data@CAL[s, , ]                                   # years x length bins
  obs <- data.frame(
    year        = years,
    catch       = H@Data@Cat[s, ],
    index       = H@Data@VInd[s, ],                                 # vulnerable biomass index
    mean_length = apply(cal_obs, 1, function(x) if (sum(x) > 0) sum(x * mids) / sum(x) else NA))

  # Truth
  ssb  <- apply(H@TSdata$SBiomass[s, , ], 1, sum)                   # sum of the 2 (identical) areas
  rp   <- H@Ref$ReferencePoints
  truth <- data.frame(
    year    = years,
    ssb     = ssb,
    ssb_rel = ssb / rp$SSB0[s],                                    # SSB/SSB0, SSB0 = unfished equilibrium
    catch   = apply(H@TSdata$Removals[s, , ], 1, sum),             # true removals
    vb      = apply(H@TSdata$VBiomass[s, , ], 1, sum))             # true vulnerable biomass
  brp <- data.frame(MSY = rp$MSY[s], FMSY = rp$FMSY[s], SSBMSY = rp$SSBMSY[s], SSB0 = rp$SSB0[s],
                    SSBMSY_SSB0 = rp$SSBMSY[s] / rp$SSB0[s],
                    SSB_SSBMSY_end = ssb[n_years] / rp$SSBMSY[s],
                    lnR0 = log(St$R0[s]))

  # Biology handed to SS3 (identical to the OM of this simulation)
  sel_age <- rowMeans(H@AtAge$Select[s, , 1:n_years])             # realized selectivity at age
  t0_ss   <- St$t0[s] + 0.5   # growth shifted by half a year: SS3 uses mid-year lengths for the
                              # catch, the OM uses start-of-year lengths (see SS3_functions.R)
  bio <- list(
    M = St$M[s], Linf = St$Linf[s], K = St$K[s], t0 = St$t0[s], LenCV = St$LenCV[s],
    L1 = St$Linf[s] * (1 - exp(-St$K[s] * (1 - t0_ss))),          # SS3 length at age 1
    a = St$a, b = St$b, L50 = St$L50[s],
    mat_age = list(St$Mat_age[s, , 1]), sel_age = list(sel_age),
    h = St$hs[s], lnR0_start = log(St$R0[s]), sigmaR = St$procsd[s],
    wt_age = list(H@AtAge$Weight[s, , 1:n_years]),
    index_cv = Ob$Isd[s], cal_ess = Ob$CAL_ESS[s])

  # OM recruitment deviations (log scale) of 1935-2025: the 15 years before 1950 are
  # the cohorts of the initial age structure (ages 15..1 in 1950)
  recdev <- data.frame(year = (years[1] - maxage):max(years))
  recdev$dev <- log(St$Perr_y[s, maxage + (recdev$year - (years[1] - 1))])
  # In the OM the recruits of the FIRST year belong to the initial age structure
  # (R0 x deviation), whereas SS3 computes them from the stock-recruitment curve at the
  # first-year SSB. The first-year deviation is corrected so both give the same recruits.
  bh <- function(S) 4 * St$hs[s] * St$R0[s] * S / (rp$SSB0[s] * (1 - St$hs[s]) + S * (5 * St$hs[s] - 1))
  i1 <- recdev$year == years[1]
  recdev$dev[i1] <- recdev$dev[i1] + log(St$R0[s] / bh(ssb[1]))

  # true selectivity in length (for reporting): length at 50% selectivity, obtained
  # from the age at 50% selectivity and the OM growth
  i50 <- which(sel_age >= 0.5)[1]
  a50 <- (i50 - 2) + (0.5 - sel_age[i50 - 1]) / (sel_age[i50] - sel_age[i50 - 1])
  sl50_true <- St$Linf[s] * (1 - exp(-St$K[s] * (a50 - St$t0[s])))

  list(error_level = error_level, sim = s, obs = obs, cal_obs = cal_obs, mids = mids,
       bins = bins, truth = truth, brp = cbind(brp, SL50 = sl50_true), bio = bio,
       recdev = recdev, cal_true = true_cal(H, s), maxage = maxage)
}

sims <- list()
for (lv in names(hist_list)) {
  for (s in seq_len(hist_list[[lv]]@OM@nsim)) {
    sims[[paste(lv, s, sep = "_")]] <- extract_sim(hist_list[[lv]], s, lv)
  }
}
saveRDS(sims, file.path(dir_res, "sims_extracted.rds"))

# long tables (as in the first version) for plots and csv files
ct_full  <- bind_rows(lapply(sims, function(x) data.frame(scenario = x$error_level, sim = x$sim, x$obs)))
ssb_true <- bind_rows(lapply(sims, function(x) data.frame(scenario = x$error_level, sim = x$sim, x$truth)))
brp_true <- bind_rows(lapply(sims, function(x) data.frame(scenario = x$error_level, sim = x$sim, x$brp)))
write.csv(ssb_true, file.path(dir_res, "ssb_true.csv"), row.names = FALSE)
write.csv(brp_true, file.path(dir_res, "brp_true.csv"), row.names = FALSE)

#===================================================================================
# 3. DATA-GAP SCENARIOS
# Small gap: 3 missing years after every 10 observed years (13-year cycle)
#            -> missing 1960-62, 1973-75, 1986-88, 1999-2001, 2012-14 and 2025
# Big gap:   5 missing years after every 10 observed years (15-year cycle)
#            -> missing 1960-64, 1975-79, 1990-94, 2005-09 and 2020-24
# The same years are removed from catch, index and length compositions.
#===================================================================================
gap_years <- list(
  "small gap" = years[((years - years[1]) %% 13) >= 10],
  "big gap"   = years[((years - years[1]) %% 15) >= 10])

scenarios_gap <- expand.grid(error_level = names(error_settings), gap = names(gap_years),
                             stringsAsFactors = FALSE) %>%
  mutate(scenario = paste0(error_level, " + ", gap))

# Observed data with gaps (long format)
obs_all <- bind_rows(
  ct_full %>% mutate(error_level = scenario),
  bind_rows(lapply(seq_len(nrow(scenarios_gap)), function(i) {
    g <- scenarios_gap[i, ]
    ct_full %>% filter(scenario == g$error_level) %>%
      mutate(error_level = scenario, scenario = g$scenario,
             catch = ifelse(year %in% gap_years[[g$gap]], NA, catch),
             index = ifelse(year %in% gap_years[[g$gap]], NA, index),
             mean_length = ifelse(year %in% gap_years[[g$gap]], NA, mean_length))
  })))
write.csv(obs_all, file.path(dir_res, "observed_data_all_scenarios.csv"), row.names = FALSE)

#--- Figure: observed data and true SSB of every scenario ------------------------------
p_obs <- obs_all %>%
  select(scenario, sim, year, catch, index, mean_length) %>%
  pivot_longer(c(catch, index, mean_length), names_to = "variable") %>%
  mutate(variable = recode(variable, catch = "Catch", index = "Abundance index",
                           mean_length = "Mean length (cm)")) %>%
  ggplot(aes(year, value, group = sim, colour = scenario)) +
  geom_line(alpha = 0.6, na.rm = TRUE) +
  facet_grid(variable ~ scenario, scales = "free_y") +
  scale_colour_manual(values = scen_colors, guide = "none") +
  scale_x_continuous(breaks = seq(1950, 2025, 25)) +
  labs(x = "Year", y = NULL) + theme_paper
save_fig(p_obs, "Fig_observed_data_scenarios.png", width = 40, height = 20)

p_ssb_true <- ggplot(ssb_true, aes(year, ssb_rel, group = sim)) +
  geom_line(alpha = 0.6, colour = "grey40") +
  facet_wrap(~scenario) +
  scale_x_continuous(breaks = seq(1950, 2025, 15)) +
  labs(x = "Year", y = expression("True SSB/SSB"[0])) + theme_paper
save_fig(p_ssb_true, "Fig_true_SSB.png", width = 28, height = 12)

#===================================================================================
# 4. RECONSTRUCTION OF CATCH AND MEAN LENGTH
# Design (revised):
#  - Each model is fitted ONLY to the observed years of the series with gaps and then
#    predicts the gap years. Data on both sides of a gap are used, as in a real
#    reconstruction (interpolation, not forecasting).
#  - The removed values are known (they were deleted by us), so the gap years are a
#    true out-of-sample test set ("block hold-out validation"): no model ever sees
#    them. This replaces the rolling-origin folds of the first version, in which later
#    folds were trained with gap values revealed from the complete series.
#  - Observed years are NOT replaced by fitted values: the reconstructed series that
#    goes to SS3 is "observed where observed, predicted where missing".
# Methods:
#  - Naive: mean of the last observed value before and the first observed value after
#    the gap (last observed value if the gap is at the end of the series)
#  - ARIMA: automatic order selection (AIC); gaps filled by Kalman smoothing
#  - GAM: smooth function of year, smoothness estimated by REML
#  - NN: feed-forward neural network (2 hidden layers), Monte Carlo dropout
#===================================================================================

#--- metrics on the gap years (series standardized with the observed mean and SD) ----
metrics_fun <- function(y, yhat, y_obs) {
  mae  <- mean(abs(y - yhat), na.rm = TRUE)
  rmse <- sqrt(mean((y - yhat)^2, na.rm = TRUE))
  mase <- mae / mean(abs(diff(y_obs[!is.na(y_obs)])), na.rm = TRUE)  # scaled by a naive one-step error
  c(mae = mae, rmse = rmse, mase = mase)
}

#--- reconstruct_series(): the four methods for ONE series ---------------------------
# y_gap : series with NA in the gap years; y_full : complete observed series (used only
# to score the predictions); returns predictions in the original units.
reconstruct_series <- function(y_gap, y_full, x_year, nn_epochs) {
  obs <- !is.na(y_gap); gap <- is.na(y_gap)
  mu  <- mean(y_gap[obs]); sdv <- sd(y_gap[obs]); if (sdv == 0) sdv <- 1
  y_sc <- (y_gap - mu) / sdv                       # z-score with OBSERVED years only
  yf_sc <- (y_full - mu) / sdv
  x_sc <- (x_year - mean(x_year)) / sd(x_year)     # standardized year (predictor of GAM/NN)
  res <- list()

  # -- Naive: mean of the neighbouring observed values ------------------------------
  pred <- y_sc
  runs <- rle(gap); ends <- cumsum(runs$lengths); starts <- ends - runs$lengths + 1
  for (r in which(runs$values)) {
    before <- if (starts[r] > 1) y_sc[starts[r] - 1] else NA
    after  <- if (ends[r] < length(y_sc)) y_sc[ends[r] + 1] else NA
    pred[starts[r]:ends[r]] <- mean(c(before, after), na.rm = TRUE)
  }
  res$Naive <- list(pred = pred, config = "mean of the neighbouring observed years")

  # -- ARIMA + Kalman smoothing --------------------------------------------------------
  # auto.arima handles the missing values through its state-space likelihood. The mean
  # and drift are not used because the series is already centred (z-score).
  res$ARIMA <- tryCatch({
    fit <- forecast::auto.arima(ts(y_sc), allowmean = FALSE, allowdrift = FALSE)
    ks  <- stats::KalmanSmooth(ts(y_sc), fit$model, nit = -1)
    sm  <- as.numeric(ks$smooth %*% as.matrix(fit$model$Z))     # smoothed state -> series
    pred <- y_sc; pred[gap] <- sm[gap]
    o <- forecast::arimaorder(fit)
    list(pred = pred, config = paste0("p=", o[1], "; d=", o[2], "; q=", o[3]))
  }, error = function(e) list(pred = rep(NA, length(y_sc)), config = paste("error:", conditionMessage(e))))

  # -- GAM -----------------------------------------------------------------------------
  res$GAM <- tryCatch({
    k_use <- min(10, sum(obs) - 1)                  # maximum basis size; REML shrinks it
    fit <- mgcv::gam(y ~ s(x, k = k_use), data = data.frame(y = y_sc[obs], x = x_sc[obs]),
                     method = "REML")
    pred <- y_sc; pred[gap] <- predict(fit, newdata = data.frame(x = x_sc[gap]))
    list(pred = pred, config = paste0("edf=", round(sum(fit$edf), 2), "; sp=", signif(fit$sp, 3)))
  }, error = function(e) list(pred = rep(NA, length(y_sc)), config = paste("error:", conditionMessage(e))))

  # -- Neural network with Monte Carlo dropout ----------------------------------------
  # Same fixed architecture as the first version: 2 dense layers of 50 ReLU units,
  # dropout 0.2, Adam, MSE loss, batch 16. Prediction = mean of 30 stochastic passes.
  res$NN <- tryCatch({
    model_nn <- keras_model_sequential() %>%
      layer_dense(50, activation = "relu", input_shape = 1) %>%
      layer_dropout(0.2) %>%
      layer_dense(50, activation = "relu") %>%
      layer_dropout(0.2) %>%
      layer_dense(1)
    model_nn %>% compile(loss = "mse", optimizer = "adam")
    model_nn %>% fit(matrix(x_sc[obs], ncol = 1), y_sc[obs],
                     epochs = nn_epochs, batch_size = 16, verbose = 0)
    x_gap <- matrix(x_sc[gap], ncol = 1)
    mc <- replicate(30, as.numeric(model_nn(x_gap, training = TRUE)))
    mc <- matrix(mc, nrow = sum(gap))
    pred <- y_sc; pred[gap] <- rowMeans(mc)
    k_clear_session(); rm(model_nn)
    list(pred = pred, config = paste0("units=50; layers=2; dropout=0.2; epochs=", nn_epochs, "; batch=16"))
  }, error = function(e) list(pred = rep(NA, length(y_sc)), config = paste("error:", conditionMessage(e))))

  # -- collect: predictions (original units) and metrics on the gap years ------------
  bind_rows(lapply(names(res), function(m) {
    met <- metrics_fun(yf_sc[gap], res[[m]]$pred[gap], y_sc)
    data.frame(model = m, year = x_year, gap = gap, obs = y_gap,
               pred = res[[m]]$pred * sdv + mu, config = res[[m]]$config,
               mae = met["mae"], rmse = met["rmse"], mase = met["mase"], row.names = NULL)
  }))
}

#--- run_rec(): one simulation x one gap scenario, both variables --------------------
run_rec <- function(task) {
  library(dplyr); library(forecast); library(mgcv); library(keras)
  full <- obs_all %>% filter(scenario == task$error_level, sim == task$sim) %>% arrange(year)
  gapd <- obs_all %>% filter(scenario == task$scenario,    sim == task$sim) %>% arrange(year)
  bind_rows(lapply(c("catch", "mean_length"), function(v) {
    reconstruct_series(gapd[[v]], full[[v]], gapd$year, nn_epochs) %>%
      mutate(var = v, sim = task$sim, scenario = task$scenario, error_level = task$error_level)
  }))
}

rec_tasks <- expand.grid(sim = seq_len(nsim_per_scenario), i = seq_len(nrow(scenarios_gap))) %>%
  mutate(scenario = scenarios_gap$scenario[i], error_level = scenarios_gap$error_level[i])

rec_file <- file.path(dir_res, "rec_series.csv")
if (force_rerun || !file.exists(rec_file)) {
  cl <- makeCluster(min(n_cores, nrow(rec_tasks)))
  clusterExport(cl, c("obs_all", "reconstruct_series", "metrics_fun", "run_rec", "nn_epochs", "rec_tasks"))
  rec_list <- parLapply(cl, seq_len(nrow(rec_tasks)), function(i) run_rec(rec_tasks[i, ]))
  stopCluster(cl)
  rec_series <- bind_rows(rec_list)
  write.csv(rec_series, rec_file, row.names = FALSE)
} else {
  rec_series <- read.csv(rec_file)
}
# stop early if a method failed everywhere (e.g. keras not available on the workers)
failed <- rec_series %>% filter(grepl("^error", config)) %>% distinct(model, config)
if (nrow(failed) > 0) { print(failed); warning("Some reconstruction models failed - see above") }

#--- performance summary and best model of each scenario x variable ------------------
rec_metrics <- rec_series %>%
  distinct(model, var, sim, scenario, config, mae, rmse, mase)
rec_summary <- rec_metrics %>%
  group_by(scenario, var, model) %>%
  summarise(mae_median = median(mae, na.rm = TRUE), rmse_median = median(rmse, na.rm = TRUE),
            mase_median = median(mase, na.rm = TRUE),
            configuration = names(sort(table(config), decreasing = TRUE))[1], .groups = "drop") %>%
  arrange(scenario, var, mae_median)
best_models <- rec_summary %>% group_by(scenario, var) %>% slice_min(mae_median, n = 1, with_ties = FALSE) %>%
  ungroup() %>% select(scenario, var, best_model = model)
write.csv(rec_metrics, file.path(dir_res, "rec_metrics.csv"), row.names = FALSE)
write.csv(rec_summary %>% left_join(best_models, by = c("scenario", "var")) %>%
            mutate(best = model == best_model),
          file.path(dir_res, "Table_reconstruction_performance.csv"), row.names = FALSE)

# hybrid series used by SS3: observed values + best-model predictions in the gap years
rec_best <- rec_series %>%
  inner_join(best_models, by = c("scenario", "var")) %>% filter(model == best_model) %>%
  mutate(value = ifelse(gap, pred, obs))
# catches cannot be negative: floor at 1% of the smallest positive observed catch
rec_best <- rec_best %>% group_by(sim, scenario, var) %>%
  mutate(value = ifelse(var == "catch", pmax(value, 0.01 * min(obs[obs > 0], na.rm = TRUE)), value)) %>%
  ungroup()
write.csv(rec_best, file.path(dir_res, "rec_best_hybrid_series.csv"), row.names = FALSE)

#--- Figures: MAE by method, and reconstructed series ----------------------------------
p_mae <- ggplot(rec_metrics, aes(model, mae)) +
  geom_boxplot(fill = "grey90", outlier.size = 0.6) +
  facet_grid(recode(var, catch = "Catch", mean_length = "Mean length") ~ scenario, scales = "free_y") +
  labs(x = "Reconstruction method", y = "MAE (gap years, standardized scale)") + theme_paper +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_mae, "Fig_reconstruction_MAE.png", width = 32, height = 16)

for (v in c("catch", "mean_length")) {
  dd <- rec_series %>% filter(var == v)
  full_v <- obs_all %>% filter(scenario %in% names(error_settings)) %>%
    select(error_level = scenario, sim, year, full = all_of(v))
  dd <- dd %>% left_join(full_v, by = c("error_level", "sim", "year"))
  p <- ggplot(dd, aes(year)) +
    geom_line(aes(y = full, group = sim), colour = "black", alpha = 0.6) +
    geom_point(data = dd %>% filter(gap), aes(y = pred, colour = model), size = 0.9, alpha = 0.8) +
    facet_wrap(~scenario) +
    labs(x = "Year", y = ifelse(v == "catch", "Catch", "Mean length (cm)"), colour = "Method") +
    theme_paper + theme(legend.position = "bottom")
  save_fig(p, paste0("Fig_reconstruction_", v, ".png"), width = 30, height = 18)
}

#===================================================================================
# 5. LENGTH COMPOSITIONS FOR THE GAP YEARS
# The observed length compositions are kept in the observed years. For each gap year a
# composition is simulated from a lognormal distribution whose mean equals the
# reconstructed mean length; its log-SD (sdlog) is the median sdlog estimated from the
# OBSERVED years of the same simulation. The number of simulated fish equals the
# effective sample size of the OM, and they are binned with the OM length bins.
# The lognormal was chosen by comparing gamma, lognormal and normal fits (AIC) to the
# observed compositions (figure below).
#===================================================================================

#--- binned maximum-likelihood fits of three candidate distributions ---------------
# (bin edges are called lo_b/up_b because "lower"/"upper" are arguments of optim)
nll_binned <- function(par, lo_b, up_b, freq, dist) {
  p <- switch(dist,
              gamma = pgamma(up_b, exp(par[1]), exp(par[2])) - pgamma(lo_b, exp(par[1]), exp(par[2])),
              lnorm = plnorm(up_b, par[1], exp(par[2])) - plnorm(lo_b, par[1], exp(par[2])),
              norm  = pnorm(up_b, par[1], exp(par[2])) - pnorm(lo_b, par[1], exp(par[2])))
  -sum(freq * log(pmax(p, 1e-12)))
}
fit_distributions <- function(mids, freq, width) {
  keep <- freq > 0; mids <- mids[keep]; freq <- freq[keep]
  if (length(mids) < 3) return(NULL)
  lower <- mids - width / 2; upper <- mids + width / 2
  mu <- sum(mids * freq) / sum(freq); sd0 <- sqrt(sum(freq * (mids - mu)^2) / sum(freq))
  start <- list(gamma = log(c(mu^2 / sd0^2, mu / sd0^2)), lnorm = c(log(mu), log(sd0 / mu)),
                norm = c(mu, log(sd0)))
  bind_rows(lapply(names(start), function(d) {
    f <- optim(start[[d]], nll_binned, lo_b = lower, up_b = upper, freq = freq, dist = d)
    data.frame(dist = d, AIC = 2 * 2 + 2 * f$value, par1 = f$par[1], par2 = exp(f$par[2]))
  }))
}

dist_fit <- bind_rows(lapply(sims, function(x) {
  width <- diff(x$mids)[1]
  bind_rows(lapply(which(rowSums(x$cal_obs) > 0), function(y) {
    f <- fit_distributions(x$mids, x$cal_obs[y, ], width)
    if (is.null(f)) return(NULL)
    f %>% mutate(delta_AIC = AIC - min(AIC), year = years[y], sim = x$sim, error_level = x$error_level)
  }))
}))
write.csv(dist_fit, file.path(dir_res, "length_distribution_fits.csv"), row.names = FALSE)
p_dist <- ggplot(dist_fit, aes(dist, delta_AIC)) + geom_boxplot(fill = "grey90", outlier.size = 0.5) +
  facet_wrap(~error_level) + labs(x = "Distribution", y = expression(Delta * "AIC")) + theme_paper
save_fig(p_dist, "Fig_length_distribution_fit.png", width = 24, height = 12)

#--- sdlog of each simulation (observed years only, gaps excluded) --------------------
sdlog_sim <- dist_fit %>% filter(dist == "lnorm") %>%
  group_by(error_level, sim) %>% summarise(sdlog = median(par2), .groups = "drop")

#--- build_lencomp(): length-composition matrix used by SS3 for one scenario ----------
# Returns counts (years x bins) for the observed years and, if reconstruct = TRUE, for
# the gap years simulated from the reconstructed mean length.
build_lencomp <- function(x, scenario, gap_yrs, reconstruct = TRUE) {
  cal <- x$cal_obs; rownames(cal) <- years
  nsamp <- rep(x$bio$cal_ess, n_years); names(nsamp) <- years
  if (length(gap_yrs) == 0) return(list(cal = cal, nsamp = nsamp))
  if (reconstruct) {
    ml <- rec_best %>% filter(var == "mean_length", sim == x$sim, scenario == !!scenario, gap)
    sdl <- sdlog_sim$sdlog[sdlog_sim$error_level == x$error_level & sdlog_sim$sim == x$sim]
    n_fish <- round(x$bio$cal_ess)
    for (y in ml$year) {
      mu_y <- ml$value[ml$year == y]
      # lognormal mean = exp(meanlog + sdlog^2/2)  ->  meanlog = log(mean) - sdlog^2/2
      len <- rlnorm(n_fish, meanlog = log(mu_y) - 0.5 * sdl^2, sdlog = sdl)
      len <- pmin(pmax(len, min(x$bins)), max(x$bins) - 1e-6)
      cal[as.character(y), ] <- hist(len, breaks = x$bins, plot = FALSE)$counts
    }
  } else {
    cal <- cal[!rownames(cal) %in% gap_yrs, , drop = FALSE]
    nsamp <- nsamp[!names(nsamp) %in% gap_yrs]
  }
  list(cal = cal, nsamp = nsamp)
}

#--- Figure: observed (black) and reconstructed (coloured) mean length + simulated -
# length distributions of the gap years (boxplots)
lc_examples <- bind_rows(lapply(seq_len(nrow(scenarios_gap)), function(i) {
  g <- scenarios_gap[i, ]
  x <- sims[[paste(g$error_level, 1, sep = "_")]]
  lc <- build_lencomp(x, g$scenario, gap_years[[g$gap]])$cal
  bind_rows(lapply(gap_years[[g$gap]], function(y) {
    data.frame(scenario = g$scenario, year = y, length = rep(x$mids, lc[as.character(y), ]))
  }))
}))
p_lc <- ggplot() +
  geom_boxplot(data = lc_examples, aes(year, length, group = year), fill = "grey90",
               colour = "grey50", outlier.size = 0.3) +
  geom_line(data = obs_all %>% filter(scenario %in% scenarios_gap$scenario, sim == 1),
            aes(year, mean_length), colour = "black", na.rm = TRUE) +
  geom_point(data = rec_best %>% filter(var == "mean_length", sim == 1, gap),
             aes(year, value, colour = best_model), size = 1.5) +
  facet_wrap(~scenario) + labs(x = "Year", y = "Length (cm)", colour = "Method") +
  theme_paper + theme(legend.position = "bottom")
save_fig(p_lc, "Fig_reconstructed_length_compositions.png", width = 30, height = 18)

#===================================================================================
# 6. STOCK ASSESSMENTS WITH STOCK SYNTHESIS (SS3)
# Five runs for each simulated population:
#  (a) Replica  : SS3 with ALL parameters fixed at the OM values (R0, selectivity and
#                 recruitment deviations of the OM), no estimation. Expected result:
#                 SS3 reproduces the OM SSB exactly. Checks that both models have the
#                 same population dynamics (weights, maturity, selectivity, timing).
#  (b) Self-test: error-free OM data (true catch, true vulnerable-biomass index,
#                 expected length compositions) and estimation of ln(R0), selectivity
#                 and recruitment deviations. Checks that the ESTIMATION is unbiased
#                 when the data are perfect.
#  (c) Observed data, complete series ("Low error" / "High error")
#  (d) Observed data + small gap, gaps reconstructed
#  (e) Observed data + big gap, gaps reconstructed
# In (d) and (e): catches = observed + reconstructed gap years; length compositions =
# observed + simulated gap years; abundance index = observed years only (SS3 accepts
# missing index years).
# Estimated in (b)-(e): ln(R0), selectivity at ages 1-5 and annual recruitment
# deviations (sigmaR fixed at the OM value). Fixed at the OM values: M, growth,
# weight, maturity, steepness. The index catchability is solved analytically.
#===================================================================================

ss_grid <- bind_rows(lapply(names(sims), function(k) {
  x <- sims[[k]]
  data.frame(key = k, error_level = x$error_level, sim = x$sim,
             scenario = c("Replica (OM parameters)", "Self-test (true data)", x$error_level,
                          paste0(x$error_level, " + small gap"), paste0(x$error_level, " + big gap")),
             stringsAsFactors = FALSE)
}))

#--- run_ss(): builds the five input files of one run, runs SS3 and reads the output -
run_ss <- function(row) {
  library(dplyr); library(r4ss)
  x  <- sims[[row$key]]
  dir_out <- file.path(dir_runs, gsub("[^A-Za-z0-9]+", "_", paste(row$key, row$scenario)))
  unlink(dir_out, recursive = TRUE); dir.create(dir_out, recursive = TRUE)

  is_replica <- grepl("^Replica", row$scenario)
  is_self    <- grepl("^Self-test", row$scenario)
  gap_type   <- if (grepl("small gap", row$scenario)) "small gap" else if (grepl("big gap", row$scenario)) "big gap" else "none"
  gap_yrs    <- if (gap_type == "none") integer(0) else gap_years[[gap_type]]

  # ---- data of this run ---------------------------------------------------------
  if (is_replica || is_self) {
    catch_df <- data.frame(year = years, catch = x$truth$catch)
    index_df <- data.frame(year = years, obs = x$truth$vb / mean(x$truth$vb), se_log = 0.05)
    cal <- x$cal_true; rownames(cal) <- years
    cal <- cal / pmax(rowSums(cal), 1e-12) * 200          # expected proportions x 200 fish
    nsamp <- rep(200, n_years)
  } else {
    if (gap_type == "none") {
      catch_df <- data.frame(year = years, catch = x$obs$catch)
    } else {
      rc <- rec_best %>% filter(var == "catch", sim == x$sim, scenario == row$scenario) %>% arrange(year)
      catch_df <- data.frame(year = rc$year, catch = rc$value)
    }
    index_df <- data.frame(year = years, obs = x$obs$index, se_log = x$bio$index_cv) %>%
      filter(!year %in% gap_yrs, !is.na(obs))
    lc <- build_lencomp(x, row$scenario, gap_yrs, reconstruct = TRUE)
    cal <- lc$cal; nsamp <- lc$nsamp
  }
  # the first OM year has no catch, so it has no length composition either
  keep  <- rowSums(cal) > 0
  cal   <- cal[keep, , drop = FALSE]; nsamp <- nsamp[keep]
  # SS3 length bins = lower edges of the OM bins (the last OM edge is the upper limit)
  lbins <- x$bins[-length(x$bins)]
  # first data bin must be >= minimum population size (5 cm): fish < 5 cm go to the first bin
  first <- which(lbins >= 5)[1]
  if (first > 1) { cal[, first] <- rowSums(cal[, 1:first, drop = FALSE]); cal <- cal[, -(1:(first - 1)), drop = FALSE]; lbins <- lbins[-(1:(first - 1))] }

  # ---- write SS3 files ------------------------------------------------------------
  write_ss_starter(dir_out)
  write_ss_forecast(dir_out, max(years))
  write_ss_wtatage(dir_out, years, x$bio$wt_age[[1]], x$bio$mat_age[[1]])
  write_ss_data(dir_out, min(years), max(years), x$maxage, catch_df, index_df, cal, nsamp,
                lbins, pop_binwidth = 5, pop_min = 5, pop_max = max(lbins) + 5)
  write_ss_control(dir_out, x$bio, min(years), max(years), x$maxage,
                   est_R0 = TRUE, est_sel = !is_replica,
                   rec_mode = if (is_replica) "fixed_om" else "estimate",
                   recdev_df = x$recdev, sel_free_ages = 5)

  ok <- run_ss_exe(dir_out, ss_exe, estimate = !is_replica, hessian = !is_replica)
  if (!ok) return(list(row = row, error = "SS3 did not produce Report.sso"))
  # convergence: if the maximum gradient is above 1e-4, restart once from the solution
  # found (ss3.par). This is the usual practice to finish a slow convergence.
  if (!is_replica) {
    g <- tryCatch(SS_output(dir_out, verbose = FALSE, printstats = FALSE, covar = FALSE)$maximum_gradient_component,
                  error = function(e) NA)
    if (is.na(g) || g > 1e-4) {
      write_ss_starter(dir_out, init_from_par = TRUE)
      ok <- run_ss_exe(dir_out, ss_exe, estimate = TRUE, hessian = TRUE)
      if (!ok) return(list(row = row, error = "SS3 re-run from ss3.par failed"))
    }
  }

  # ---- read the results --------------------------------------------------------------
  tryCatch({
    out <- SS_output(dir_out, verbose = FALSE, printstats = FALSE, covar = !is_replica)
    dq  <- out$derived_quants
    ts  <- out$timeseries %>% filter(Yr %in% years)
    ssb0 <- dq["SSB_Virgin", "Value"]
    par <- out$parameters
    # selectivity at age estimated by SS3 and the derived length at 50% selectivity
    asel <- out$ageselex %>% filter(Factor == "Asel", Fleet == 1, Yr == max(years))
    sel  <- as.numeric(asel[1, as.character(0:x$maxage)])
    i50  <- which(sel >= 0.5)[1]                     # first age with selectivity >= 0.5
    a50  <- (i50 - 2) + (0.5 - sel[i50 - 1]) / (sel[i50] - sel[i50 - 1])  # linear interpolation
    # age -> length with the OM growth curve (start of the year), same as the truth
    sl50 <- x$bio$Linf * (1 - exp(-x$bio$K * (a50 - x$bio$t0)))
    lnr0 <- par[par$Label == "SR_LN(R0)", ]
    ssb_end <- ts$SpawnBio[ts$Yr == max(years)]
    list(row = row, error = NA,
         ssb = data.frame(year = ts$Yr, ssb_est = ts$SpawnBio / ssb0),
         summary = data.frame(
           lnr0_est = lnr0$Value, lnr0_sd = lnr0$Parm_StDev, lnr0_grad = lnr0$Gradient,
           sl50_est = sl50, max_gradient = out$maximum_gradient_component,
           # Hessian invertible = covariance matrix produced with a finite log-determinant
           hessian_ok = if (is_replica) NA else (!is.null(out$CoVar) && is.finite(out$log_det_hessian)),
           # largest absolute correlation between the main estimated parameters
           # (ln(R0) and the selectivity parameters; recruitment deviations excluded)
           max_abs_corr = if (is_replica || is.null(out$CoVar)) NA else {
             main <- c("SR_LN(R0)", grep("AgeSel", par$Label, value = TRUE))
             cv <- out$CoVar[out$CoVar$Par..i == "Par" & out$CoVar$Par..j == "Par" &
                             out$CoVar$label.i %in% main & out$CoVar$label.j %in% main, ]
             if (nrow(cv) > 0) max(abs(cv$corr)) else NA },
           rmse_len = sqrt(mean((out$lendbase$Obs - out$lendbase$Exp)^2, na.rm = TRUE)),
           MSY = dq["Dead_Catch_MSY", "Value"], FMSY = dq["annF_MSY", "Value"],
           SSBMSY_SSB0 = dq["SSB_MSY", "Value"] / ssb0,
           SSB_SSBMSY_end = ssb_end / dq["SSB_MSY", "Value"],
           total_nll = out$likelihoods_used["TOTAL", "values"]))
  }, error = function(e) list(row = row, error = conditionMessage(e)))
}

ss_file <- file.path(dir_res, "ss_results.rds")
if (force_rerun || !file.exists(ss_file)) {
  cl <- makeCluster(min(n_cores, nrow(ss_grid)))
  clusterExport(cl, c("ss_grid", "sims", "run_ss", "build_lencomp", "rec_best", "sdlog_sim",
                      "gap_years", "years", "n_years", "dir_runs", "ss_exe",
                      "write_ss_starter", "write_ss_forecast", "write_ss_data", "write_ss_control",
                      "write_ss_wtatage", "run_ss_exe"))
  ss_res <- parLapply(cl, seq_len(nrow(ss_grid)), function(i) run_ss(ss_grid[i, ]))
  stopCluster(cl)
  saveRDS(ss_res, ss_file)
} else {
  ss_res <- readRDS(ss_file)
}

# runs that failed (if any) are listed and excluded
ss_err <- bind_rows(lapply(ss_res, function(r) if (!is.na(r$error)) data.frame(r$row, error = r$error)))
if (nrow(ss_err) > 0) { print(ss_err); write.csv(ss_err, file.path(dir_res, "ss_failed_runs.csv"), row.names = FALSE) }
ss_ok <- ss_res[sapply(ss_res, function(r) is.na(r$error))]

ssb_ss  <- bind_rows(lapply(ss_ok, function(r) data.frame(r$row, r$ssb)))
summ_ss <- bind_rows(lapply(ss_ok, function(r) data.frame(r$row, r$summary)))
write.csv(ssb_ss,  file.path(dir_res, "ssb_ss_out.csv"), row.names = FALSE)
write.csv(summ_ss, file.path(dir_res, "summary_ss_out.csv"), row.names = FALSE)

#===================================================================================
# 7. BIAS, REFERENCE POINTS AND FIGURES
# The bias figures answer THREE separate questions, in this order (each has its own figure):
#   Step 1  Are SS3 and the OM the same model?       -> "Replica" and "Self-test" (Fig_model_equivalence_bias)
#           Replica   = SS3 receives the OM parameters (nothing estimated) and the true catch.
#           Self-test = SS3 estimates its parameters from the TRUE data (no observation error).
#           bias = SS3 - truth (OM). Should be ~0: this is the only measure of model equivalence.
#   Step 2  How well does SS3 estimate when data have observation error?  -> "Baseline bias" (Fig_baseline_and_data_bias, row 1)
#           Baseline bias = SS3 with complete (but noisy) data - truth (OM).
#           This is ordinary assessment estimation error, NOT a difference between the models.
#           (It was called "structural bias" in the first version, which mixed the two things.)
#   Step 3  What does reconstructing the data change, within the same model (SS3)?  -> "Data bias" (Fig_baseline_and_data_bias, rows 2-3)
#           Data bias = SS3 with reconstructed data - SS3 with complete data  (the quantity of interest).
#   Total bias = SS3 with reconstructed data - truth  (= baseline + data); kept in the tables.
#===================================================================================
truth_long <- ssb_true %>% select(error_level = scenario, sim, year, ssb_true = ssb_rel)
ssb_cmp <- ssb_ss %>%
  left_join(truth_long, by = c("error_level", "sim", "year")) %>%
  left_join(ssb_ss %>% filter(scenario == error_level) %>%
              select(error_level, sim, year, ssb_complete = ssb_est),
            by = c("error_level", "sim", "year"))

bias_all <- bind_rows(
  ssb_cmp %>% filter(grepl("^Replica|^Self-test", scenario)) %>%
    mutate(type = "Diagnostic", bias = ssb_est - ssb_true),
  ssb_cmp %>% filter(scenario == error_level) %>%
    mutate(type = "Baseline", bias = ssb_est - ssb_true),
  ssb_cmp %>% filter(grepl("gap", scenario)) %>%
    mutate(type = "Data", bias = ssb_est - ssb_complete),
  ssb_cmp %>% filter(grepl("gap", scenario)) %>%
    mutate(type = "Total", bias = ssb_est - ssb_true))
write.csv(bias_all, file.path(dir_res, "ssb_bias_all.csv"), row.names = FALSE)

rmse_tab <- bias_all %>% group_by(scenario, type) %>%
  summarise(RMSE = sqrt(mean(bias^2, na.rm = TRUE)),
            bias_terminal = mean(bias[year == max(years)], na.rm = TRUE), .groups = "drop")
write.csv(rmse_tab, file.path(dir_res, "Table_SSB_bias_RMSE.csv"), row.names = FALSE)

#--- Figure: diagnostics (replica and self-test) ------------------------------------
p_diag <- ggplot() +
  geom_line(data = truth_long, aes(year, ssb_true, group = sim), colour = "grey60", linewidth = 1.2) +
  geom_line(data = ssb_cmp %>% filter(grepl("^Replica|^Self-test", scenario)),
            aes(year, ssb_est, group = sim), colour = "#d95f02", linetype = 2) +
  facet_grid(error_level ~ sub(" \\(.*", "", scenario)) +
  scale_x_continuous(breaks = seq(1950, 2025, 15)) +
  labs(x = "Year", y = expression("SSB/SSB"[0])) + theme_paper
save_fig(p_diag, "Fig_SS3_OM_diagnostics.png", width = 28, height = 16)

#--- Figure: SSB/SSB0 trajectories (truth vs SS3, all scenarios) --------------------
d_traj <- ssb_cmp %>% filter(!grepl("^Replica|^Self-test", scenario))
p_traj <- ggplot() +
  geom_line(data = truth_long, aes(year, ssb_true, group = sim, colour = "Truth (OM)"), alpha = 0.7, linewidth = 1) +
  geom_line(data = d_traj, aes(year, ssb_est, group = interaction(sim, scenario), colour = scenario), alpha = 0.7) +
  facet_wrap(~error_level) + scale_colour_manual(values = scen_colors) +
  scale_x_continuous(breaks = seq(1950, 2025, 15)) +
  labs(x = "Year", y = expression("SSB/SSB"[0]), colour = NULL) + theme_paper + theme(legend.position = "bottom")
save_fig(p_traj, "Fig_SSB_trajectories.png", width = 32, height = 16)

#--- helper: median line + 50% and 90% bands of the bias over time -----------------
# Bands (instead of boxplots) stay readable with few simulations and with many.
# 'd' needs the columns: bias, year, panel (column facets) and rowvar (row facets).
bias_band_plot <- function(d, colour) {
  s <- d %>% group_by(rowvar, panel, year) %>%
    summarise(med = median(bias, na.rm = TRUE),
              q05 = quantile(bias, 0.05, na.rm = TRUE), q25 = quantile(bias, 0.25, na.rm = TRUE),
              q75 = quantile(bias, 0.75, na.rm = TRUE), q95 = quantile(bias, 0.95, na.rm = TRUE),
              .groups = "drop")
  ggplot(s, aes(year)) +
    geom_ribbon(aes(ymin = q05, ymax = q95), fill = colour, alpha = 0.20) +   # 90% of simulations
    geom_ribbon(aes(ymin = q25, ymax = q75), fill = colour, alpha = 0.40) +   # 50% of simulations
    geom_line(aes(y = med), colour = colour, linewidth = 0.9) +               # median
    geom_hline(yintercept = 0, linetype = 2, colour = "red") +
    facet_grid(rowvar ~ panel) +
    scale_x_continuous(breaks = seq(1950, 2025, 15)) +
    labs(x = "Year", y = expression("Bias in SSB/SSB"[0])) + theme_paper
}

#--- scenario order used in every figure and table (diagnostic first, then low and high error) ----
scen_order <- c("Self-test (true data)", "Low error", "Low error + small gap", "Low error + big gap",
                "High error", "High error + small gap", "High error + big gap")

#--- Figure: model equivalence (Replica and Self-test: SS3 - OM with TRUE data) ------------
# Step 1 of the bias analysis. Replica = OM parameters fixed in SS3; Self-test = SS3 estimates
# from error-free data. Both should stay close to zero if SS3 and the OM are the same model.
d1 <- bias_all %>% filter(type == "Diagnostic") %>%
  mutate(panel  = factor(sub(" \\(.*", "", scenario), levels = c("Replica", "Self-test")),
         rowvar = factor(error_level, levels = c("Low error", "High error")))
save_fig(bias_band_plot(d1, "#7570b3"), "Fig_model_equivalence_bias.png", width = 28, height = 16)

#--- Figure: baseline bias and data bias on the SAME scale ----------------------------------
# Steps 2 and 3 of the bias analysis, drawn together so the reader can compare their size:
#   row 1  baseline bias = SS3 with complete noisy data - truth (estimation error with noisy data)
#   rows 2-3 data bias  = SS3 with reconstructed data - SS3 with complete data (small / big gap)
# Columns = error level. Median line, 50% and 90% bands across simulations, and the RMSE
# (all years and simulations) written in each panel.
d_bd <- bias_all %>% filter(type %in% c("Baseline", "Data")) %>%
  mutate(row = case_when(type == "Baseline" ~ "Baseline bias\n(complete noisy data)",
                         grepl("small", scenario) ~ "Data bias\n(small gap)",
                         TRUE ~ "Data bias\n(big gap)"),
         row = factor(row, levels = c("Baseline bias\n(complete noisy data)", "Data bias\n(small gap)",
                                      "Data bias\n(big gap)")),
         col = factor(error_level, levels = c("Low error", "High error")))
s_bd <- d_bd %>% group_by(row, col, type, year) %>%
  summarise(med = median(bias, na.rm = TRUE),
            q05 = quantile(bias, 0.05, na.rm = TRUE), q25 = quantile(bias, 0.25, na.rm = TRUE),
            q75 = quantile(bias, 0.75, na.rm = TRUE), q95 = quantile(bias, 0.95, na.rm = TRUE),
            .groups = "drop")
lab_bd <- d_bd %>% group_by(row, col) %>%
  summarise(rmse = sqrt(mean(bias^2, na.rm = TRUE)), .groups = "drop") %>%
  mutate(txt = sprintf("RMSE = %.3f", rmse))
cols_bd <- c(Baseline = "#e41a1c", Data = "#1b9e77")
p_bd <- ggplot(s_bd, aes(year)) +
  geom_ribbon(aes(ymin = q05, ymax = q95, fill = type), alpha = 0.20) +   # 90% of simulations
  geom_ribbon(aes(ymin = q25, ymax = q75, fill = type), alpha = 0.40) +   # 50% of simulations
  geom_line(aes(y = med, colour = type), linewidth = 0.9) +               # median
  geom_hline(yintercept = 0, linetype = 2) +
  geom_text(data = lab_bd, aes(x = max(years), y = 0.17, label = txt), hjust = 1, size = 4.2) +
  facet_grid(row ~ col) +
  scale_fill_manual(values = cols_bd, guide = "none") + scale_colour_manual(values = cols_bd, guide = "none") +
  scale_x_continuous(breaks = seq(1950, 2025, 15)) +
  coord_cartesian(ylim = c(-0.40, 0.20)) +
  labs(x = "Year", y = expression("Bias in SSB/SSB"[0])) + theme_paper
save_fig(p_bd, "Fig_baseline_and_data_bias.png", width = 28, height = 22)

#--- Biological reference points: relative error (estimate - true) / true -----------
brp_cmp <- summ_ss %>% filter(!grepl("^Replica", scenario)) %>%
  select(error_level, sim, scenario, MSY, FMSY, SSBMSY_SSB0, SSB_SSBMSY_end, lnr0_est, sl50_est) %>%
  pivot_longer(c(MSY, FMSY, SSBMSY_SSB0, SSB_SSBMSY_end, lnr0_est, sl50_est), names_to = "quantity", values_to = "estimate") %>%
  left_join(brp_true %>% rename(error_level = scenario, lnr0_est = lnR0, sl50_est = SL50) %>%
              select(error_level, sim, MSY, FMSY, SSBMSY_SSB0, SSB_SSBMSY_end, lnr0_est, sl50_est) %>%
              pivot_longer(-c(error_level, sim), names_to = "quantity", values_to = "true"),
            by = c("error_level", "sim", "quantity")) %>%
  mutate(rel_error = (estimate - true) / true,
         quantity = recode(quantity, MSY = "MSY", FMSY = "F[MSY]", SSBMSY_SSB0 = "SSB[MSY]/SSB[0]",
                           SSB_SSBMSY_end = "SSB[2025]/SSB[MSY]", lnr0_est = "ln(R[0])", sl50_est = "SL[50]"))
write.csv(brp_cmp, file.path(dir_res, "reference_points_comparison.csv"), row.names = FALSE)
write.csv(brp_cmp %>% group_by(scenario, quantity) %>%
            summarise(median_rel_error = median(rel_error, na.rm = TRUE), q25 = quantile(rel_error, 0.25, na.rm = TRUE),
                      q75 = quantile(rel_error, 0.75, na.rm = TRUE), .groups = "drop"),
          file.path(dir_res, "Table_reference_points_relative_error.csv"), row.names = FALSE)

#--- Figure: relative error of the reference points, scenarios in a fixed order -------------
brp_plot <- brp_cmp %>% mutate(scenario = factor(scenario, levels = scen_order))
p_brp <- ggplot(brp_plot, aes(scenario, rel_error)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "red") +
  geom_jitter(width = 0.15, alpha = 0.4, colour = "grey50", size = 0.8) +
  geom_boxplot(fill = "grey90", outlier.shape = NA, alpha = 0.6) +
  facet_wrap(~quantity, scales = "free_y", labeller = label_parsed) +
  labs(x = "Scenario", y = "Relative error (estimate - true) / true") +
  theme_paper + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_brp, "Fig_reference_points_relative_error.png", width = 32, height = 20)

#--- Table: summary of performance by scenario (one row per scenario) -----------------------
# RMSE and median terminal-year (2025) bias of SSB/SSB0 for each bias component, median relative
# error of the main reference points and the share of populations whose stock status was
# MISCLASSIFIED: truly above SSBMSY in 2025 (true SSB2025/SSBMSY > 1) but estimated below it.
ssb_summary <- bias_all %>% group_by(scenario, type) %>%
  summarise(RMSE = sqrt(mean(bias^2, na.rm = TRUE)),
            median_bias_2025 = median(bias[year == max(years)], na.rm = TRUE), .groups = "drop")
rp_summary <- brp_cmp %>% group_by(scenario, quantity) %>%
  summarise(median_rel_error = median(rel_error, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = quantity, values_from = median_rel_error)
status_summary <- brp_cmp %>% filter(quantity == "SSB[2025]/SSB[MSY]", true > 1) %>%
  group_by(scenario) %>% summarise(misclassified_status = mean(estimate < 1), .groups = "drop")
write.csv(ssb_summary %>% left_join(rp_summary, by = "scenario") %>% left_join(status_summary, by = "scenario"),
          file.path(dir_res, "Table_summary_performance.csv"), row.names = FALSE)
# the self-test runs of both error levels are also summarised separately
write.csv(brp_cmp %>% filter(grepl("^Self", scenario)) %>% group_by(error_level, quantity) %>%
            summarise(median_rel_error = median(rel_error, na.rm = TRUE),
                      misclassified_status = if (first(quantity) == "SSB[2025]/SSB[MSY]")
                        mean(estimate[true > 1] < 1) else NA, .groups = "drop"),
          file.path(dir_res, "Table_selftest_by_error_level.csv"), row.names = FALSE)

#--- Figure: convergence diagnostics and fit to the length compositions ------------
# The SD of ln(R0) is only available when the Hessian could be inverted; runs without an
# invertible Hessian are shown as missing (not as zero).
diag_long <- summ_ss %>% filter(!grepl("^Replica", scenario)) %>%
  mutate(lnr0_sd = ifelse(hessian_ok %in% TRUE, lnr0_sd, NA),
         scenario = factor(scenario, levels = scen_order)) %>%
  select(scenario, lnr0_est, lnr0_sd, sl50_est, max_gradient, rmse_len) %>%
  pivot_longer(-scenario, names_to = "metric") %>%
  mutate(metric = recode(metric, lnr0_est = "ln(R[0])~estimate", lnr0_sd = "ln(R[0])~SD",
                         sl50_est = "SL[50]~(derived)", max_gradient = "Maximum~gradient",
                         rmse_len = "RMSE~length~compositions"),
         metric = factor(metric, levels = c("ln(R[0])~estimate", "ln(R[0])~SD", "SL[50]~(derived)",
                                            "Maximum~gradient", "RMSE~length~compositions")))
p_par <- ggplot(diag_long, aes(scenario, value)) +
  geom_jitter(width = 0.2, alpha = 0.4, colour = "grey60", na.rm = TRUE) +
  geom_boxplot(outlier.shape = NA, colour = "grey30", alpha = 0.5, na.rm = TRUE) +
  facet_wrap(~metric, scales = "free_y", labeller = label_parsed) +
  labs(x = "Scenario", y = "Value") + theme_paper +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_par, "Fig_SS3_estimates_diagnostics.png", width = 32, height = 20)

# convergence summary (share of runs with invertible Hessian and maximum gradient)
write.csv(summ_ss %>% filter(!grepl("^Replica", scenario)) %>% group_by(scenario) %>%
            summarise(n = n(), hessian_ok = mean(hessian_ok %in% TRUE),
                      median_max_gradient = median(max_gradient, na.rm = TRUE),
                      gradient_above_0.01 = mean(max_gradient > 0.01, na.rm = TRUE),
                      max_abs_corr = max(max_abs_corr, na.rm = TRUE), .groups = "drop"),
          file.path(dir_res, "Table_convergence.csv"), row.names = FALSE)

#--- Sources of the baseline bias (post hoc regression) ----------------------------------
# Why is the baseline bias systematically negative? For each population of each error level,
# the mean baseline bias (SS3 with complete noisy data - truth, averaged over years) is regressed on:
#   sl50_err   relative error of the SL50 derived from the estimated selectivity (selectivity effect)
#   sigmaR2    variance of the recruitment deviations of that population (lognormal mean-median effect)
#   dev_all    mean of the true recruitment deviations 1935-2025 (sum-to-zero constraint in SS3)
#   dev_early  mean of the true deviations of the cohorts born before 1950 (initial stock)
# An intercept close to zero means that these variables account for the systematic part of the bias.
src_dat <- bias_all %>% filter(type == "Baseline") %>%
  group_by(error_level, sim) %>% summarise(bias_mean = mean(bias, na.rm = TRUE), .groups = "drop") %>%
  left_join(bind_rows(lapply(sims, function(x) data.frame(
    error_level = x$error_level, sim = x$sim, sl50_true = x$brp$SL50, sigmaR2 = x$bio$sigmaR^2,
    dev_all = mean(x$recdev$dev), dev_early = mean(x$recdev$dev[x$recdev$year < min(years)])))),
    by = c("error_level", "sim")) %>%
  left_join(summ_ss %>% filter(scenario %in% c("Low error", "High error")) %>%
              select(error_level, sim, sl50_est), by = c("error_level", "sim")) %>%
  mutate(sl50_err = sl50_est / sl50_true - 1)
src_tab <- bind_rows(lapply(split(src_dat, src_dat$error_level), function(w) {
  m <- lm(bias_mean ~ sl50_err + sigmaR2 + dev_all + dev_early, data = w)
  cf <- summary(m)$coefficients
  data.frame(error_level = w$error_level[1], term = rownames(cf), estimate = cf[, 1], std_error = cf[, 2],
             p_value = cf[, 4], r_squared = summary(m)$r.squared,
             mean_of_variable = c(NA, mean(w$sl50_err), mean(w$sigmaR2), mean(w$dev_all), mean(w$dev_early)),
             row.names = NULL)
}))
write.csv(src_tab, file.path(dir_res, "Table_baseline_bias_sources.csv"), row.names = FALSE)

message("Finished. Results in: ", dir_res)
