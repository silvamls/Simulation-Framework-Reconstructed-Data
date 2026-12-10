#=====================================================================================
# STOCK SYNTHESIS (SS3) FILE WRITERS
# The four SS3 input files (starter, forecast, data and control) are written here as
# plain text, line by line. Writing them directly (instead of reading a template and
# editing it with r4ss) keeps every setting visible in this script and avoids
# differences between r4ss versions. r4ss is used only to READ the SS3 output.
#=====================================================================================

#-------------------------------------------------------------------------------------
# write_ss_starter(): starter.ss tells SS3 which files to read and what to report
#-------------------------------------------------------------------------------------
# init_from_par = TRUE restarts the estimation from the previous solution (ss3.par);
# it is used to re-run a model whose maximum gradient was still above the criterion.
write_ss_starter <- function(dir_out, init_from_par = FALSE) {
  txt <- c(
    "#C starter file written by Simulation_Framework_Reconstructed_Data.R",
    "datafile.dat #_datfile",
    "controlfile.ctl #_ctlfile",
    paste(as.integer(init_from_par), "#_init_values_src (0 = INIT values of the control file; 1 = ss3.par)"),
    "0 #_run_display_detail",
    "1 #_detailed_age_structure",
    "0 #_checkup",
    "0 #_parmtrace",
    "0 #_cumreport",
    "0 #_prior_like",
    "1 #_soft_bounds",
    "1 #_N_bootstraps (1 = only echo the data file)",
    "10 #_last_estimation_phase",
    "0 #_MCMCburn",
    "1 #_MCMCthin",
    "0 #_jitter_fraction",
    "-1 #_minyr_sdreport",
    "-2 #_maxyr_sdreport",
    "0 #_N_STD_yrs",
    "1e-05 #_converge_criterion",
    "0 #_retro_yr",
    "0 #_min_age_summary_bio",
    "1 #_depl_basis (1 = SSB/SSB0, i.e. relative to unfished spawning biomass)",
    "1 #_depl_denom_frac",
    "4 #_SPR_basis",
    "3 #_F_reporting_units (3 = sum of apical F = apical F with one fleet, same definition as FMSY in the operating model)",
    "0 #_F_std_basis (0 = raw F, not relative to FMSY)",
    "0 #_MCMC_output_detail",
    "0 #_ALK_tolerance",
    "-1 #_seed",
    "3.30 #_final")
  writeLines(txt, file.path(dir_out, "starter.ss"))
}

#-------------------------------------------------------------------------------------
# write_ss_forecast(): forecast.ss is needed for the MSY benchmarks (MSY, FMSY, SSBMSY)
# No real forecast is used in this study; one forecast year is the minimum.
#-------------------------------------------------------------------------------------
write_ss_forecast <- function(dir_out, end_yr) {
  txt <- c(
    "#C forecast file written by Simulation_Framework_Reconstructed_Data.R",
    "1 #_benchmarks (1 = calculate MSY and SPR reference points)",
    "2 #_MSY (2 = calculate FMSY)",
    "0.4 #_SPRtarget",
    "0.4 #_Btarget",
    "#_Bmark_years: beg_bio end_bio beg_selex end_selex beg_relF end_relF beg_recr_dist end_recr_dist beg_SRparm end_SRparm",
    "0 0 0 0 0 0 0 0 0 0",
    "2 #_Bmark_relF_Basis",
    "1 #_Forecast",
    "1 #_Nforecastyrs",
    "1 #_F_scalar",
    "#_Fcast_years: beg_selex end_selex beg_relF end_relF beg_recruits end_recruits",
    "0 0 0 0 0 0",
    "1 #_Fcast_selex",
    "1 #_ControlRuleMethod",
    "0.4 #_BforconstantF",
    "0.1 #_BfornoF",
    "1 #_Flimitfraction",
    "3 #_N_forecast_loops",
    "3 #_First_forecast_loop_with_stochastic_recruitment",
    "0 #_fcast_rec_option",
    "1 #_fcast_rec_val",
    "0 #_Fcast_loop_control_5",
    paste(end_yr + 1, "#_FirstYear_for_caps_and_allocations"),
    "0 #_stddev_of_log_catch_ratio",
    "0 #_Do_West_Coast_gfish_rebuilder_output",
    paste(end_yr, "#_Ydecl"),
    paste(end_yr, "#_Yinit"),
    "1 #_fleet_relative_F",
    "2 #_basis_for_fcast_catch_tuning",
    "-9999 -1 # fleet max catch (none)",
    "-9999 -1 # area max catch (none)",
    "-9999 -1 # allocation groups (none)",
    "2 #_InputBasis",
    "-9999 0 0 0 # forecast catches (none)",
    "999 # verify end of input")
  writeLines(txt, file.path(dir_out, "forecast.ss"))
}

#-------------------------------------------------------------------------------------
# write_ss_data(): datafile.dat
# Arguments
#   catch_df : data.frame(year, catch) - complete catch series (SS3 needs every year)
#   index_df : data.frame(year, obs, se_log) - abundance index; years may be missing
#   lencomp  : matrix (years x length bins) with counts; rownames = years; may skip years
#   nsamp    : input sample size of each length composition (vector, one per row)
#   lbins    : lower edges of the length bins of the composition data
#   n_ages   : maximum age (plus group)
# Two fleets are defined:
#   fleet 1 = the fishery (catches and length compositions)
#   fleet 2 = the abundance index; its selectivity mirrors the fishery (vulnerable
#             biomass index, exactly how the operating model builds Data@VInd) and it
#             is observed at the start of the year (month 1), also as in the OM.
#-------------------------------------------------------------------------------------
write_ss_data <- function(dir_out, styr, endyr, n_ages, catch_df, index_df,
                          lencomp, nsamp, lbins, pop_binwidth, pop_min, pop_max) {
  fmt <- function(x) format(x, scientific = FALSE, trim = TRUE)
  txt <- c(
    "#C data file written by Simulation_Framework_Reconstructed_Data.R",
    paste(styr, "#_styr"), paste(endyr, "#_endyr"),
    "1 #_nseas", "12 #_months_per_seas", "2 #_Nsubseasons",
    "1 #_spawn_month (spawning at the start of the year, as in the operating model)",
    "1 #_Nsexes (one combined sex, as in the operating model)",
    paste(n_ages, "#_Nages"),
    "1 #_N_areas", "2 #_Nfleets",
    "#_fleetinfo: type surveytiming area units need_catch_mult fleetname",
    "1 -1 1 1 0 Fishery",
    "3 1 1 2 0 Index",
    "#_Catch data: year season fleet catch catch_se")
  # catch: SS3 needs a value for every year; very small CV (0.01) so catches are
  # treated as (almost) known, as is usual in SS3
  txt <- c(txt, paste(catch_df$year, 1, 1, fmt(round(catch_df$catch, 4)), 0.01),
           "-9999 0 0 0 0",
           "#_CPUEinfo: fleet units errtype SD_report",
           "1 1 0 0",
           "2 1 0 0",
           "#_CPUE data: year month fleet obs se_log")
  if (!is.null(index_df) && nrow(index_df) > 0) {
    txt <- c(txt, paste(index_df$year, 1, 2, fmt(round(index_df$obs, 6)),
                        fmt(round(index_df$se_log, 4))))
  }
  txt <- c(txt, "-9999 1 1 1 1",
           "0 #_N_discard_fleets",
           "0 #_use_meanbodywt",
           "#_population length bins",
           "2 # length bin method (2 = generate from width, min and max)",
           paste(pop_binwidth, "# binwidth for population size comp"),
           paste(pop_min, "# minimum size in the population (lower edge of first bin and size at age 0)"),
           paste(pop_max, "# maximum size in the population (lower edge of last bin)"),
           "1 #_use_lencomp",
           "#_len_info: mintailcomp addtocomp combine_M_F CompressBins CompError ParmSelect minsamplesize",
           "-1 0.001 0 0 0 0 0.001",
           "-1 0.001 0 0 0 0 0.001",
           paste(length(lbins), "#_N_lbins"),
           paste(lbins, collapse = " "),
           "#_lencomp: year month fleet sex part Nsamp counts...")
  if (!is.null(lencomp) && nrow(lencomp) > 0) {
    yrs <- as.integer(rownames(lencomp))
    for (i in seq_len(nrow(lencomp))) {
      txt <- c(txt, paste(yrs[i], 7, 1, 0, 0, round(nsamp[i], 2),
                          paste(fmt(round(lencomp[i, ], 3)), collapse = " ")))
    }
  }
  txt <- c(txt, paste(c("-9999", rep(0, 5 + length(lbins))), collapse = " "),
           "0 #_N_agebins (no age data)",
           "0 #_use_MeanSize_at_Age_obs",
           "0 #_N_environ_variables",
           "0 #_N_sizefreq_methods",
           "0 #_do_tags",
           "0 #_morphcomp_data",
           "0 #_use_selectivity_priors",
           "999")
  writeLines(txt, file.path(dir_out, "datafile.dat"))
}

#-------------------------------------------------------------------------------------
# write_ss_control(): controlfile.ctl
# Every biological setting is copied from the operating model of the same simulation
# (argument 'bio', one row of the biology table built in section 2), so that the
# assessment model and the operating model describe the same population:
#   - von Bertalanffy growth with L1 at age 1 and Linf (A2 = 999), same K
#   - CV of length at age = LenCV of the OM
#   - maturity at age read directly from the OM (maturity option 3)
#   - fecundity = a * L^b = body weight (spawning output = mature biomass, as the OM)
#   - natural mortality, steepness, Beverton-Holt, one platoon, plus group at maxage
#   - selectivity at age (pattern 17, one parameter per age), which can reproduce the
#     realized OM selectivity at age exactly (a parametric curve could not: see the
#     replica diagnostic in section 6)
#   - empirical weight at age from the OM (wtatage.ss)
#   - growth shifted by +0.5 yr so that the mid-year length at age used by SS3 for the
#     catch equals the start-of-year length at age used by the OM
# Arguments that control what is FIXED and what is ESTIMATED:
#   est_R0      : TRUE = estimate ln(R0); FALSE = fix at the OM value
#   est_sel     : TRUE = estimate selectivity of ages 1..sel_free_ages
#   rec_mode    : "estimate" = annual deviations estimated with sigmaR = OM sigma
#                 "fixed_om" = deviations read from the OM and kept fixed
#   recdev_df   : data.frame(year, dev) used when rec_mode = "fixed_om"
#-------------------------------------------------------------------------------------
write_ss_control <- function(dir_out, bio, styr, endyr, n_ages,
                             est_R0 = TRUE, est_sel = TRUE,
                             rec_mode = c("estimate", "fixed_om"),
                             recdev_df = NULL, sigmaR = NULL, sel_free_ages = 5) {
  rec_mode <- match.arg(rec_mode)
  # helper that writes one 14-column SS3 parameter line
  pl <- function(lo, hi, init, phase, name, prior = init, pr_sd = 99, pr_type = 0) {
    paste(lo, hi, signif(init, 8), signif(prior, 8), pr_sd, pr_type, phase,
          "0 0 0 0 0 0 0 #", name)
  }
  if (is.null(sigmaR)) sigmaR <- bio$sigmaR
  mat_vec <- unlist(bio$mat_age)                # maturity at ages 0..maxage from the OM
  # selectivity in SS3 double-normal form (see section 2 for the conversion)
  sel_ph  <- ifelse(est_sel, 2, -2)
  r0_ph   <- ifelse(est_R0, 1, -1)
  # selectivity at age of the OM (ages 0..maxage) converted to pattern-17 parameters
  sel_om   <- pmax(unlist(bio$sel_age), 1e-6)
  sel_par  <- c(0, diff(log(sel_om)))
  # ages above sel_free_ages keep the OM increments (selectivity > 0.98 there, almost flat);
  # they are always fixed, so only the ascending limb (ages 1..sel_free_ages) is estimated
  sel_lines <- sapply(0:n_ages, function(a) {
    free <- a >= 1 & a <= sel_free_ages
    # free ages have a lower bound of 0 (selectivity cannot decrease with age on the
    # ascending limb), which keeps the curve monotonic, as in the operating model
    pl(ifelse(free, 0, -10), 20, sel_par[a + 1], ifelse(free, sel_ph, -2),
       paste0("AgeSel_P_", a + 1, "_Fishery(1) age ", a))
  })

  txt <- c(
    "#C control file written by Simulation_Framework_Reconstructed_Data.R",
    "1 # read wtatage.ss (empirical weight at age from the operating model, see write_ss_wtatage)",
    "1 #_N_Growth_Patterns",
    "1 #_N_platoons_Within_GrowthPattern (one platoon, as in the operating model)",
    "4 # recr_dist_method",
    "1 # recr_global_area",
    "1 # number of recruitment settlement assignments",
    "0 # unused option",
    "1 1 1 0 # GPattern month area age",
    "0 #_Nblock_Patterns",
    "1 #_time-vary adjust method",
    "1 1 1 1 1 # autogen",
    "0 #_natM_type (one constant M)",
    "1 # GrowthModel (von Bertalanffy)",
    "1 #_Age_for_L1 (length at age 1 is given below)",
    "999 #_Growth_Age_for_L2 (999 = L2 is Linf)",
    "0 #_exponential decay for growth above maxage",
    "0 #_placeholder",
    "0 #_SD_add_to_LAA",
    "0 #_CV_Growth_Pattern (CV is a function of length at age)",
    "3 #_maturity_option (3 = read maturity at age, taken from the operating model)",
    paste(round(mat_vec, 6), collapse = " "),
    "0 #_First_Mature_Age",
    "2 #_fecundity option (2: eggs = a*L^b; with a,b of the weight-length relation, eggs = weight)",
    "0 #_hermaphroditism option",
    "1 #_parameter_offset_approach",
    "#_growth_parms: LO HI INIT PRIOR PR_SD PR_type PHASE env dev dev_minyr dev_maxyr dev_PH Block Blk_Fxn",
    pl(0.01, 2, bio$M, -1, "NatM_p_1_Fem_GP_1"),
    pl(1, 60, bio$L1, -1, "L_at_Amin_Fem_GP_1"),
    pl(50, 300, bio$Linf, -1, "L_at_Amax_Fem_GP_1"),
    pl(0.01, 1, bio$K, -1, "VonBert_K_Fem_GP_1"),
    pl(0.01, 0.5, bio$LenCV, -1, "CV_young_Fem_GP_1"),
    pl(0.01, 0.5, bio$LenCV, -1, "CV_old_Fem_GP_1"),
    pl(0, 1, bio$a, -1, "Wtlen_1_Fem_GP_1"),
    pl(2, 4, bio$b, -1, "Wtlen_2_Fem_GP_1"),
    pl(1, 200, bio$L50, -1, "Mat50%_Fem_GP_1 (not used with maturity option 3)"),
    pl(-3, 3, -0.3, -1, "Mat_slope_Fem_GP_1 (not used with maturity option 3)"),
    pl(0, 1, bio$a, -1, "Eggs_alpha_Fem_GP_1"),
    pl(2, 4, bio$b, -1, "Eggs_beta_Fem_GP_1"),
    pl(0.1, 10, 1, -1, "CohortGrowDev"),
    pl(0.01, 0.99, 0.5, -1, "FracFemale_GP_1"),
    "0 0 0 0 0 0 0 0 0 0 #_seasonal effects on biology parameters (none)",
    "3 #_Spawner-Recruitment (3 = Beverton-Holt, as in the operating model)",
    "0 # use steepness in initial equilibrium recruitment",
    "0 # future feature",
    "#_SR parms: LO HI INIT PRIOR PR_SD PR_type PHASE env use_dev dev_mnyr dev_mxyr dev_PH Block Blk_Fxn",
    pl(1, 20, bio$lnR0_start, r0_ph, "SR_LN(R0)"),
    pl(0.2, 1, bio$h, -1, "SR_BH_steep"),
    pl(0.001, 2, sigmaR, -1, "SR_sigmaR"),
    pl(-5, 5, 0, -1, "SR_regime"),
    pl(-1, 1, 0, -1, "SR_autocorr"))

  if (rec_mode == "estimate") {
    # annual deviations estimated (sum-to-zero vector) from styr-n_ages (initial age
    # structure) to the end year; bias adjustment = 1 for every estimated deviation
    txt <- c(txt,
      "1 #do_recdev (1 = deviation vector that sums to zero)",
      paste(styr, "# first year of main recr_devs"),
      paste(endyr, "# last year of main recr_devs"),
      "3 #_recdev phase",
      "1 # read 13 advanced options",
      paste(-n_ages, "#_recdev_early_start (deviations of the initial age structure)"),
      "3 #_recdev_early_phase",
      "-4 #_forecast_recruitment phase",
      "1 #_lambda for Fcast_recr_like",
      paste(styr - n_ages - 1, "#_last_yr_nobias_adj_in_MPD"),
      paste(styr - n_ages, "#_first_yr_fullbias_adj_in_MPD"),
      paste(endyr, "#_last_yr_fullbias_adj_in_MPD"),
      paste(endyr + 1, "#_end_yr_for_ramp_in_MPD"),
      "1 #_max_bias_adj_in_MPD",
      "0 #_period of cycles in recruitment",
      "-5 #min rec_dev", "5 #max rec_dev",
      "0 #_read_recdevs")
  } else {
    # deviations copied from the operating model and kept FIXED (negative phase).
    # The OM deviations already include the -0.5*sigma^2 lognormal correction, so the
    # SS3 bias adjustment is switched off (max_bias_adj = 0).
    txt <- c(txt,
      "2 #do_recdev (2 = deviations, not forced to sum to zero)",
      paste(styr, "# first year of main recr_devs"),
      paste(endyr, "# last year of main recr_devs"),
      "-3 #_recdev phase (negative = fixed)",
      "1 # read 13 advanced options",
      paste(-n_ages, "#_recdev_early_start"),
      "-3 #_recdev_early_phase",
      "-4 #_forecast_recruitment phase",
      "1 #_lambda for Fcast_recr_like",
      paste(styr - n_ages - 1, "#_last_yr_nobias_adj_in_MPD"),
      paste(styr - n_ages, "#_first_yr_fullbias_adj_in_MPD"),
      paste(endyr, "#_last_yr_fullbias_adj_in_MPD"),
      paste(endyr + 1, "#_end_yr_for_ramp_in_MPD"),
      "0 #_max_bias_adj_in_MPD (0 = no bias adjustment)",
      "0 #_period of cycles in recruitment",
      "-5 #min rec_dev", "5 #max rec_dev",
      paste(nrow(recdev_df), "#_read_recdevs"),
      paste(recdev_df$year, round(recdev_df$dev, 6)))
  }
  txt <- c(txt,
    "#Fishing Mortality info",
    "0.1 # F ballpark", "-1999 # F ballpark year (negative = disabled)",
    "3 # F_Method (3 = hybrid)", "4 # max F", "4 # N iterations for tuning F",
    "#_initial_F_parms: none (the stock starts unfished, as in the operating model)",
    "#_Q_setup: fleet link link_info extra_se biasadj float",
    "2 1 0 0 0 1",
    "-9999 0 0 0 0 0",
    "#_Q_parms (float = analytical solution, so the parameter is not estimated)",
    pl(-25, 25, 0, -1, "LnQ_base_Index(2)"),
    "#_size_selex_patterns: none (selectivity is defined by age, see below)",
    "0 0 0 0 # Fishery",
    "0 0 0 0 # Index",
    "#_age_selex_patterns: Pattern Discard Male Special",
    paste("17 0 0", n_ages, "# Fishery: non-parametric selectivity at age (one parameter per age)"),
    "15 0 0 1 # Index: mirrors fleet 1 (vulnerable biomass index, as Data@VInd in the OM)",
    "#_AgeSelex parameters (Fishery), pattern 17:",
    "# each parameter is the change in ln(selectivity) from the previous age; SS3 rescales the",
    "# curve so that its maximum is 1. Age 0 is the reference (fixed). Ages 1 to sel_free_ages",
    "# are estimated (ascending limb); older ages (selectivity > 0.98, nearly flat top) are",
    "# fixed at the operating-model values.",
    sel_lines,
    "0 # Use_2D_AR1_selectivity",
    "0 # TG_custom",
    "-9999 1 0 # variance adjustments: none (terminator line)",
    "4 #_maxlambdaphase",
    "1 #_sd_offset",
    "-9999 1 1 1 1 # lambda changes: none (terminator line)",
    "0 # more_stddev_reporting",
    "999")
  writeLines(txt, file.path(dir_out, "controlfile.ctl"))
}


#-------------------------------------------------------------------------------------
# write_ss_wtatage(): wtatage.ss = empirical weight at age, copied from the OM.
# Why: in SS3 the weight of the catch is computed from the length in the middle of
# the year, whereas the operating model uses the weight at age of the start of the
# year for catch, biomass and spawning biomass. With the same catch in tonnes, SS3
# would then remove fewer (heavier) fish and the stock would look less depleted.
# Giving SS3 the OM weights removes this structural difference.
#   wt_age  : matrix ages (rows, 0..maxage) x years (columns) with OM weights
#   mat_age : vector of maturity at age (0..maxage)
# Rows written for each year: fleet -2 = fecundity (weight x maturity, i.e. the
# spawning biomass definition of the OM), -1 = mid-year population weight,
# 0 = start-of-year population weight, 1 = fishery catch weight, 2 = index weight.
#-------------------------------------------------------------------------------------
write_ss_wtatage <- function(dir_out, years, wt_age, mat_age) {
  n_ages <- nrow(wt_age) - 1
  fmt <- function(v) paste(format(round(v, 6), scientific = FALSE, trim = TRUE), collapse = " ")
  txt <- c("#C weight at age written by Simulation_Framework_Reconstructed_Data.R",
           paste(n_ages, "# maxage"),
           "#Yr Seas Sex Bio_Pattern BirthSeas Fleet ages 0..maxage")
  for (i in seq_along(years)) {
    w <- wt_age[, i]
    txt <- c(txt,
             paste(years[i], 1, 1, 1, 1, -2, fmt(w * mat_age)),
             paste(years[i], 1, 1, 1, 1, -1, fmt(w)),
             paste(years[i], 1, 1, 1, 1,  0, fmt(w)),
             paste(years[i], 1, 1, 1, 1,  1, fmt(w)),
             paste(years[i], 1, 1, 1, 1,  2, fmt(w)))
  }
  # the first year is also used for the unfished equilibrium (year -styr fills
  # backwards is not needed: SS3 uses styr values for the virgin calculations)
  txt <- c(txt, paste(-9999, 1, 1, 1, 1, 0, fmt(wt_age[, 1])))
  writeLines(txt, file.path(dir_out, "wtatage.ss"))
}

#-------------------------------------------------------------------------------------
# run_ss_exe(): runs the executable inside dir_out.
#   estimate = FALSE runs SS3 without estimation (-maxfn 0 -phase 50 -nohess): the
#   model is only projected with the parameter values given in the control file.
#-------------------------------------------------------------------------------------
run_ss_exe <- function(dir_out, exe, estimate = TRUE, hessian = TRUE) {
  exe <- normalizePath(exe)   # evaluate the path BEFORE changing the working directory
  args <- character(0)
  if (!estimate) args <- c("-maxfn", "0", "-nohess")   # no iterations: parameters stay at their INIT values
  if (estimate && !hessian) args <- c(args, "-nohess")
  old <- setwd(dir_out); on.exit(setwd(old))
  system2(exe, args = args, stdout = "ss_console.txt", stderr = "ss_console.txt")
  file.exists("Report.sso")
}
