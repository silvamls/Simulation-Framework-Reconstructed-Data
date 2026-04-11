#####################################################################################
# How reliable are reconstructed data in stock assessments?                         #  
# To what extent reconstructed catch and length-composition data can                #
# substitute for observed data in stock assessments.                                #
#                                                                                   #
# The framework follows a simulation-testing approach:                              #
# A "true" fish population is simulated based on life-history parameters            #
#                                                                                   #
# From the simulated population, the following datasets are generated:              #
#      - True catches                                                               #
#      - True length compositions                                                   #
# Observation and process errors and Data gaps are artificially introduced          #
# to mimic data-limited fisheries and generate the observed data                    #
#                                                                                   #
# Catch and length reconstructions to compare with the true population              #
#   - ARIMA / ARIMAX                                                                #
#   - GAM                                                                           #
#   - Feedforward neural networks                                                   #
#   - LSTM networks                                                                 #
#                                                                                   #
# Assessments carried out with Stock Synthesis (SS3)                                #     
#                                                                                   #
#Comparison of data with error(SS3) vs. data with error+ gap+ reconstruction in SS3 #
# Impact of data loss + reconstruction: "If I lose data and reconstruct, how much   # 
#worse does the assessment get?"                                                    # 
#                                                                                   #
#Comparison of ssb with error(SS3) against MSE ssb (true): "Can SS3 retrieve the    #
# true SSB from MSE (all processes) even though the observed data contains errors?  #
# Author: Matheus L. S. Silva                                                       #
# Following Silva et al., 2024, França et al., 2026, Silva et al., 2023 methodology #
# Date: 01-04-2026                                                                  #
#####################################################################################

#@.. Set workspace
rm(list=ls())
setwd("C:/Matheus/Universidade/Doutorado/Simulation Framework Reconstructed Data")
dir=getwd()

#@.. packages list
#install.packages("SAMtool")
library(SAMtool)
#install.packages("remotes")
library(remotes)
#remotes::install_github("Blue-Matter/MSEextra")
library(MSEextra)
#install.packages("MSEtool")
library(MSEtool)
#install.packages("dplyr")
library(dplyr)
#install.packages("tidyr")
library(tidyr)
#install.packages("ggplot2")
library(ggplot2)
#---------------------------------------- Machine Learning packages --------------------------------------------------#
#Python must be installed. version:3.11 is compatible with tensorflow: https://www.python.org/downloads/release/python-3119/
#Click in "Windows installer (64-bit)" and select "add Python 3.11 to PATH" to be used in any terminal
#Now install Keras ...
#install.packages("keras") 
#library(keras)
#install_keras(method = "virtualenv", python_version = "3.11") #now you can install KERAS API in R
#testing 
library(keras)
to_categorical(0:3)
#tensorflow (neural networks back-end)
library(tensorflow)
#---------------------------------------------------------------------------------------------------------------------#
#install.packages("mgcv")
library(mgcv)
#install.packages("forecast")
library(forecast)
#install.packages("parallel")
library(parallel)
#install.packages("remotes")
#remotes::install_github("r4ss/r4ss")
library(r4ss) #run Stock Synthesis model in R enviroment


#---------------------------------------------------------------------------------------------------------
# First simulate the True population and the observed data through MSE tool
# Simulating King mackerel example, all life history used is used in Silva et al., 2026
# Life history compiled for Southwest Atlantic King mackerel (Silva et al., 2026 and Freire et al., 2021)
# From MSE two main scenarios will be extracted (low error, bias in observation and processes)
# and (high error, bias in observation and processes); 
# "Are the methods robust to high amount of deviation from the true population?"
#---------------------------------------------------------------------------------------------------------
lh<- data.frame(codsp="KGM",linf=137,k=0.15,t0=0.14,m=0.32,lm50=70,tmax=15,h=0.68,
                a=1e-05,b=2.95,sl50=70)
nsim=100 #number of simulations
#-------------------------------------------------------------------------------------------
# LOW-ERROR SCENARIO
# Optimistic data-quality
# recruitment variability, fishing dynamics, and observation processes with low uncertainty. 
# Life-history parameters were assumed to be well known (fixed)
# Recruitment variability (Perr = 0.01–0.02) with moderate autocorrelation (AC = 0.5)
# Produce moderate depletion levels (D = 0.25–0.45). 
# Small Annual variability in fishing effort, catchability and Technological creep 
# Low observation cv was assumed relative to Reported catches, abundance indices, monitoring
# Length and age composition with high sample sizes and effective sample sizes 
{om <- new("OM")

#First biological parameters
om@nsim=nsim #number of simulations
om@Name = lh$codsp #stock name
om@Common_Name = "King Mackerel" #common name
om@Species = "Scomberomorus cavalla" #specie
om@maxage = lh$tmax #estimated tmax
om@R0 = 10000 #Initial recruitment at virgin biomass
om@M = c(lh$m,lh$m) #natural mortality
om@Msd= c(0.01,0.02) #natural mortality sd
om@h = c(lh$h,lh$h) #Steepness stock recruitment
om@SRrel = 1 #Beverton-Holt stock recruitment relationship
om@Perr = c(0.01,0.02) #recruitment environmental variability 
om@AC = c(0.5,0.5) #recruitment autocorrelation
om@Linf = c(lh$linf,lh$linf) #asymptotic length (VBGF)
om@Linfsd = c(0.01,0.02) #asymptotic length (VBGF) Sd
om@K = c(lh$k,lh$k) #growth constant (VBGF)
om@Ksd = c(0.01,0.02) #growth constant (VBGF) sd
om@t0 = c(lh$t0,lh$t0)  #Theoretical age at which length = 0
om@LenCV = c(0.05,0.06) #Coefficient of variation in length within age
om@L50 = c(lh$lm50,lh$lm50) # Length at 50% maturity
om@L50_95 = c(10,10) #L50 - L95 distance
om@D = c(0.25,0.45) #Last Year depletion(Model will find F trajectories matching this Depletion(SSB/SSB0)
om@Size_area_1 = c(0.5, 0.5) #The size of area 1 relative to area 2
om@Frac_area_1 = c(0.5, 0.5) #The fraction of the unfished biomass in area 1
om@Prob_staying = c(0.5, 0.5) #The probability of individuals in area 1 remaining in area 1
om@a = lh$a #Weight-length relationship (a)
om@b = lh$b #Weight-length relationship (b)
om@Fdisc = c(0.0,0.0) #Discard mortality 
om@Source = "Silva et a., 2026 - Small tunas stock assessment"
om@proyears =10 #projected years -projections for Management procedures
om@maxF= 10 #max Fishing mortality allowed

#Fleet object (F is not provided, limits are used to find viable F trajectories matching the Depletion)
om@nyears = 76 #Temporal horizon
om@CurrentYr = 76 #initial year of management procedures
om@EffYears = c(0,0.25,0.5,0.7,0.85,1) #Effort divided into fractions of the historical period
om@EffLower = c(0.1,0.6,1.2,1.7,0.7,0.6) #Lower limit of relative historical effort
om@EffUpper = c(0.2,0.7,1.3,1.8,0.8,0.7)  #Upper limit of relative historical effort
om@Esd = c(0.01,0.02) #Annual effort variability
om@qinc = c(1,1.2) #effort creep technological 
om@qcv = c(0.01,0.02) #Coefficient of variation of catchability
om@L5 = c(30,30) #Length where 5% of fish are vulnerable 
om@LFS = c(lh$sl50,lh$sl50) #Length where 100% is selected by fishing gear
om@Vmaxlen = c(1,1) #Proportion of fish selected by the gear at the asymptotic length 
om@isRel= FALSE #Lengths relatives to Linf
om@LR5 = om@L5 #Length where 5% are retained 
om@LFR = om@LFS #Length Fully retained **all selected and retained
om@Rmaxlen = c(1,1) # Max retained length 
om@DR = c(0.0,0.0) #Mortality discard rate **no discards
om@Spat_targ = c(1,1) #Preferences by spatial areas
om@MPA = FALSE #If there are marine protected areas

# Observation errors (Observation Model)
om@Cobs = c(0.01,0.02) #Coefficient of variation in catches
om@Cbiascv = 0.01 #bias of reported catches
om@CAA_nsamp = c(200,200) #Number of sampled fishes for catch-at-age
om@CAA_ESS   = c(100,100) #Effective sample size
om@CAL_nsamp = c(200,200) #sample size of Catch-at-length
om@CAL_ESS   = c(100,100) #effective sample size of length distribution
om@Iobs = c(0.01,0.02) #abundance index error
om@Btobs = c(0.01,0.02) #Total biomass estimation error
om@Btbiascv = 0.01 #Observed biomass bias
om@beta = 1 # Relationship between index and biomass
om@LenMbiascv = 0.01 #Error in estimated mortality from length data
om@Mbiascv = 0.01 #error in natural mortality estimate
om@Kbiascv = 0.01 #error in growth constant K
om@t0biascv = 0.01 #error in t0 parameter
om@Linfbiascv = 0.01 #error in Linf parameter
om@LFCbiascv = 0.01 #error in SL50
om@LFSbiascv = 0.01 #error in Full selected length
om@FMSY_Mbiascv = 0.01 #error in FMSY/M estimate
om@BMSY_B0biascv = 0.01 #Error in BMSY/B0 estimate
om@Irefbiascv = 0.01 #Error in reference index
om@Brefbiascv = 0.01 #error in reference biomass
om@Crefbiascv = 0.01 #Error in reference catch
om@Dbiascv = 0.01 #Bias in depletion estimate
om@Dobs = c(0.01,0.01) #Error in observed depletion
om@hbiascv =0.01 #error in steepness
om@Recbiascv = 0.01 #error in recruitment estimate
om@sigmaRbiascv = 0.01 #Error in recruitment variability
om@Eobs = c(0.01,0.03) #error in observed effort
om@Ebiascv = 0.01 #Error in reported effort

# Implementation (management procedures)
om@TACFrac = c(1,1) #recommending 100% of what is captured 
om@TACSD = c(0.1,0.1) #sd in TAC implementation (TAC+-error)
om@TAEFrac = c(1,1) #Applied effort is the recommended 
om@TAESD = c(0.1,0.1) #Sd in effort application
om@SizeLimFrac = c(1,1) #Fraction of applied size limit 
om@SizeLimSD = c(0.1,0.1) #error in limit size rule


#Simulating... 
sim_lerror<- MSEtool::Simulate(om)
}
#------------------------------------------------------------------------------------------

#-------------------------------------------------------------------------------------------
# HIGH-ERROR SCENARIO
# Considering worst data-quality
# recruitment variability, fishing dynamics, and observation processes with higher uncertainty 
# Life-history parameters were assumed to be fixed again 
# Higher  Recruitment variability (Perr = 0.1–0.2) with lower autocorrelation (AC = 0.1)
# Produce moderate depletion levels (D = 0.25–0.45) (kept the same) 
# Higher Annual variability in fishing effort, catchability and Technological creep 
# Higher observation cv was assumed relative to Reported catches, abundance indices, monitoring
# Length and age composition with lower sample sizes and effective sample sizes 

#life history
{om@Perr = c(0.1,0.15) #recruitment environmental variability 
om@LenCV = c(0.1,0.15) #Coefficient of variation in length within age
om@Esd = c(0.1,0.15) #Annual effort variability
om@qcv = c(0.1,0.15) #Coefficient of variation of captureability
# Observation errors (Observation Model)
om@Cobs = c(0.1,0.15) #Coefficient of variation in catches
om@Cbiascv = 0.1 #bias of reported catches
om@CAA_nsamp = c(200,200) #Number of sampled fishes for catch-at-age
om@CAA_ESS   = c(100,100) #Effective sample size
om@CAL_nsamp = c(200,200) #sample size of Catch-at-length
om@CAL_ESS   = c(100,100) #effective sample size of length distribution
om@Iobs = c(0.08,0.12) #abundance index error
om@Btobs = c(0.08,0.1) #Total biomass estimation error
om@Btbiascv = 0.01 #Observed biomass bias
om@beta = 1 # Relationship between index and biomass
om@LenMbiascv = 0.01 #Error in estimated mortality from length data
om@Mbiascv = 0.01 #error in natural mortality estimate
om@Kbiascv = 0.01 #error in growth constant K
om@t0biascv = 0.01 #error in t0 parameter
om@Linfbiascv = 0.01 #error in Linf parameter
om@LFCbiascv = 0.01 #error in SL50
om@LFSbiascv = 0.01 #error in Full selected length
om@FMSY_Mbiascv = 0.01 #error in FMSY/M estimate
om@BMSY_B0biascv = 0.01 #Error in BMSY/B0 estimate
om@Irefbiascv = 0.01 #Error in reference index
om@Brefbiascv = 0.01 #error in reference biomass
om@Crefbiascv = 0.01 #Error in reference catch
om@Dbiascv = 0.01 #Bias in depletion estimate
om@Dobs = c(0.01,0.01) #Error in observed depletion
om@hbiascv =0.01 #error in steepness
om@Recbiascv = 0.01 #error in recruitment estimate
om@sigmaRbiascv = 0.01 #Error in recruitment variability
om@Eobs = c(0.01,0.01) #error in observed effort
om@Ebiascv = 0.1 #Error in reported effort

#Simulating... 
sim_herror<- MSEtool::Simulate(om)
}
#------------------------------------------------------------------------------------------

#-----------------------------------------------------
# taking all relevant information from the simulations
#-----------------------------------------------------

# 1... Catch-at-length Data (all simulations)
#low error scenario
cal_lerror <- expand.grid(
  sim  = 1:sim_lerror@OM@nsim,
  year = 1950:2025,
  mids = sim_lerror@Data@CAL_mids)
cal_lerror$scenario <- "Low error"

cal_lerror$value <- as.vector(sim_lerror@Data@CAL)
cal_lerror$length <- cal_lerror$mids
#high error scenario
cal_herror <- expand.grid(
  sim  = 1:sim_herror@OM@nsim,
  year = 1950:2025,
  mids = sim_herror@Data@CAL_mids)
cal_herror$scenario <- "High error"

cal_herror$value <- as.vector(sim_herror@Data@CAL)
cal_herror$length <- cal_herror$mids

#binding all catch-at-length from the two scenarios
cal_all<- bind_rows(cal_lerror,cal_herror) %>%
        filter(mids> 30 & mids<130)


# 2... Mean length information (all simulations)
#low error scenario
cal <- sim_lerror@Data@CAL
Lmid <- sim_lerror@Data@CAL_mids
n_sim  <- sim_lerror@OM@nsim
n_year <- sim_lerror@OM@nyears

mean_len <- matrix(NA, n_sim, n_year)

for(s in 1:n_sim){
  for(y in 1:n_year){
    
    counts <- cal[s,y,]
    if(sum(counts) > 0){
      mean_len[s,y] <- sum(counts * Lmid) / sum(counts)
    }
  }
}

ml_lerror <- expand.grid(
  sim = 1:n_sim,
  year = 1950:2025)
ml_lerror$scenario <- "Low error"
ml_lerror$mean_length <- as.vector(mean_len)

#high error scenario
cal <- sim_herror@Data@CAL
Lmid <- sim_herror@Data@CAL_mids
n_sim  <- sim_herror@OM@nsim
n_year <- sim_herror@OM@nyears

mean_len <- matrix(NA, n_sim, n_year)

for(s in 1:n_sim){
  for(y in 1:n_year){
    
    counts <- cal[s,y,]
    if(sum(counts) > 0){
      mean_len[s,y] <- sum(counts * Lmid) / sum(counts)
    }
  }
}

ml_herror <- expand.grid(
  sim = 1:n_sim,
  year = 1950:2025)
ml_herror$scenario <- "High error"
ml_herror$mean_length <- as.vector(mean_len)

#binding all mean length from the two scenarios
ml_errors<- bind_rows(ml_lerror,ml_herror) 

# 3... Catch/landings information (all simulations)
#Low error scenario
ct_lerror <- as.data.frame(sim_lerror@Data@Cat)
ct_lerror$sim <- 1:nrow(ct_lerror)

ct_lerror <- ct_lerror %>%
  pivot_longer(
    cols = -sim,
    names_to = "year",
    values_to = "catch"
  ) %>%
  mutate(
    year = as.numeric(gsub("V", "", year)) + 1949,
    scenario = "Low error"
  )
ct_herror <- as.data.frame(sim_herror@Data@Cat)

#High error scenario
ct_herror$sim <- 1:nrow(ct_herror)

ct_herror <- ct_herror %>%
  pivot_longer(
    cols = -sim,
    names_to = "year",
    values_to = "catch"
  ) %>%
  mutate(
    year = as.numeric(gsub("V", "", year)) + 1949,
    scenario = "High error"
  )

ct_errors <- bind_rows(ct_lerror, ct_herror)

#---------------------------------------
#creating scenarios with lack of data
# lack intervals of 5 and 10 years
#---------------------------------------
#1.. small lack of data (3 years of lack at each 10 years) (Mean lengths)
#length data
start_year <- 1950
ml_serror <- ml_errors %>%
  mutate(
    cycle = (year - start_year) %% 13,
    mean_length = ifelse(cycle >= 10, NA, mean_length),
    scenario = paste0(scenario, " + small gap")
  ) %>%
  select(-cycle)

# 2.. bigger lack of data (5 years of lack at each 10 years of data) (mean lengths)
ml_berror <- ml_errors %>%
  mutate(
    cycle = (year - start_year) %% 15,
    mean_length = ifelse(cycle >= 10, NA, mean_length),
    scenario = paste0(scenario, " + big gap")
  ) %>%
  select(-cycle)

#binding all length scenarios
ml_all <- bind_rows(ml_errors, ml_serror, ml_berror)

#catch data..
# 1.. small lack of data (3 years of lack at each 10 years)
ct_serror <- ct_errors %>%
  mutate(
    cycle = (year - start_year) %% 13,
    catch = ifelse(cycle >= 10, NA, catch),
    scenario = paste0(scenario, " + small gap")
  ) %>%
  select(-cycle)

# 2.. bigger lack of data (5 years of lack at each 10 years of data)
ct_berror <- ct_errors %>%
  mutate(
    cycle = (year - start_year) %% 15,
    catch = ifelse(cycle >= 10, NA, catch),
    scenario = paste0(scenario, " + big gap")
  ) %>%
  select(-cycle)

#binding all catch scenarios
ct_all <- bind_rows(ct_errors, ct_serror, ct_berror)

#-----------------------------------------------------------------------
#taking the relative Spawning biomass (SSB/SSB0) 
# Biomass trajectories for the TRUE population and for de observed data
#-----------------------------------------------------------------------

#1.. low error scenario
ssb_array <- sim_lerror@TSdata[["SBiomass"]]
ssb_lerror <- expand.grid(
  sim = 1:dim(ssb_array)[1],
  year = 1950:2025,
  area = 1:dim(ssb_array)[3]
)

ssb_lerror$ssb <- as.vector(ssb_array)

# calculate relative ssb= SSB/SSB0
ssb_lerror <- ssb_lerror %>%
  group_by(sim) %>%
  mutate(ssb_rel = ssb / ssb[year == 1950]) %>%
  ungroup()

ssb_lerror$scenario <- "Low error"


#2.. high error scenario
ssb_array <- sim_herror@TSdata[["SBiomass"]]
ssb_herror <- expand.grid(
  sim = 1:dim(ssb_array)[1],
  year = 1950:2025,
  area = 1:dim(ssb_array)[3]
)
ssb_herror$ssb <- as.vector(ssb_array)

# calculate relative ssb= SSB/SSB0
ssb_herror <- ssb_herror %>%
  group_by(sim) %>%
  mutate(ssb_rel = ssb / ssb[year == 1950]) %>%
  ungroup()

ssb_herror$scenario <- "High error"

ssb_all<- bind_rows(ssb_lerror,ssb_herror)
#--------------------------------------------


#plotting all scenarios... mean length
p1<-ggplot(ml_all,
       aes(year, mean_length, group = sim)) +
  geom_line(alpha = 0.1) +
  facet_wrap(~scenario) +
  scale_x_continuous(breaks=seq(1950,2025,15))+
    labs(
    x = "Year",
    y = "Mean length (cm)"
  ) +
  theme_classic(base_size = 14) +
  theme(strip.background = element_blank(),
        plot.margin = unit(c(0.05, 0.5, 0.05, 0.05), "cm"),
        axis.text.x = element_text(angle = 0,margin = margin(t = 2)))
p1

ggsave("scenarios_length_simulated.png", plot = p1, units = "cm", width = 30, height = 18, dpi = 350)

#plotting all scenarios...catch
p2<-ggplot(ct_all,
           aes(year, catch, group = sim)) +
  geom_line(alpha = 0.1) +
  facet_wrap(~scenario) +
  scale_x_continuous(breaks=seq(1950,2025,15))+
  labs(
    x = "Year",
    y = "Catch (t)"
  ) +
  theme_classic(base_size = 14) +
  theme(strip.background = element_blank(),
        plot.margin = unit(c(0.05, 0.5, 0.05, 0.05), "cm"),
        axis.text.x = element_text(angle = 0,margin = margin(t = 2)))
p2

ggsave("scenarios_catch_simulated.png", plot = p2, units = "cm", width = 30, height = 18, dpi = 350)

#plotting all scenarios...SSB
p3<-ggplot(ssb_all,
           aes(year, ssb_rel, group = sim)) +
  geom_line(alpha = 0.1) +
  facet_wrap(~scenario) +
  scale_x_continuous(breaks=seq(1950,2025,15))+
  labs(
    x = "Year",
    y = "SSB/SSB0"
  ) +
  theme_classic(base_size = 14) +
  theme(strip.background = element_blank(),
        plot.margin = unit(c(0.05, 0.5, 0.05, 0.05), "cm"),
        axis.text.x = element_text(angle = 0,margin = margin(t = 2)))
p3

ggsave("scenarios_ssb_simulated.png", plot = p3, units = "cm", width = 30, height = 18, dpi = 350)


#--------------------------------------------
#saving final ct_all (observed catch)
# and ml_all (mean length observed)
# catch-at-length data (cal_all)
# spawning biomass (ssb_all) data as csv files
#--------------------------------------------
write.csv(ct_all, file = "ct_all.csv", row.names = FALSE)
write.csv(ml_all, file = "ml_all.csv", row.names = FALSE)
write.csv(cal_all, file = "cal_all.csv", row.names = FALSE)
write.csv(ssb_all, file = "ssb_all.csv", row.names = FALSE)



#------------------------------------- Reconstruction phase -------------------------------------------------# 
#       Catch and length reconstructions (NN, GAM, ARIMAX)- Catch and lengths)                               #       
#          Time series Cross Validating out-of-sample to avoid data leakage                                  #       
#The best method is able to reconstruct the truth, even if it doesn't perfectly reproduce the observed data  #
#    Can reconstruction methods recover the true state of the stock despite imperfect data?                  #
#------------------------------------------------------------------------------------------------------------#

{#scenarios
#read csv files if necessary (simulated catches and lengths)
  # ct_all
  if (!exists("ct_all")) {
    if (file.exists("ct_all.csv")) {
      ct_all <- read.csv("ct_all.csv", sep = ",", dec = ".")
    } else {
      stop("ct_all does not exist either as an object or as a CSV")
    }
  }
  # ml_all
  if (!exists("ml_all")) {
    if (file.exists("ml_all.csv")) {
      ml_all <- read.csv("ml_all.csv", sep = ",", dec = ".")
    } else {
      stop("ml_all does not exist either as an object or as a CSV")
    }
  }
  
#defining scenarios
scenarios<-unique(ct_all$scenario)[grepl("gap",unique(ct_all$scenario) )]

nsim <- sim_lerror@OM@nsim  #all scenarios have the same nsim number
# the only thing which is paralellized is the scen_grid (independent SS models)
scen_grid <- expand.grid(
  codsp = "KGM",
  init_yr = 1950,
  end_yr = 2025,
  sim = 1:nsim,
  scenario = scenarios)


#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@- Main run_rec function --#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@
run_rec <- function(scen){
  library(dplyr)
  library(forecast)
  library(mgcv)
  library(keras)
  library(parallel)
  
  #----------------------------------
  # 1. Identify the current scenario 
  #----------------------------------
  sim_it   <- scen$sim
  scenario_it <- scen$scenario
  scenario_nogap <- trimws(sub("\\+.*","", scenario_it))
  
  #-----------------------------
  # 2. full and data with gaps
  #-----------------------------
  catch_full <- ct_all %>%
    dplyr::filter(sim==sim_it, scenario==scenario_nogap) %>%
    arrange(year)
  catch_gap <- ct_all %>%
    dplyr::filter(sim==sim_it, scenario==scenario_it) %>%
    arrange(year)
  
  length_full <- ml_all %>%
    dplyr::filter(sim==sim_it, scenario==scenario_nogap) %>%
    arrange(year)
  length_gap <- ml_all %>%
    dplyr::filter(sim==sim_it, scenario==scenario_it) %>%
    arrange(year)
  
  #--------------------------------------------------
  # 3. Create folds for time series cross validation 
  #--------------------------------------------------
  make_folds <- function(y_gap, y_full) {
    n <- length(y_gap)
    y_current <- y_gap  #keep updating
    
    folds <- list()
    i <- 1
    pos <- 1
    
    while (pos <= n) {
      if (is.na(y_current[pos])) {
        # begining of gap
        start_gap <- pos
        # end of gap
        while (pos <= n && is.na(y_current[pos])) {
          pos <- pos + 1
        }
        end_gap <- pos - 1
        # train= everything until the gap
        train_idx <- which(!is.na(y_current) & seq_len(n) < start_gap)
        # test= current gap
        test_idx <- start_gap:end_gap
        
        if (length(train_idx) > 0) {
          folds[[i]] <- list(
            train = train_idx,
            test  = test_idx
          )
        # revels the gap using the truth
        y_current[test_idx] <- y_full[test_idx]
       i <- i + 1
      }
     } else {
     pos <- pos + 1
    }
  }
  return(folds)
}
  #-----------------------------
  # 4. Metrics
  #-----------------------------
  metrics_fun <- function(y, yhat, y_train){
    mae  <- mean(abs(y - yhat), na.rm=TRUE)
    rmse <- sqrt(mean((y - yhat)^2, na.rm=TRUE))
    mase <- mae / mean(abs(diff(y_train)), na.rm=TRUE)
    c(mae=mae, rmse=rmse, mase=mase)
  }
  
  #--------------------------------
  # 5. Variable loop (catch/length)
  #--------------------------------
  process_var <- function(df_gap, df_full, varname){
    
    y_gap  <- df_gap[[varname]]
    y_full <- df_full[[varname]]
    x      <- df_gap$year
    
    folds <- make_folds(y_gap,y_full)
    res_list <- list()
    
    for(f in seq_along(folds)){
      
      tr <- folds[[f]]$train
      te <- folds[[f]]$test
      
      #-----------------
      # Scaling 
      #-----------------
      mu  <- mean(y_full[tr], na.rm=TRUE)
      sdv <- sd(y_full[tr], na.rm=TRUE)
      
      # avoid zeros
      if(sdv == 0) sdv <- 1
      #scaling train and test
      y_tr  <- (y_full[tr] - mu) / sdv
      y_te  <- (y_full[te] - mu) / sdv
      y_all <- (y_full     - mu) / sdv
      # scaling in time (keep the same center/scale)
      x_tr <- scale(x[tr])
      x_all <- scale(x,
                     center = attr(x_tr, "scaled:center"),
                     scale  = attr(x_tr, "scaled:scale"))
      
      #-----------------
      # ARIMA
      #-----------------
      fit_ar <- auto.arima(y_tr)
      fc_ar <- forecast(fit_ar, h=length(te), level=95)
      ord <- arimaorder(fit_ar) #p,d,q parameters
      p_ar <- ord["p"]
      d_ar <- ord["d"]
      q_ar <- ord["q"]
      #out-of-sample predictions and intervals
      pred_ar <- as.numeric(fc_ar$mean)
      lw_ar   <- as.numeric(fc_ar$lower[,1])
      up_ar   <- as.numeric(fc_ar$upper[,1])
      #metric out-of-sample
      m_ar <- metrics_fun(y_te, pred_ar, y_tr)
      
      #storing results
      yhat_all_ar <- rep(NA, length(y_gap))
      lw_all_ar   <- rep(NA, length(y_gap))
      up_all_ar   <- rep(NA, length(y_gap))
      # test results (gap)
      yhat_all_ar[te] <- pred_ar
      lw_all_ar[te]   <- lw_ar
      up_all_ar[te]   <- up_ar
      
      #Storing training fit and intervals
      res_sd <- sd(residuals(fit_ar), na.rm = TRUE)
      z <- qnorm(0.975)
      
      fit_vals <- as.numeric(fitted(fit_ar))
      yhat_all_ar[tr][seq_along(fit_vals)] <- fit_vals
      lw_all_ar[tr][seq_along(fit_vals)] <- fit_vals - z * res_sd
      up_all_ar[tr][seq_along(fit_vals)] <- fit_vals + z * res_sd
      
      #cleaning memory
      rm(fit_ar)
      
      #store results for the current simulation and fold
      res_list[[length(res_list)+1]] <- data.frame(
        model="ARIMA",
        var=varname,
        sim=sim_it,
        scenario=scenario_it,
        fold=f,
        year=x,
        p = p_ar,
        d = d_ar,
        q = q_ar,
        sp = NA,
        edf = NA,
        pred=yhat_all_ar*sdv + mu,
        lw=lw_all_ar*sdv + mu,
        up=up_all_ar*sdv + mu,
        mae=m_ar["mae"],
        rmse=m_ar["rmse"],
        mase=m_ar["mase"]
      )
      
      #--------------------------------
      # GAM- Generalized Linear Models
      #--------------------------------
      #Giving flexibility (k) but not overfitting (fitting sp by REML)
      #Gaussian+identity (values are negative and continuous -scaled)
      k_use <- max(5, min(7, length(unique(x_tr)) - 1))
      gam_fit <- gam(y_tr ~ s(x_tr, k = k_use), method="REML")
      #edf and smoothing parameter
      sp_gam  <- gam_fit$sp
      edf_gam <- sum(gam_fit$edf)
      z <- qnorm(0.975)
      
      #out-of-sample predictions and intervals
      x_te <- x_all[te]
      pred_te <- predict(
        gam_fit,
        newdata = data.frame(x_tr = x_te),se.fit = TRUE)
      #intervals
      fit_te <- as.numeric(pred_te$fit)
      se_te  <- as.numeric(pred_te$se.fit)
      lw_te <- fit_te - z * se_te
      up_te <- fit_te + z * se_te
      #metrics
      m_gam <- metrics_fun(y_te,fit_te,y_tr)
      
      #Storing training fit (in-sample) and intervals
      pred_tr <- predict(
        gam_fit,
        newdata = data.frame(x_tr = x_tr),se.fit = TRUE)
      fit_tr <- as.numeric(pred_tr$fit)
      se_tr  <- as.numeric(pred_tr$se.fit)
      lw_tr <- fit_tr - z * se_tr
      up_tr <- fit_tr + z * se_tr
      
      #cleaning memory 
      rm(gam_fit)
      
      #binding results
      yhat_all_gam <- rep(NA, length(y_gap))
      lw_all_gam   <- rep(NA, length(y_gap))
      up_all_gam   <- rep(NA, length(y_gap))
      # train
      yhat_all_gam[tr] <- fit_tr
      lw_all_gam[tr]   <- lw_tr
      up_all_gam[tr]   <- up_tr
      #test
      yhat_all_gam[te] <- fit_te
      lw_all_gam[te]   <- lw_te
      up_all_gam[te]   <- up_te
      
      #store results for the current simulation and fold
      res_list[[length(res_list)+1]] <- data.frame(
        model="GAM",
        var=varname,
        sim=sim_it,
        scenario=scenario_it,
        fold=f,
        year=x,
        p = NA,
        d = NA,
        q = NA,
        sp = sp_gam,
        edf = edf_gam,
        pred = yhat_all_gam * sdv + mu,
        lw   = lw_all_gam * sdv + mu,
        up   = up_all_gam * sdv + mu,
        mae  = m_gam["mae"],
        rmse = m_gam["rmse"],
        mase = m_gam["mase"]
      )
      
      #-----------------------------
      # Neural Network (MC dropout)
      #-----------------------------
      x_tr_nn <- matrix(x_tr, ncol=1)
      x_te_nn <- matrix(x_all[te], ncol=1)
      
      # hyperparameters
      units_nn   <- 50
      drop_nn    <- 0.2
      epochs_nn  <- 150
      batch_nn   <- 16
      layers_nn  <- 2
      #defining the neural network model
      model_nn <- keras_model_sequential() %>%
        layer_dense(units_nn, activation="relu", input_shape=1) %>%
        layer_dropout(drop_nn) %>%
        layer_dense(units_nn, activation="relu") %>%
        layer_dropout(drop_nn) %>%
        layer_dense(1)
      model_nn %>% compile(loss="mse", optimizer="adam")
      #fit
      model_nn %>% fit(
        x_tr_nn, y_tr,
        epochs=epochs_nn,
        batch_size=batch_nn,
        verbose=0 )
      
      # MC dropout in training set (taking mean and sd)
      if(length(tr) < 2){ #avoiding problems for training sets <2 
        pred_tr_mean <- rep(mean(y_tr), length(tr))
        pred_tr_sd   <- rep(0, length(tr))
      } else {
        preds_tr_mc <- replicate(30, as.numeric(model_nn(x_tr_nn, training = TRUE)))
        preds_tr_mc <- as.matrix(preds_tr_mc)
        pred_tr_mean <- rowMeans(preds_tr_mc)
        pred_tr_sd   <- apply(preds_tr_mc, 1, sd)
      }
      
      # MC dropout in testing set (taking mean and sd)
      if(length(te) < 2){ #avoiding problems when testing set is == 1
        preds_te_mc <- replicate(30, as.numeric(model_nn(x_te_nn, training= TRUE)))
        preds_te_mc <- as.numeric(preds_te_mc)  # vector
        
        pred_te_mean <- mean(preds_te_mc)
        pred_te_sd   <- sd(preds_te_mc)
        # keep vector format
        pred_te_mean <- rep(pred_te_mean, length(te))
        pred_te_sd   <- rep(pred_te_sd, length(te))
        
      } else {
        preds_te_mc <- replicate(30, as.numeric(model_nn(x_te_nn, training= TRUE)))
        preds_te_mc <- as.matrix(preds_te_mc)
        
        pred_te_mean <- rowMeans(preds_te_mc)
        pred_te_sd   <- apply(preds_te_mc, 1, sd)
      }
      
      #cleaning memory space
      k_clear_session()
      rm(model_nn)
      
      # Intervals
      z <- qnorm(0.975)
      lw_tr <- pred_tr_mean - z * pred_tr_sd
      up_tr <- pred_tr_mean + z * pred_tr_sd
      
      lw_te <- pred_te_mean - z * pred_te_sd
      up_te <- pred_te_mean + z * pred_te_sd
      
      #metrics on test set
      m_nn <- metrics_fun(y_te, pred_te_mean, y_tr)
      
      #binding results
      yhat_all_nn <- rep(NA, length(y_gap))
      lw_all_nn   <- rep(NA, length(y_gap))
      up_all_nn   <- rep(NA, length(y_gap))
      
      # train
      yhat_all_nn[tr] <- pred_tr_mean
      lw_all_nn[tr]   <- lw_tr
      up_all_nn[tr]   <- up_tr
      
      # test (gap)
      yhat_all_nn[te] <- pred_te_mean
      lw_all_nn[te]   <- lw_te
      up_all_nn[te]   <- up_te
      
      #-----------------
      # STORE
      #-----------------
      res_list[[length(res_list)+1]] <- data.frame(
        model="NN",
        var=varname,
        sim=sim_it,
        scenario=scenario_it,
        fold=f,
        year=x,
        p = NA,
        d = NA,
        q = NA,
        sp = NA,
        edf = NA,
        units = units_nn,
        dropout = drop_nn,
        layers = layers_nn,
        batch = batch_nn,
        epochs = epochs_nn,
        pred = yhat_all_nn * sdv + mu,
        lw   = lw_all_nn * sdv + mu,
        up   = up_all_nn * sdv + mu,
        mae  = m_nn["mae"],
        rmse = m_nn["rmse"],
        mase = m_nn["mase"]
      )
      
      k_clear_session()
    }
    
    bind_rows(res_list)
  }
  
  #-----------------------------
  # 6. run for catch and length
  #-----------------------------
  res_catch  <- process_var(catch_gap, catch_full, "catch")
  res_length <- process_var(length_gap, length_full, "mean_length")
  
  bind_rows(res_catch, res_length)
}
#============================================== End of Main run_rec function =======================================================================#
  
  # Parallelizing loop
  # Cluster
  n_cores <- detectCores() 
  cl <- makeCluster(n_cores)
  
  #Exporting necessary objects (Everything outside the main run_rec function must be here)
  clusterExport(cl, c("scen_grid", "run_rec", "ct_all", "ml_all"))
  parallel::clusterEvalQ(cl, {
    library(keras)
    library(dplyr)
    library(mgcv)
    library(forecast)
    library(parallel)
  })
  
  #Lapply parallelized to apply the reconstruction function
  results <- parLapply(cl, seq_len(nrow(scen_grid)), function(i) {
    # Selecting [i] line parameters
    scen <- scen_grid[i, ]
    run_rec(scen)  #Apply the Main reconstruction function
  })
  #End cluster
  parallel::stopCluster(cl)
  
  #Combining results in a data frame
  rec_out<- as.data.frame(do.call(rbind, results)) %>%
    dplyr::mutate(across(where(is.list), ~ unlist(.)))
  
  # The object `rec_out` contains multiple predictions for the same time point (year),
  # generated across different folds of a time-series cross-validation scheme with
  # expanding window (rolling-origin).
  # To ensure a valid reconstruction, we retain only the prediction from the earliest
  # fold in which each year appears (i.e., the minimum fold index). This guarantees that
  # each time point is represented exclusively by its first Out-of-sample prediction.
  rec_series <- rec_out %>%
    filter(!is.na(pred)) %>%
    group_by(model, var, sim, scenario, year) %>%
    summarise(
      pred = pred[which.min(fold)], 
      lw   = lw[which.min(fold)],
      up   = up[which.min(fold)],
      .groups = "drop"
    )
  
  #-----------------------------
  # SUMMARY (fold aggregation)
  #-----------------------------
  rec_metrics <- rec_out %>%
    group_by(model, var, sim, scenario) %>%
    summarise(
      mae  = mean(mae, na.rm=TRUE),
      rmse = mean(rmse, na.rm=TRUE),
      mase = mean(mase, na.rm=TRUE),
      p   = median(p, na.rm=TRUE),
      d   = median(d, na.rm=TRUE),
      q   = median(q, na.rm=TRUE),
      edf = mean(edf, na.rm=TRUE),
      sp  = mean(sp, na.rm=TRUE),
      units= mean(units, na.rm=TRUE),
      dropout= mean(dropout, na.rm=TRUE),
      layers= mean(layers, na.rm=TRUE),
      epochs= mean(epochs, na.rm=TRUE),
      batch= mean(batch, na.rm=TRUE),
      .groups = "drop"
    )
  
  # writing outputs..
  write.csv(rec_series, file = "rec_series.csv", row.names = FALSE)
  write.csv(rec_metrics, file = "rec_metrics.csv", row.names = FALSE)
  #-----------------------------------------------------------------------------
}

#-----------------------------
# LOAD IF NEEDED
#-----------------------------
# ct_all
if (!exists("ct_all")) {
  if (file.exists("ct_all.csv")) {
    ct_all <- read.csv("ct_all.csv", sep = ",", dec = ".")
  } else {
    stop("ct_all does not exist either as an object or as a CSV")
  }
}
# Mean length data
if (!exists("ml_all")) {
  if (file.exists("ml_all.csv")) {
    ml_all <- read.csv("ml_all.csv", sep = ",", dec = ".")
  } else {
    stop("ml_all does not exist, neither as an object nor as a CSV.")
  }
}
# rec_series
if (!exists("rec_series")) {
  if (file.exists("rec_series.csv")) {
    rec_series <- read.csv("rec_series.csv", sep = ",", dec = ".")
  } else {
    stop("rec_series does not exist, neither as an object nor as a CSV.")
  }
}
# rec_metrics
if (!exists("rec_metrics")) {
  if (file.exists("rec_metrics.csv")) {
    rec_metrics <- read.csv("rec_metrics.csv", sep = ",", dec = ".")
  } else {
    stop("rec_metrics does not exist, neither as an object nor as a CSV.")
  }
}

#Result metrics by model, scenario and type of data (catch or lengths)
# calculate medians
medians <- rec_metrics %>%
  filter(grepl("gap", scenario)) %>%
  group_by(scenario, var, model) %>%
  summarise(
    mae_med  = median(mae),
    rmse_med = median(rmse),
    mase_med = median(mase),
    .groups = "drop"
  )

# pull together with original metrics
rec_metrics_scen_var_model <- rec_metrics %>%
  filter(grepl("gap", scenario)) %>%
  left_join(medians, by = c("scenario", "var", "model")) %>%
  #distance from the median 
  mutate(diff = abs(mae - mae_med)) %>%
  #take the closest value to the median
  group_by(scenario, var, model) %>%
  slice_min(diff, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(-sim)

print(rec_metrics_scen_var_model)
write.csv(rec_metrics_scen_var_model, "rec_metrics_scen_var_model.csv", row.names = FALSE)

p5<- ggplot(rec_metrics, aes(x = model, y = mae)) +
  geom_boxplot() +
  facet_wrap(var ~ scenario, scales="free")+
  theme_classic(base_size = 14) +
  theme(strip.background = element_blank(),
        plot.margin = unit(c(0.05, 0.5, 0.05, 0.05), "cm"),
        axis.text.x = element_text(angle = 0,margin = margin(t = 2)))
p5

ggsave("MAE_scenario_var_model.png", plot = p5, units = "cm", width = 30, height = 18, dpi = 350)

#---------------------------------------
#plot predicted catches and mean lengths
#---------------------------------------
#Bind observed catch and mean lengths (catch)
obs_catch <- ct_all %>%
  select(sim, scenario, year, catch) %>%
  rename(obs = catch) %>%
  mutate(var = "catch")
# (mean lengths)
obs_length <- ml_all %>%
  select(sim, scenario, year, mean_length) %>%
  rename(obs = mean_length) %>%
  mutate(var = "mean_length")

obs_all <- bind_rows(obs_catch, obs_length)

plot_data <- rec_series %>%
  left_join(obs_all, by = c("sim", "scenario", "year", "var"))

#ploting reconstructed mean lengths
p4 <- plot_data %>%
  filter(var == "mean_length") %>%
  ggplot(aes(x = year)) +
  # Predictions (one line per sim)
  geom_line(aes(y = pred,
                color = model,
                group = interaction(model, sim)),
            alpha = 0.6,
            linewidth = 0.55) +
  #Observed (one line per sim) 
  geom_line(aes(y = obs,
                group = sim),
            color = "black",
            alpha = 0.5,
            linewidth = 0.55) +
  facet_wrap(~scenario) +
  labs(
    y = "Mean length (cm)",
    x = "Year",
    color = "Model"
  )+ theme_classic(base_size = 14) +
  theme(strip.background = element_blank(),
        plot.margin = unit(c(0.05, 0.5, 0.05, 0.05), "cm"),
        axis.text.x = element_text(angle = 0,margin = margin(t = 2)))
p4

ggsave("predictions_mean_length.png", plot = p4, units = "cm", width = 30, height = 18, dpi = 350)

p5 <- plot_data %>%
  filter(var == "catch" & pred>0) %>%
  ggplot(aes(x = year)) +
  # predictions (one line per sim)
  geom_line(aes(y = pred,
                color = model,
                group = interaction(model, sim)),
            alpha = 0.6,
            linewidth = 0.55) +
  # observed (one line per sim)
  geom_line(aes(y = obs,
                group = sim),
            color = "black",
            alpha = 0.5,
            linewidth = 0.55) +
  facet_wrap(~scenario) +
  labs(
    y = "Catch (t)",
    x = "Year",
    color = "Model"
  )+ theme_classic(base_size = 14) +
  theme(strip.background = element_blank(),
        plot.margin = unit(c(0.05, 0.5, 0.05, 0.05), "cm"),
        axis.text.x = element_text(angle = 0,margin = margin(t = 2)))
p5

ggsave("predictions_catch.png", plot = p5, units = "cm", width = 30, height = 18, dpi = 350)


#----------------------------------------------------------------------------------
# FIT LENGTH DISTRIBUTIONS (MAXIMUM LIKELIHOOD)
#----------------------------------------------------------------------------------
# Objective:
# The true length distribution arises from a mixture of age classes.
# Here, we approximate it using parametric distributions (gamma, lognormal, normal)
# based on observed catch-at-length data, and evaluate which distribution best
# captures the empirical shape using maximum likelihood.
#----------------------------------------------------------------------------------

#-----------------------------
# Load required datasets
#-----------------------------
# catch all data
if (!exists("ct_all")) {
  if (file.exists("ct_all.csv")) {
    ct_all <- read.csv("ct_all.csv", sep = ",", dec = ".")
  } else {
    stop("ct_all does not exist, neither as an object nor as a CSV.")
  }
}

# Mean length data
if (!exists("ml_all")) {
  if (file.exists("ml_all.csv")) {
    ml_all <- read.csv("ml_all.csv", sep = ",", dec = ".")
  } else {
    stop("ml_all does not exist, neither as an object nor as a CSV.")
  }
}
# Catch-at-length data
if (!exists("cal_all")) {
  if (file.exists("cal_all.csv")) {
    cal_all <- read.csv("cal_all.csv", sep = ",", dec = ".")
  } else {
    stop("cal_all does not exist, neither as an object nor as a CSV.")
  }
}
# Reconstructed time series (from ARIMA, GAM, NN)
if (!exists("rec_series")) {
  if (file.exists("rec_series.csv")) {
    rec_series <- read.csv("rec_series.csv", sep = ",", dec = ".")
  } else {
    stop("rec_series does not exist, neither as an object nor as a CSV.")
  }
}

# Reconstruction metrics by scenario, variable and model
if (!exists("rec_metrics_scen_var_model")) {
  if (file.exists("rec_metrics_scen_var_model.csv")) {
    rec_metrics_scen_var_model <- read.csv("rec_metrics_scen_var_model.csv", sep = ",", dec = ".")
  } else {
    stop("rec_metrics_scen_var_model does not exist, neither as an object nor as a CSV.")
  }
}


#--------------------------------------------------------------------------
# Likelihood functions for grouped (binned) data
# The likelihood is computed using probabilities within each length bin:
# P(bin) = F(upper) - F(lower)
# This avoids simulating raw data and matches the structure used in stock assessments
#--------------------------------------------------------------------------
loglik_gamma <- function(par, lower_bin, upper_bin, freq){
  shape <- exp(par[1])
  rate  <- exp(par[2])
  
  p <- pgamma(upper_bin, shape, rate) - pgamma(lower_bin, shape, rate)
  p <- pmax(p, 1e-12)  # numerical stability
  
  -sum(freq * log(p))
}
loglik_lnorm <- function(par, lower_bin, upper_bin, freq){
  meanlog <- par[1]
  sdlog   <- exp(par[2])
  
  p <- plnorm(upper_bin, meanlog, sdlog) - plnorm(lower_bin, meanlog, sdlog)
  p <- pmax(p, 1e-12)
  
  -sum(freq * log(p))
}
loglik_norm <- function(par, lower_bin, upper_bin, freq){
  mean <- par[1]
  sd   <- exp(par[2])
  
  p <- pnorm(upper_bin, mean, sd) - pnorm(lower_bin, mean, sd)
  p <- pmax(p, 1e-12)
  
  -sum(freq * log(p))
}

#--------------------------------------------------------------------------
# Function to fit candidate distributions for each group
# Each group = (simulation, year, scenario)
# The goal is to estimate parameters and compare model fit via AIC/logLik
#--------------------------------------------------------------------------
fit_distributions <- function(df_group){
  
  df_group <- df_group %>% arrange(mids)
  
  mids <- df_group$mids
  freq <- df_group$value
  
  # Remove empty bins (no information)
  keep <- freq > 0
  mids <- mids[keep]
  freq <- freq[keep]
  
  if(length(mids) < 3) return(NULL)
  
  # Define bin boundaries
  width <- median(diff(unique(mids)))
  lower <- mids - width/2
  upper <- mids + width/2
  
  # Empirical mean and SD (used as starting values)
  mu <- sum(mids * freq) / sum(freq)
  sd0 <- sqrt(sum(freq * (mids - mu)^2) / sum(freq))
  
  # Fit distributions via maximum likelihood
  fit_gamma <- optim(log(c(2, 0.1)), loglik_gamma,
                     lower_bin = lower, upper_bin = upper, freq = freq)
  
  fit_lnorm <- optim(c(log(mu), log(0.2)), loglik_lnorm,
                     lower_bin = lower, upper_bin = upper, freq = freq)
  
  fit_norm <- optim(c(mu, log(sd0)), loglik_norm,
                    lower_bin = lower, upper_bin = upper, freq = freq)
  
  # Extract parameters
  shape <- exp(fit_gamma$par[1])
  rate  <- exp(fit_gamma$par[2])
  
  meanlog <- fit_lnorm$par[1]
  sdlog   <- exp(fit_lnorm$par[2])
  
  mean_norm <- fit_norm$par[1]
  sd_norm   <- exp(fit_norm$par[2])
  
  # Log-likelihood
  ll_gamma <- -fit_gamma$value
  ll_lnorm <- -fit_lnorm$value
  ll_norm  <- -fit_norm$value
  
  # AIC (all models have same number of parameters → equivalent to logLik ranking)
  k <- 2
  AIC_gamma <- 2*k + 2*fit_gamma$value
  AIC_lnorm <- 2*k + 2*fit_lnorm$value
  AIC_norm  <- 2*k + 2*fit_norm$value
  
  data.frame(
    dist = c("gamma","lnorm","norm"),
    logLik = c(ll_gamma, ll_lnorm, ll_norm),
    AIC = c(AIC_gamma, AIC_lnorm, AIC_norm),
    par1 = c(shape, meanlog, mean_norm),
    par2 = c(rate, sdlog, sd_norm),
    mean_length = mu
  )
}

# Apply fitting to all groups
dist_fit_all <- cal_all %>%
  group_by(sim, year, scenario) %>%
  group_modify(~ fit_distributions(.x)) %>%
  ungroup() 
  
#--------------------------------------------------------------------------
# Model comparison using ΔAIC
# AIC is not directly comparable across groups (different sample sizes).
# We therefore use ΔAIC within each group:
# ΔAIC = AIC_model - AIC_best
#--------------------------------------------------------------------------
results_delta <- dist_fit_all %>%
  group_by(sim, year, scenario) %>%
  mutate(delta_AIC = AIC - min(AIC)) %>%
  ungroup()

boxplot(delta_AIC ~ dist, data = results_delta) 

p6<- ggplot(results_delta, aes(x =dist, y = delta_AIC)) +
  geom_boxplot() +
  theme_classic(base_size = 14) +
  theme(strip.background = element_blank(),
        plot.margin = unit(c(0.05, 0.5, 0.05, 0.05), "cm"),
        axis.text.x = element_text(angle = 0,margin = margin(t = 2)))
p6

ggsave("fit_distribution.png", plot = p6, units = "cm", width = 30, height = 18, dpi = 350)

#--------------------------------------------------------------------------
# Relationship between mean length and lognormal spread
# The lognormal distribution was selected as the best-performing model.
# We model how sdlog varies with mean length to reconstruct distributions
# from predicted mean lengths.
#--------------------------------------------------------------------------
df_lnorm <- results_delta %>%
  filter(dist == "lnorm")

#plot(log(par2)~mean_length, data=df_lnorm) #not using relationship between mean and sd
#model_sdlog <- lm(log(par2) ~ mean_length, data = df_lnorm)
#abline(model_sdlog,col='blue')

#--------------------------------------------------------------------------
# Reconstruction of length distributions from predicted mean length
# Using reconstructed mean length (μ̂), we derive lognormal parameters:
# μ = exp(meanlog + 0.5 * sdlog^2)
# meanlog = log(μ) - 0.5 * sdlog^2
#--------------------------------------------------------------------------
best_models <- rec_metrics_scen_var_model %>%
  group_by(scenario, var) %>%
  slice_min(mae, n = 1) %>%
  ungroup()

df_rec <- rec_series %>%
  filter(var == "mean_length") %>%
  inner_join(best_models, by = c("scenario", "var", "model"))  

# df_rec$sdlog_hat <- exp(predict(model_sdlog,
#                                 newdata = data.frame(mean_length = df_rec$pred)))

#Assuming a constant sdlog global for all lognormal simulated distributions
sdlog_global <- mean(df_lnorm$par2)
df_rec$sdlog_hat <- sdlog_global
df_rec$meanlog_hat <- log(df_rec$pred) - 0.5 * df_rec$sdlog_hat^2 #estimating he corresponding mean 

# Simulate distributions (lognormal distributios- mean predicted from the reconstruction models and constant sd from the true lengths)
n <- 200 #Nsamp 200 compatible with Nsamp of MSE
df_rec$simulated <- lapply(1:nrow(df_rec), function(i){
  rlnorm(n,
         meanlog = df_rec$meanlog_hat[i],
         sdlog   = df_rec$sdlog_hat[i])
  })

#----------------------------
# Prepare data for plotting
#----------------------------
df_obs <- ml_all %>%
  filter(!scenario %in% c("Low error", "High error")) %>%
  rename(length = mean_length)

df_pred <- df_rec %>%
  filter(var == "mean_length")

library(tidyr)

df_sim <- df_rec %>%
  filter(var == "mean_length") %>%
  mutate(sim_id = row_number()) %>%
  unnest_longer(simulated) %>%
  rename(value = simulated)

#-----------------------------------------------------
# Black lines: observed mean length
# Colored lines: reconstructed mean length (models)
# Grey boxplots: reconstructed length distributions
#-----------------------------------------------------
p7 <- ggplot() +
  geom_boxplot(data = df_sim,
               aes(x = year, y = value, group = year),
               alpha = 0.2,
               col="grey",
               fill = "grey90") +
  geom_line(data = df_pred,
            aes(x = year, y = pred,
                color = model,
                group = interaction(model, sim)),
            alpha = 0.1,
            linewidth = 0.9) +
  geom_line(data = df_obs,
            aes(x = year, y = length, group = sim),
            color = "black",
            alpha = 0.1,
            linewidth = 0.5) +
  ylim(68, 82) +
  facet_wrap(~scenario, scales="free") +
  guides(
    color = guide_legend(
      override.aes = list(
        alpha = 0.7,
        linewidth = 1
      )
    ))+
  labs(
    y = "Length (cm)",
    x = "Year",
    color = "Model") +
  theme_classic(base_size = 14) +
  theme(strip.background = element_blank())
p7

ggsave("simulated_length.png", plot = p7, units = "cm", width = 30, height = 18, dpi = 350)

#--------------------------------------------------------------------
#writing the final simulated lengths only for the best models
write.csv(df_sim, file = "length_sim_bestmodels.csv", row.names = FALSE)
#--------------------------------------------------------------------



#--------------------------------------------------
# Plot the best models of reconstructed catch data 
#--------------------------------------------------
best_models <- rec_metrics_scen_var_model %>%
  group_by(scenario, var) %>%
  slice_min(mae, n = 1) %>%
  ungroup()

df_rec <- rec_series %>%
  filter(var == "catch") %>%
  inner_join(best_models, by = c("scenario", "var", "model"))  

#----------------------------
# Prepare data for plotting
#----------------------------
df_obs <- ct_all %>%
  filter(!scenario %in% c("Low error", "High error")) 

df_pred <- df_rec %>%
  filter(var == "catch")

#-----------------------------------------------------
# Black lines: observed catches
# Colored lines: reconstructed catches
# Grey boxplots: reconstructed length distributions
#-----------------------------------------------------
p7 <- ggplot() +
  geom_line(data = df_pred,
            aes(x = year, y = pred,
                color = model,
                group = interaction(model, sim,scenario)),
            alpha = 0.1,
            linewidth = 0.9) +
  geom_line(data = df_obs,
            aes(x = year, y = catch, group = sim),
            color = "black",
            alpha = 0.1,
            linewidth = 0.7) +
  guides(
    color = guide_legend(
      override.aes = list(
        alpha = 0.7,
        linewidth = 1
      )
    ))+
  facet_wrap(~scenario, scales="free") +
  labs(
    y = "Catch (t)",
    x = "Year",
    color = "Model") +
  theme_classic(base_size = 14) +
  theme(strip.background = element_blank())
p7

ggsave("simulated_catches.png", plot = p7, units = "cm", width = 30, height = 18, dpi = 350)

#--------------------------------------------------------------------
#writing the final simulated catches only for the best models
write.csv(df_pred, file = "catch_sim_bestmodels.csv", row.names = FALSE)
#--------------------------------------------------------------------




# =======================================================================================
#     STOCK ASSESSMENT scenarios – STOCK SYNTHESIS (SS3) using the reconstructed data   #
#         Methot & Wetzel (2013) – https://doi.org/10.1016/j.fishres.2012.10.012        #
#                                                                                       #                                            
#    Scenarios tested:                                                                  #
#   • Low/High error + small/big gaps scenarios                                         #  
#   • Bias measured by SSB/SSB0est -  SSB/SSB0true                                      #                    
#   • KGM case (defined life history, Logistic selectivity,                             #
#               (variable and correlation in recruitment)                               #
#                                                                                       #                                  
#     All scenarios are structured under a unified parameter grid framework.            #
# =======================================================================================


#-----------------------------
# Load required datasets
#-----------------------------
# Mean length data
if (!exists("ml_all")) {
  if (file.exists("ml_all.csv")) {
    ml_all <- read.csv("ml_all.csv", sep = ",", dec = ".")
  } else {
    stop("ml_all does not exist, neither as an object nor as a CSV.")
  }
}
# Catch series data
if (!exists("ct_all")) {
  if (file.exists("ct_all.csv")) {
    ct_all <- read.csv("ct_all.csv", sep = ",", dec = ".")
  } else {
    stop("ct_all does not exist, neither as an object nor as a CSV.")
  }
}

# Catch-at-length data
if (!exists("cal_all")) {
  if (file.exists("cal_all.csv")) {
    cal_all <- read.csv("cal_all.csv", sep = ",", dec = ".")
  } else {
    stop("cal_all does not exist, neither as an object nor as a CSV.")
  }
}
# Reconstructed time series (from ARIMA, GAM, NN)
if (!exists("rec_series")) {
  if (file.exists("rec_series.csv")) {
    rec_series <- read.csv("rec_series.csv", sep = ",", dec = ".")
  } else {
    stop("rec_series does not exist, neither as an object nor as a CSV.")
  }
}

# Best Simulated length distribuitions from the best models
if (!exists("length_sim_bestmodels")) {
  if (file.exists("length_sim_bestmodels.csv")) {
    length_sim_bestmodels <- read.csv("length_sim_bestmodels.csv", sep = ",", dec = ".")
  } else {
    stop("length_sim_bestmodels does not exist, neither as an object nor as a CSV.")
  }
}

# Best Simulated catch trajectories from the best models
if (!exists("catch_sim_bestmodels")) {
  if (file.exists("catch_sim_bestmodels.csv")) {
    catch_sim_bestmodels <- read.csv("catch_sim_bestmodels.csv", sep = ",", dec = ".")
  } else {
    stop("catch_sim_bestmodels does not exist, neither as an object nor as a CSV.")
  }
}

# Stock biomass from the TRUE population
if (!exists("ssb_all")) {
  if (file.exists("ssb_all.csv")) {
    ssb_all <- read.csv("ssb_all.csv", sep = ",", dec = ".")
  } else {
    stop("ssb_all does not exist, neither as an object nor as a CSV.")
  }
}

# ---------------------------------------------------------
# ENVIRONMENT SETUP
# ---------------------------------------------------------
library(r4ss)
library(parallel)
library(dplyr)
library(tidyr)
# ---------------------------------------------------------
# DIRECTORY STRUCTURE
# ---------------------------------------------------------
# Define working directory and SS3 input folder.
# All model runs and outputs will be organized relative
# to this main directory.
# ---------------------------------------------------------
dir_input= paste(getwd(), "/SS3/input",sep = "")
#life history for KGM
head(lh)

# ------------------------------------------------------------------------------
# scen_grid construction
# ------------------------------------------------------------------------------
unique(ct_all$scenario)
unique(catch_sim_bestmodels$scenario)
unique(length_sim_bestmodels$scenario)

scen_grid <- expand.grid(
  scenario = unique(ct_all$scenario),
  sim = 1:nsim
) %>%
  mutate(
    init_yr   = 1950,
    end_yr    = 2025,
    lnr0      = 7,
    sel_type  = "Logistic",
    ascend_se = 4.7,
    sigma_r   = 0.01,
    mat_slope = -0.55
  ) %>%
  bind_cols(lh[rep(1, nrow(.)), ])
# ------------------------------------------------------------------------------

#scen= scen_grid[c(1:20),]
#scen_grid=scen

#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@- Main run_ss function --#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@
{run_ss <- function(scen) {
  
  #Extracting the parameter (current iteration). 
  codsp_it =  scen$codsp #species code
  sim_it   =  scen$sim #simulation
  linf_it  =  scen$linf  #growth Linfinity
  k_it     =  scen$k    #growth k constant
  t0_it    =  scen$t0   #t0 growth intercept
  tmax_it  =  scen$tmax #max estimated age
  m_it     =  scen$m    #natural mortality
  lm50_it  =  scen$lm50 #length at 50% maturity
  wla_it   =  scen$a  #length-weight (a)
  wlb_it   =  scen$b  #length-weight (b)
  h_it     =  scen$h    #steepness    
  sl50_it  =  scen$sl50 #length at 50% selectivity
  scenario_it = scen$scenario #current scenario
  init_yr_it  = scen$init_yr  #initial year (catch series) 
  end_yr_it   = scen$end_yr   #end year (catch series) 
  lnr0_it  =    scen$lnr0 # log initial recruitment 
  sel_type_it = scen$sel_type #selectivity type
  ascend_se_it= scen$ascend_se #ascend standard deviation 
  sigma_r_it  = scen$sigma_r  #sigma R 
  mat_slope_it= scen$mat_slope #maturation slope
  
  #Reading SS input files.....
  start<- r4ss::SS_readstarter(file.path(dir_input, "starter.ss")) #Start SS file
  fore<- r4ss::SS_readforecast(file.path(dir_input, "forecast.ss")) #Forecast SS file
  dat<- r4ss::SS_readdat(file.path(dir_input, "datafile.dat"))      #Data SS file
  ctl <- r4ss::SS_readctl(file.path(dir_input, "controlfile.ctl"),verbose = TRUE,datlist = dat, use_datlist = TRUE) #Control SS file
  
  #defining the scenario type....(distinct reconstructed from base case scenarios)
  scenario_type <- ifelse(grepl("gap", scenario_it), "reconstructed", "base")
  
  # --------------------------------------------------
  # Catch compositions (current iteration)
  # --------------------------------------------------
  if (scenario_type == "reconstructed") { #take only reconstructed catches
    catch <- catch_sim_bestmodels %>%
      dplyr::filter(var == "catch",
                    sim == sim_it,
                    scenario == scenario_it)
    # Catch data (SS format)
    catch_it <- data.frame(
      year     = as.integer(c(-999, catch$year)),
      seas     = 1L,
      fleet    = 1L,
      catch    = c(1.000000e-20, catch$pred),
      catch_se = 0.01)
    # temporal filter – catch
    catch_it <- catch_it[catch_it$year <= end_yr_it, ]  
    
    } else {  #scenario type == base # take only true simulated catches (MSE)*no gaps
    catch <- ct_all %>%
      dplyr::filter(sim == sim_it,
                    scenario == scenario_it)
    # Catch data (SS format)
    catch_it <- data.frame(
      year     = as.integer(c(-999, catch$year)),
      seas     = 1L,
      fleet    = 1L,
      catch    = c(1.000000e-20, catch$catch),
      catch_se = 0.01)
    # temporal filter – catch
    catch_it <- catch_it[catch_it$year <= end_yr_it, ]  
    
  }
  
  # --------------------------------------------------
  # Length compositions
  # --------------------------------------------------
  if (scenario_type == "reconstructed") { #take only reconstructed lengths
    
    # Select simulated length data for the current scenario and simulation
    length_df <- length_sim_bestmodels %>%
      dplyr::filter(var == "mean_length",
                    sim == sim_it,
                    scenario == scenario_it)
    
    #Mids include all reconstructed length range
    mids<-round( seq(min(length_df$value), max(length_df$value),4) ,1 )
    
    # Assume equally spaced bins centered at mids
    # Bin width is derived from the distance between consecutive midpoints
    bin_width <- diff(mids)[1]
    # Create breakpoints (bin edges)
    breaks <- c(mids - bin_width/2, max(mids) + bin_width/2)
    
    # -----------------------------
    # Loop over years to build length compositions
    # -----------------------------
    freq_list <- list()
    
    for (i in unique(length_df$year)) {
      # Extract length values for the given year
      val <- length_df$value[length_df$year == i]
      # Remove values outside bin range (avoid histogram errors)
      val <- val[val >= min(breaks) & val <= max(breaks)]
      
      # Count number of individuals per breaks
      #mids_full<- hist(val, plot = FALSE)$mids
      counts_full <- hist(val, breaks = breaks, plot = FALSE)$counts
      
      # Create metadata row (SS3 format)
      freq <- data.frame(
        year  = i,
        month = 7,
        fleet = 1,
        sex   = 0,
        part  = 0,
        Nsamp = length(val)  # total sample size
      )
      # -----------------------------
      # Female length composition
      # -----------------------------
      # Each bin becomes a column (prefix "f")
      len_f <- as.data.frame(t(counts_full))
      colnames(len_f) <- paste0("f", mids)
      # --------------------------------------
      # Male length composition (set to zero)
      # --------------------------------------
      # Required by SS3 even if not used
      len_m <- len_f
      len_m[,] <- 0
      colnames(len_m) <- paste0("m", mids)
      
      # Combine metadata + female + male bins
      freq <- cbind(freq, len_f, len_m)
      freq_list[[as.character(i)]] <- freq
    }
    # -------------------------------------
    # Combine all years into final dataset
    # -------------------------------------
    length_it <- bind_rows(freq_list)
    # Apply temporal filter (truncate to model end year)
    length_it <- length_it %>%
      dplyr::filter(year <= end_yr_it)
    
  } else {  # scenario_type == "base" #take catch-at-length MSE data
    
    # Filtering MSE data
    cal_df <- cal_all %>%
      dplyr::filter(sim == sim_it,
             scenario == scenario_it) %>%
      dplyr::mutate(count= round(value) )
    #female data
    len_f <- cal_df %>%
      dplyr::select(year, mids, count) %>%
      tidyr::pivot_wider(
        names_from = mids,
        values_from = count,
        values_fill = 0
      )
    colnames(len_f)[-1] <- paste0("f", colnames(len_f)[-1])
    
    # -----------------------------
    # Male lengths (zeros)
    # -----------------------------
    len_m <- len_f
    len_m[,-1] <- 0
    colnames(len_m)[-1] <- paste0("m", gsub("^f", "", colnames(len_m)[-1]))
    
    # -----------------------------
    # Metadata
    # -----------------------------
    freq <- data.frame(
      year  = unique(cal_df$year),
      month = 7,
      fleet = 1,
      sex   = 0,
      part  = 0,
      Nsamp = 200  
    )
    
    # -----------------------------
    # put it all together
    # -----------------------------
    length_it <- freq %>%
      dplyr::left_join(len_f, by = "year") %>%
      dplyr::left_join(len_m, by = "year")
    
    # Filtrar anos
    length_it <- length_it %>%
      dplyr::filter(year <= end_yr_it)
  }  
  
  #------------------------------------------------------
  #changing the SS input files for the current iteration 
  #------------------------------------------------------
  #Start File
  # ---- classic Kobe MSY ----
  start$depl_basis      <- 2   # SSB/SSBMSY
  start$depl_denom_frac <- 1
  start$F_std_basis     <- 2   # F/FMSY
  #start$F_std_units= 1
  #--------------------------------------------------------------------------------------------------------------------------------------------
  #Forecast File
  fore$Flimitfraction= 1
  #--------------------------------------------------------------------------------------------------------------------------------------------
  #Data file
  dat$styr= init_yr_it #initial year
  dat$endyr= end_yr_it #end year
  dat$catch= catch_it #catch data
  dat$lencomp= length_it #length composition
  dat$Nages= as.numeric(ceiling(tmax_it)) #tmax  
  dat$binwidth=diff(as.numeric(gsub("^f", "",grep("^f[0-9]", names(length_it), value = TRUE))))[1] #binwidth size
  dat$lbin_vector=as.numeric(gsub("^f", "", grep("^f[0-9]", names(length_it), value = TRUE))) #length bins vector
  dat$minimum_size=as.numeric(round(min(c( 0.04*linf_it, min(dat$lbin_vector))))) #mapping from 4% of the Linf or min lbin
  dat$maximum_size=as.numeric(round(max(c(1.25*linf_it, max(dat$lbin_vector*1.25))))) #mapping to 25% above linf or above max lbin
  dat$N_lbins=as.numeric(length(dat$lbin_vector)) #number of bins
  dat$N_agebins= as.numeric(dat$Nages)
  dat$agebin_vector= 0:(dat$Nages - 1) #ages bin vector
  dat$ageerror=as.data.frame(matrix(c(-1.000, 0.001),nrow = 2,ncol = length(paste0("age", seq(0, dat$Nages))),dimnames = list(NULL, paste0("age", seq(0, dat$Nages)))))
  dat$lbin_vector_pop=as.numeric(seq(dat$minimum_size,max(c(dat$maximum_size+dat$binwidth), max(dat$lbin_vector+dat$binwidth)), by=dat$binwidth)) #population bins (outside the real length compositions)
  dat$N_lbinspop=as.numeric(length(dat$lbin_vector_pop)) #n o bins of the population (outside the real lengths)
  #--------------------------------------------------------------------------------------------------------------------------------------------
  #Control File
  ctl$Nages= dat$Nages #number of ages
  ctl$Npopbins=dat$N_lbinspop #number of lbins population
  #female parameters
  ctl$MG_parms['NatM_p_1_Fem_GP_1',c('INIT','PRIOR')] = c(m_it, m_it) #natural mortality
  ctl$MG_parms['L_at_Amax_Fem_GP_1',c('INIT','PRIOR')]= c(as.numeric(linf_it),as.numeric(linf_it)) #growth linf estimate
  ctl$MG_parms['VonBert_K_Fem_GP_1',c('INIT','PRIOR')]= c(as.numeric(k_it),as.numeric(k_it)) #growth constant k
  ctl$MG_parms['Wtlen_1_Fem_GP_1',c('INIT','PRIOR')]= c(as.numeric(wla_it),as.numeric(wla_it)) #a length-weight 
  ctl$MG_parms['Wtlen_2_Fem_GP_1',c('INIT','PRIOR')]= c(as.numeric(wlb_it),as.numeric(wlb_it)) #b length-weight
  ctl$MG_parms['Eggs_alpha_Fem_GP_1',c('INIT','PRIOR')]= c(as.numeric(wla_it),as.numeric(wla_it)) #a weigth == fecundity
  ctl$MG_parms['Eggs_beta_Fem_GP_1',c('INIT','PRIOR')]= c(as.numeric(wlb_it),as.numeric(wlb_it)) #b weigth == fecundity
  ctl$MG_parms['Mat50%_Fem_GP_1',c('INIT','PRIOR')]= c(as.numeric(lm50_it),as.numeric(lm50_it))#L50% maturity
  ctl$MG_parms['Mat_slope_Fem_GP_1',c('INIT','PRIOR')]= c(as.numeric(mat_slope_it),as.numeric(mat_slope_it))#slope maturity
  #Male parameters
  ctl$MG_parms['NatM_p_1_Mal_GP_1',c('INIT','PRIOR')] = c(m_it, m_it) #natural mortality
  ctl$MG_parms['L_at_Amax_Mal_GP_1',c('INIT','PRIOR')]= c(as.numeric(linf_it),as.numeric(linf_it)) #growth linf estimate
  ctl$MG_parms['VonBert_K_Mal_GP_1',c('INIT','PRIOR')]= c(as.numeric(k_it),as.numeric(k_it)) #growth constant k
  ctl$MG_parms['Wtlen_1_Mal_GP_1',c('INIT','PRIOR')]= c(as.numeric(wla_it),as.numeric(wla_it)) #a length-weight
  ctl$MG_parms['Wtlen_2_Mal_GP_1',c('INIT','PRIOR')]= c(as.numeric(wlb_it),as.numeric(wlb_it)) #b length-weight
  #recruitment parameters
  ctl$MainRdevYrFirst=init_yr_it
  ctl$MainRdevYrLast=end_yr_it
  ctl$last_early_yr_nobias_adj=init_yr_it
  ctl$first_yr_fullbias_adj= init_yr_it
  ctl$last_yr_fullbias_adj= end_yr_it
  ctl$first_recent_yr_nobias_adj=end_yr_it
  ctl$SR_parms['SR_LN(R0)', c('INIT','PRIOR','PHASE')]= c(as.numeric(lnr0_it),as.numeric(lnr0_it),1) #Log initial Recruitment
  ctl$SR_parms['SR_BH_steep',c('INIT','PRIOR')]= c(as.numeric(h_it),as.numeric(h_it)) #Recruitment steepness 
  ctl$SR_parms['SR_sigmaR',c('INIT','PRIOR')]= c(as.numeric(sigma_r_it),as.numeric(sigma_r_it)) #Sigma Recruitment
  # Logistic Selectivity
  ctl$size_selex_types$Pattern<- 1
  #ctl$size_selex_patterns[ctl$size_selex_patterns$Fleet==1,"Pattern"] <- 6
  ctl$size_selex_parms['SizeSel_P_1_Fishery(1)',c('LO','HI','INIT','PRIOR','PR_SD','PHASE')] <- c(0.8*sl50_it, 1.2*sl50_it, sl50_it, sl50_it, 1, 2)
  ctl$size_selex_parms['SizeSel_P_2_Fishery(1)',c('LO','HI','INIT','PRIOR','PR_SD','PHASE')] <- c(1,25, 5, 5, 1, 3)
  keep <- rownames(ctl$size_selex_parms) %in% c(
      "SizeSel_P_1_Fishery(1)",
      "SizeSel_P_2_Fishery(1)")
  ctl$size_selex_parms <- ctl$size_selex_parms[keep, ]
    
  #----------------------------------------------------------------------------------------------------------------------------------------
  #Creating the folder to store input data files and the outputs for each iteration
  dir_out <- file.path(dir, "SS3", "scenarios",paste(codsp_it,sim_it,scenario_it,init_yr_it,end_yr_it,sep="_"))
  
  # ---- create clean path ----#
  if (dir.exists(dir_out)) {
    unlink(dir_out, recursive = TRUE, force = TRUE)
  }
  dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
  
  # write out all (because of the changes of the current iteration)
  SS_writestarter(start, file.path(dir_out), overwrite = TRUE)
  SS_writeforecast(fore, file.path(dir_out), overwrite = TRUE) 
  SS_writedat(dat, file.path(dir_out,"datafile.dat"), overwrite = TRUE)
  SS_writectl(ctl, file.path(dir_out,"controlfile.ctl"), overwrite = TRUE)
  
  tryCatch({
    message("Running Species: ", codsp_it)
    # Run the model and store results (Estimating peak selectivity (sl95) and Initial Recruitment (LN R0)
    run(file.path(dir_out), exe =file.path(dir_input,"ss3.exe"),show_in_console = TRUE, verbose = TRUE, skipfinished = FALSE)
    out <- r4ss::SS_output(file.path(dir_out), verbose = FALSE, printstats=FALSE)
    SS_plots(out)
    #Process the results if no error is shown
    result= list(
      sim= sim_it, scenario=as.character(scenario_it),scenario_type=scenario_type,init_yr=init_yr_it,end_yr=end_yr_it,
      codsp=codsp_it,linf=linf_it,k=k_it,t0=t0_it,tmax=tmax_it,m=m_it,lm50=lm50_it,wla=wla_it,wlb=wlb_it,
      h=h_it,sigma_r=sigma_r_it,mat_slope=mat_slope_it,
      sl50=sl50_it,
      sl50_min=as.numeric(out$parameters$Min[out$parameters$Label=="Size_inflection_Fishery(1)"]),
      sl50_max=as.numeric(out$parameters$Max[out$parameters$Label=="Size_inflection_Fishery(1)"]),      
      sl50_est=as.numeric(out$parameters$Value[out$parameters$Label=="Size_inflection_Fishery(1)"]),
      sl50_sd= as.numeric(out$parameters$Parm_StDev[out$parameters$Label=="Size_inflection_Fishery(1)"]),
      sl50_grad= as.numeric(out$parameters$Gradient[out$parameters$Label=="Size_inflection_Fishery(1)"]),
      lnr0=lnr0_it,
      lnr0_min=as.numeric(out$parameters$Min[out$parameters$Label=="SR_LN(R0)"]),
      lnr0_max=as.numeric(out$parameters$Max[out$parameters$Label=="SR_LN(R0)"]),      
      lnr0_est=as.numeric(out$parameters$Value[out$parameters$Label=="SR_LN(R0)"]),
      lnr0_sd= as.numeric(out$parameters$Parm_StDev[out$parameters$Label=="SR_LN(R0)"]),
      lnr0_grad= as.numeric(out$parameters$Gradient[out$parameters$Label=="SR_LN(R0)"]),
      rmse_len = sqrt(mean((out$lendbase$Obs - out$lendbase$Exp)^2, na.rm = TRUE)),
      ssb_est = out$timeseries$SpawnBio[out$timeseries$Yr>=1950 & out$timeseries$Yr<=2025] / out$timeseries$SpawnBio[out$timeseries$Yr==1950],
      total_nll=as.numeric(out$likelihoods_used["TOTAL",'values']),
      catch_nll=as.numeric(out$likelihoods_used["Catch",'values']),
      length_nll=as.numeric(out$likelihoods_used["Length_comp",'values']),
      recruitment_nll=as.numeric(out$likelihoods_used["Recruitment",'values']),
      path= dir_out)
    message("Species ", codsp_it, " processed successfully.")
    return(result)
  },
  error = function(e) {
    message("Error occurred in species ", codsp_it, ": ", e$message)
    #In case of error jump to the next parameters combination (iteration)
  })
}
  #============================================== End of Main run_ss function =======================================================================#
  
  # Parallelizing loop
  # Cluster
  n_cores <- detectCores() 
  cl <- makeCluster(n_cores)
  #Exporting necessary objects (Everything outside the main run_ss function must be here)
  clusterExport(cl, c("scen_grid","ct_all","cal_all", "ssb_all",
                      "catch_sim_bestmodels", "length_sim_bestmodels",
                      "run_ss", "dir", "dir_input"))
  parallel::clusterEvalQ(cl, {
    library(r4ss)
    library(dplyr)
    library(tidyr)
  })
  
  #Lapply parallelized to apply the run_ss function
  results <- parLapply(cl, seq_len(nrow(scen_grid)), function(i) {
    # Selecting [i] line parameters
    scen <- scen_grid[i, ]
    run_ss(scen)  #Apply the Main run_ss function
  })
  #End cluster
  parallel::stopCluster(cl)
  
  #list of results
  run_ss_out <- results
  
  summary_ss_out <- do.call(rbind, lapply(run_ss_out, function(x) {
    # remove only the ssb vector
    x$ssb_est  <- NULL
    # transform the rest in data.frame (1 line)
    as.data.frame(x)
  }))
  
  ssb_ss_out <- do.call(rbind, lapply(run_ss_out, function(x) {
    ts_years <- x$init_yr:x$end_yr
    n <- min(length(ts_years), length(x$ssb_est))
    
    data.frame(
      codsp= x$codsp,
      sim = x$sim,
      scenario = x$scenario,
      scenario_type= x$scenario_type,
      year = ts_years[1:n],
      ssb_est = x$ssb_est[1:n]
    )
  }))
  
  #write results as .csv
  write.csv(summary_ss_out, 
            file = file.path(dir, "summary_ss_out.csv"), 
            row.names = FALSE)
  write.csv(ssb_ss_out, 
            file = file.path(dir, "ssb_ss_out.csv"), 
            row.names = FALSE)
  #-----------------------------------------------------------------------------
}



#----------------------------------------------------
# Load required datasets from the assessment phase
#----------------------------------------------------
# Stock Synthesis out summary metrics 
if (!exists("summary_ss_out")) {
  if (file.exists("summary_ss_out.csv")) {
    summary_ss_out <- read.csv("summary_ss_out.csv", sep = ",", dec = ".")
  } else {
    stop("summary_ss_out does not exist, neither as an object nor as a CSV.")
  }
}

# Stock Synthesis out ssb series
if (!exists("ssb_ss_out")) {
  if (file.exists("ssb_ss_out.csv")) {
    ssb_ss_out <- read.csv("ssb_ss_out.csv", sep = ",", dec = ".")
  } else {
    stop("ssb_ss_out does not exist, neither as an object nor as a CSV.")
  }
}

# ssb true series from MSE framework
if (!exists("ssb_all")) {
  if (file.exists("ssb_all.csv")) {
    ssb_all <- read.csv("ssb_all.csv", sep = ",", dec = ".")
  } else {
    stop("ssb_all does not exist, neither as an object nor as a CSV.")
  }
}


#------------------------------------------------------
#calculating the SSB_bias (SSB/SSB0est - SSB/SSB0true)
#------------------------------------------------------
ssb_ss_out_base<- ssb_ss_out %>% filter(scenario_type=="base") 
ssb_ss_out_scen<- ssb_ss_out %>% filter(scenario_type!="base")

#base scenario column
ssb_ss_out_scen <- ssb_ss_out_scen %>%
  mutate(scenario_base = trimws(sub("\\+.*", "", scenario)))

#before calculating the SSBbias we need compatibility with the sim, year and scenario
#the SSB_bias must be calculated at same simulation, year and scenario
# left join with the base 
ssb_ss_out_plot <- ssb_ss_out_scen %>%
  left_join(
    ssb_ss_out_base,
    by = c("sim", "year", "scenario_base" = "scenario"),
    suffix = c("_mod", "_base")
  )

ssb_ss_out_plot <- ssb_ss_out_plot %>%
  mutate(
    ssb_bias = ssb_est_mod - ssb_est_base
  )

#rmse calc
ssb_rmse_scen <- ssb_ss_out_plot %>%
  group_by(scenario) %>%
  summarise(
    RMSE = sqrt(mean(ssb_bias^2, na.rm = TRUE))  )
#formating text
ssb_rmse_scen <- ssb_rmse_scen %>%
  mutate(label = paste0("RMSE = ", round(RMSE, 3)))

#if there is NA the left join did encountered correspondent between sim, year and scenario
summary(is.na(ssb_ss_out_plot$ssb_est_base))
ssb_ss_out_plot %>%
  filter(is.na(ssb_est_base)) %>%
  distinct(sim, scenario, scenario_base)

#------------------------------------
#ploting results...
#-------------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)

params_long <- summary_ss_out %>%
  select(scenario,
         sl50_est, sl50_sd, sl50_grad,
         lnr0_est, lnr0_sd, lnr0_grad) %>%
  pivot_longer(
    cols = -scenario,
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric_label = case_when(
      metric == "lnr0_est"  ~ "Ln(R[0])~fit",
      metric == "lnr0_grad" ~ "Ln(R[0])~grad",
      metric == "lnr0_sd"   ~ "Ln(R[0])~sd",
      metric == "sl50_est"  ~ "Sl[50]~fit",
      metric == "sl50_grad" ~ "Sl[50]~grad",
      metric == "sl50_sd"   ~ "Sl[50]~sd"
    )
  )

#Estimated parameters (Stock assessment)
p8<-ggplot(
  params_long %>%
    filter(metric %in% c("lnr0_est", "lnr0_sd", "lnr0_grad",
                         "sl50_est", "sl50_sd", "sl50_grad"),
           value > -0.015),
  aes(x = scenario, y = value)
  ) +
  geom_jitter(width = 0.2, alpha = 0.5,col="grey70") +
  geom_boxplot(outlier.shape = NA,col="grey40",alpha=0.5) +
  facet_wrap(~metric_label, scales = "free", labeller = label_parsed) +
  labs(
    x = "Scenario",
    y = "Value"
  ) +
  theme_classic(base_size = 14) +
  theme(strip.background = element_blank(),
        plot.margin = unit(c(0.05, 0.5, 0.05, 0.05), "cm"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        panel.grid.major = element_blank())

p8
ggsave("SS_estimated_pars.png", plot = p8, units = "cm", width = 30, height = 19, dpi = 350)


# RMSE for thecombined length compositions 
p9<-ggplot(summary_ss_out, aes(x = scenario, y = rmse_len)) +
  geom_boxplot(outlier.shape = NA,col="grey30",alpha=0.5) +
  geom_jitter(width = 0.2,alpha = 0.5,col="grey60") +
  labs(
    y = "RMSE (Root Mean Squared Error)",
    x = "Scenario"
  ) + 
  theme_classic(base_size = 14) +
  theme(strip.background = element_blank(),
        plot.margin = unit(c(0.05, 0.5, 0.05, 0.05), "cm"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
p9
ggsave("SS_RMSE_lengths.png", plot = p9, units = "cm", width = 22, height = 16, dpi = 350)


#estimated SSB/SSB0 series for the base (SS3), reconstructed scenarios and true SSB MSE series
ssb_ss_out <- ssb_ss_out %>%
  mutate(
    base_group = trimws(sub("\\+.*", "", scenario)) #classify the base group
  )
ssb_ss_out <- ssb_ss_out %>%
  mutate(
    is_base = scenario_type == "base" #if is base or not
    )
#take ssb MSE true trajectories
ssb_true <- ssb_all %>%
  dplyr::select(sim, year, scenario, ssb_rel) %>%
  dplyr::rename(ssb_est = ssb_rel)

#plot
p10 <- ggplot() +
#  MSE TRUE trajectories
geom_line(
  data = ssb_true,
  aes(x = year, y = ssb_est,
      group = interaction(sim, scenario),
      color = "MSE (true)"),
  alpha = 0.15,
  linewidth = 0.6) +
stat_summary(
    data = ssb_true,
    aes(x = year, y = ssb_est,
        group = scenario,
        color = "MSE (true)"),
    fun = mean,
    geom = "line",
    linewidth = 1.4 ) +
# SS ssbs (all scenarios)
geom_line(
  data = ssb_ss_out,
  aes(x = year, y = ssb_est,
      group = interaction(scenario, sim),
      color = scenario),
  alpha = 0.15,
  linewidth = 0.6) +
stat_summary(
    data = ssb_ss_out,
    aes(x = year, y = ssb_est,
        group = scenario,
        color = scenario),
    fun = mean,
    geom = "line",
    linewidth = 1.2 ) +
facet_wrap(~base_group, ncol = 2) +
scale_x_continuous(breaks = seq(1950, 2025, 15)) +
#Set manual collors
scale_color_manual(values = c(
  "Low error" = "#1b9e77",
  "Low error + small gap" = "#66c2a5",
  "Low error + big gap" = "#a6d854",
  "High error" = "#d95f02",
  "High error + small gap" = "#fc8d62",
  "High error + big gap" = "#e7298a",
  "MSE (true)" = "grey70")) +
theme_classic(base_size = 12) +
  labs(
    y = expression("SSB/SSB"[0]),
    x = "Year",
    color = "Scenario"
  ) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank())

p10
ggsave("SS_MSE_SSB_series_scenarios.png", plot = p10, units = "cm", width = 32, height = 18, dpi = 350)

#----------------------------------
# Data bias (SSbase - SSrecon)
#plot SSB/SSB0 bias (all scenarios)
#-----------------------------------
ssb_ss_out_plot$year <- as.numeric(ssb_ss_out_plot$year)
p11<-ggplot(ssb_ss_out_plot, aes(x =factor(year), y = ssb_bias)) +
  geom_boxplot(outlier.size = 0.5,fill="grey90") +
  geom_hline(yintercept=0, linetype=2, col="red")+
  facet_wrap(~scenario, scales = "free") +
  scale_x_discrete(breaks= seq(1950, 2025,15))+
  ylim(-0.1,0.1) +
  theme_classic(base_size = 14) +
  labs(
    y = expression("SSB bias"),
    x = "Year") + 
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank())+
  #RMSE Text
  geom_text(
    data = ssb_rmse_scen,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 1.5,
    inherit.aes = FALSE,
    size = 4)
p11
ggsave("SSB_Data_bias_scenarios.png", plot = p11, units = "cm", width = 28, height = 16, dpi = 350)


#--------------------------------------
# Structural Bias ( SS3base - SSB MSE) 
#--------------------------------------
ssb_ss_base <- ssb_ss_out %>%
  filter(scenario_type == "base") %>%
  select(sim, year, scenario, ssb_est)
#prepare TRUE (MSE)
ssb_true <- ssb_all %>%
  select(sim, year, scenario, ssb_rel)
#pull together SSbase with MSE true
ssb_struct_bias <- ssb_ss_base %>%
  left_join(
    ssb_true,
    by = c("sim", "year", "scenario") )
#cheking problems
summary(is.na(ssb_struct_bias$ssb_rel))

#Calculate structural bias
ssb_struct_bias <- ssb_struct_bias %>%
  mutate(
    ssb_bias = ssb_est - ssb_rel
  )
#RMSE
ssb_rmse_struct <- ssb_struct_bias %>%
  group_by(scenario) %>%
  summarise(
    RMSE = sqrt(mean(ssb_bias^2, na.rm = TRUE))
  ) %>%
  mutate(label = paste0("RMSE = ", round(RMSE, 3)))

#plot structural Bias
ssb_struct_bias$year <- as.numeric(ssb_struct_bias$year)
p12 <- ggplot(ssb_struct_bias, aes(x = factor(year), y = ssb_bias)) +
  geom_boxplot(outlier.size = 0.5, fill = "grey90") +
  geom_hline(yintercept = 0, linetype = 2, col = "red") +
  facet_wrap(~scenario, scales = "free") +
  scale_x_discrete(breaks = seq(1950, 2025, 15)) +
  ylim(-0.5, 0.2) +  
  theme_classic(base_size = 14) +
  labs(
    y = expression("Structural bias (SSB/SSB"[0]*")"),
    x = "Year"
  ) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  geom_text(
    data = ssb_rmse_struct,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 1.5,
    inherit.aes = FALSE,
    size = 4
  )
p12

ggsave("SSB_structural_bias.png", plot = p12, units = "cm", width = 28, height = 16, dpi = 350)

#---------------------------------------------------------------------------------------
#calculating Total bias
#Total bias= Structural bias+Data bias
#Structural= SSbase − MSE
#Data= SSrecon − SSbase
# Sum structural + data
#Total = (SSBbase - MSE ) + (SSrecon - SSbase)--> SSbase cancel out.Total= SSrecon - MSE
#---------------------------------------------------------------------------------------

#TOTAL = SS (reconstructed) − TRUE (MSE)
ssb_ss_recon <- ssb_ss_out %>%
  filter(scenario_type == "reconstructed") %>%
  select(sim, year, scenario, ssb_est)
ssb_ss_recon <- ssb_ss_recon %>%
  mutate(
    scenario_base = trimws(sub("\\+.*", "", scenario))
  )
#get the true ssb (MSE)
ssb_true <- ssb_all %>%
  group_by(sim, year, scenario) %>%
  summarise(
    ssb_rel = mean(ssb_rel, na.rm = TRUE),  
    .groups = "drop"
  )
#calculate total bias
ssb_total_bias <- ssb_ss_recon %>%
  left_join(
    ssb_true,
    by = c("sim", "year", "scenario_base" = "scenario")
  )
ssb_total_bias <- ssb_total_bias %>%
  mutate(
    ssb_bias = ssb_est - ssb_rel
  )
#RMSE total
ssb_rmse_total <- ssb_total_bias %>%
  group_by(scenario) %>%
  summarise(
    RMSE = sqrt(mean(ssb_bias^2, na.rm = TRUE))
  ) %>%
  mutate(label = paste0("RMSE = ", round(RMSE, 3)))

ssb_total_bias$year <- as.numeric(ssb_total_bias$year)
p13 <- ggplot(ssb_total_bias, aes(x = factor(year), y = ssb_bias)) +
  geom_boxplot(outlier.size = 0.5, fill = "grey85") +
  geom_hline(yintercept = 0, linetype = 2, col = "red") +
  facet_wrap(~scenario, scales = "free") +
  scale_x_discrete(breaks = seq(1950, 2025, 15)) +
  ylim(-0.5, 0.2) +  
  theme_classic(base_size = 14) +
  labs(
    y = expression("Total bias (SSB/SSB"[0]*")"),
    x = "Year"
  ) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  geom_text(
    data = ssb_rmse_total,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 1.5,
    inherit.aes = FALSE,
    size = 4
  )

p13
ggsave("SSB_total_bias.png", plot = p13, units = "cm", width = 28, height = 16, dpi = 350)

#---------------------------------
# PLot the comparison 
# Structural, Data and Total bias 
#---------------------------------
#structural
df_struct <- ssb_struct_bias %>%
  mutate(type = "Structural")
#Data
df_data <- ssb_ss_out_plot %>%   #
  mutate(type = "Data")
# Total
df_total <- ssb_total_bias %>%
  mutate(type = "Total")
df_all_bias <- bind_rows(df_struct, df_data, df_total)

rmse_all <- bind_rows(
  ssb_rmse_struct %>% mutate(type = "RMSE Structural"),
  ssb_rmse_scen   %>% mutate(type = "RMSE Data"),
  ssb_rmse_total  %>% mutate(type = "RMSE Total")
) %>%
  group_by(scenario) %>%
  mutate(
    y_pos = seq(0.15, by = -0.05, length.out = n())
  ) %>%
  ungroup()


#plot comparison
p14 <- ggplot(df_all_bias,
              aes(x = factor(year), y = ssb_bias, fill = type)) +
  geom_boxplot(
    outlier.size = 0.3,
    alpha = 0.6,
    width = 0.6,
    position = "identity"
  ) +
  geom_hline(yintercept = 0, linetype = 2, col = "red") +
  facet_wrap(~scenario, scales = "free") +
  scale_x_discrete(breaks = seq(1950, 2025, 15)) +
  theme_classic(base_size = 14) +
  labs(
    y = "SSB bias",
    x = "Year",
    fill = "Bias type"
  ) +
  theme(strip.background = element_blank()) +
  geom_text(
    data = rmse_all,
    aes(
      x = Inf,
      y = y_pos,
      label = paste0(type, ": ", round(RMSE, 3))
    ),
    hjust = 1.1,
    inherit.aes = FALSE,
    size = 4
  )
p14
ggsave("SSB_Data_Structural_Total_bias.png", plot = p14, units = "cm", width = 45, height = 25, dpi = 350)
