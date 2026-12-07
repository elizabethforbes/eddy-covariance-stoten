# a script to calculate Concordance Correlation Coefficients for each of the 
# final models analyzing average daily flux using the tower-collected data

# this script assumes the final models (bam_NEE, bam_GPP, and gamm_Reco_smoothed$gam)
# have already been produced and are in the local environment. if they are not,
# it is necessary to run those scripts to produce them (gam_avgdaily_cropstage_[GPP, NEE, or Reco].r)

library(tidyverse)
library(mgcv)
library(dplyr)
library(gratia)
# library(DHARMa)
library(DescTools)

# =============================================================================
# CCC: NEE
# =============================================================================

# create the actually-analyzed dataset from data1, removing any NAs from the NEE column:
data1_ccc <- data1 |>
  filter(complete.cases(pick(
    NEE
  )))

ccc_nee <- CCC(
  x = data1_ccc$NEE,
  y = fitted(bam_NEE),
  ci = "z-transform",
  conf.level = 0.95
)
ccc_nee$rho.c  # concordance correlation coefficient
#     est    lwr.ci    upr.ci
# 0.8087681 0.7893998 0.8265278

ccc_nee$s.shift  # 0.7917968; scale shift
# scale shift = how much variability in the data differs from the variability in
# the fitted values, aka (SD observed data/SD fitted values)
# an s.shift < 1.0 means the observed data has less variability than the fitted
# the model may be overestimating the spread of the data
# this is in a 'moderately different' kind of category, and given the goodness
# of fit of the other parameters (like R2), is not a concern

ccc_nee$l.shift  # 0.0001834537; location shift, negligible aka no systematic bias in mean

# =============================================================================
# CCC: GPP
# =============================================================================

# create the actually-analyzed dataset from data1, removing any NAs from the GPP column:
# should be identical to the version from above for NEE, as the NAs co-occurred
data1_ccc <- data1 |>
  filter(complete.cases(pick(
    GPP
  )))

ccc_gpp <- CCC(
  x = data1_ccc$GPP,
  y = fitted(bam_GPP),
  ci = "z-transform",
  conf.level = 0.95
)
ccc_gpp$rho.c  # concordance correlation coefficient
#     est    lwr.ci    upr.ci
# 0.9000906 0.8889896 0.9101344

ccc_gpp$s.shift  # 0.8781786; scale shift
# this is in an even lower 'moderately different' kind of category
# again given the goodness of fit of the other parameters (like R2), is not a concern

ccc_gpp$l.shift  # -0.0002264064; location shift, negligible aka no systematic bias in mean

# =============================================================================
# CCC: Reco
# =============================================================================

# CCC was already calculated in the "gam_avgdaily_cropstage_Reco.r" file, but for
# consistency I am repeating it here

# REMINDER: use edited dataset so it includes only complete cases (bc of the averaging, you lose
# ~80 days of data on VPD and air temp gap edges)
# results in 1055 total days of observation, rather than 1135 (for GPP and NEE)
data_model_Reco <- data1 |>
  filter(complete.cases(pick(
    Reco, air_temperature_7, VPD_7,
    days_since_tillage, doy,
    management, year_f,
    crop_stage_simple
  )))

ccc_reco <- CCC(
  x = data_model_Reco$Reco,
  y = fitted(gamm_Reco_smoothed$gam),
  ci = "z-transform",
  conf.level = 0.95
)

ccc_reco$rho.c  # concordance correlation coefficient
#     est    lwr.ci    upr.ci
# 0.5963045 0.5590034 0.6311969

ccc_reco$s.shift  # 1.35999; scale shift, means the model's predictions have a 
# narrower spread than the obs values

ccc_reco$l.shift  # -0.05549754; location shift, negligible aka no systematic bias in mean
