## =============================================================================
## Modern contraceptive use among currently married women in Bangladesh:
## survey-weighted logistic regression vs structured additive regression (STAR)
## Data: Bangladesh MICS 2025 (MICS7), women's (wm) and household (hh) files
## Design follows Aladekomo & Fagbamigbe (2025), BMC Women's Health 25:504
##
## CHANGES FROM THE PREVIOUS VERSION
##   [FIX 1] Sterilized women (self or husband) skip the fertility-desire questions,
##           so `desire` was NA and complete-case analysis dropped ~1,570 women who
##           are all modern users (selection on the outcome). They are now coded
##           "Wants no more" (standard DHS/MICS practice).
##   [FIX 2] Survey design is built on the full data set and then subset to the
##           analysis sample (correct domain estimation of standard errors).
##   [FIX 3] Model-fit comparison (Table 2) now has three columns with the SAME
##           weighted-deviance scale:
##             (a) logistic GLM  - 8 divisions, age groups (as in the paper)
##             (b) frequentist GAM (mgcv) - 64-district Markov random field + smooth ages
##             (c) Bayesian STAR (INLA) - 64-district BYM2 + RW2 smooth ages
##           (b) vs (c) has the same structure, so it isolates Bayesian vs frequentist
##           estimation; (a) vs (b) shows the gain from finer space + smooth ages.
##   [FIX 4] The final STAR model used for inference (Table 3, map, curves) adds a
##           cluster (PSU) iid random effect so credible intervals reflect
##           within-cluster correlation. It is reported separately from Table 2.
##   [ADD 5] Collinearity check of the age variables (correlations and VIFs).
##   [ADD 6] Switch `exclude_infecund` for a sensitivity analysis restricted to
##           women at risk of pregnancy.
##   [ADD 7] Convergence/robustness checks printed for every INLA fit.
##
## Sections
##   0. Setup and paths
##   1. Build the analysis data set (outcome + covariates)
##   2. Table 1: weighted distribution and mCPR by covariate
##   3. Survey-weighted logistic regression (six nested models)
##   4. District map and adjacency graph
##   5. Frequentist GAM with the same structure as STAR (mgcv)
##   6. Bayesian STAR models (INLA), Table 2
##   7. Final STAR model with cluster effect, Table 3
##   8. Figures: district effects map, nonlinear effects
## =============================================================================

## ---- 0. Setup ---------------------------------------------------------------
## install.packages(c("haven", "dplyr", "survey", "sf", "spdep", "ggplot2", "mgcv"))
## INLA is not on CRAN:
## install.packages("INLA", repos = c(getOption("repos"),
##                  INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)

library(haven)
library(dplyr)
library(survey)
library(sf)
library(spdep)
library(mgcv)
library(INLA)
library(ggplot2)

## Edit these paths
data_dir <- "data"  # folder with wm.sav, hh.sav (see data/README.md)
geo_file <- "data/districts.geojson"                                     # 64-district boundaries
out_dir  <- "results"
dir.create(out_dir, showWarnings = FALSE)

## Sensitivity switch [ADD 6]: TRUE restricts models to women who do not report
## being unable to get pregnant ("Infecund"). Main analysis: FALSE.
exclude_infecund <- FALSE

## 64-district boundaries (OCHA ADM2 names) from github.com/nuhil/bangladesh-geocode
if (!file.exists(geo_file)) {
  download.file("https://raw.githubusercontent.com/nuhil/bangladesh-geocode/master/geojson/districts.geojson",
                geo_file, mode = "wb")
}

options(survey.lonely.psu = "adjust")
## Recent INLA versions accept `weights =` in inla() directly; the old
## inla.setOption(enable.inla.argument.weights = TRUE) is no longer needed.
set.seed(2025)

## ---- 1. Build the analysis data set -----------------------------------------
wm <- read_sav(file.path(data_dir, "wm.sav"))
hh <- read_sav(file.path(data_dir, "hh.sav"),
               col_select = c(HH1, HH2, HC1A, helevel))

num <- function(x) as.numeric(zap_labels(x))
chr <- function(x) trimws(as.character(zap_labels(x)))

d0 <- wm %>%
  left_join(hh, by = c("HH1", "HH2")) %>%
  filter(num(WM17) == 1, num(MSTATUS) == 1)          # completed interview, currently married
cat("Currently married women with completed interview:", nrow(d0), "\n")   # 52,461

## Outcome: current use of a modern method (MICS standard list CP4A..CP4K, incl. LAM).
## Pregnant women skip CP2 and are counted as non-users (standard mCPR denominator).
modern_cols <- paste0("CP4", LETTERS[1:11])
uses_modern <- Reduce(`|`, lapply(modern_cols, function(v) chr(d0[[v]]) %in% substr(v, 4, 4)))
d0$modern <- as.integer(num(d0$CP2) %in% 1 & uses_modern)
d0$anyuse <- as.integer(num(d0$CP2) %in% 1)

w <- num(d0$wmweight)
cat(sprintf("Weighted CPR any method: %.1f%%  modern: %.1f%%\n",
            100 * sum(w * d0$anyuse) / sum(w), 100 * sum(w * d0$modern) / sum(w)))   # 58.2 / 54.6

edu_map <- function(x) {
  x <- num(x)
  factor(case_when(x == 0 ~ "None/pre-primary", x == 1 ~ "Primary",
                   x %in% 2:3 ~ "Secondary", x %in% 4:5 ~ "Higher secondary+"),
         levels = c("None/pre-primary", "Primary", "Secondary", "Higher secondary+"))
}

afb_years <- ifelse(num(d0$CEB) > 0, (num(d0$WDOBFC) - num(d0$WDOB)) / 12, NA)

## Fertility desire: UN5 (pregnant women) or UN7 (non-pregnant women).
## [FIX 1] Women who are sterilized, or whose husband is, skip UN5/UN7.
## They are coded "wants no more" instead of being dropped as missing.
desire_raw <- ifelse(is.na(num(d0$UN7)), num(d0$UN5), num(d0$UN7))
sterilized <- chr(d0$CP4A) %in% "A" | chr(d0$CP4B) %in% "B"
desire_raw[sterilized] <- 2
cat("Sterilized (self or husband), coded 'Wants no more':", sum(sterilized), "\n")

dist_code <- num(d0$HH7A)
dist_code[dist_code == 16] <- 15                      # Chattogram City Corporation -> Chattogram
dist_code[dist_code %in% c(20, 25)] <- 26             # Dhaka North/South City Corp. -> Dhaka

d <- data.frame(
  modern   = d0$modern,
  w        = w,
  psu      = num(d0$PSU),
  stratum  = num(d0$stratum),
  age      = num(d0$WB4),
  agem     = num(d0$WAGEM),
  husage   = ifelse(num(d0$MA2) < 90, num(d0$MA2), NA),
  district_code = dist_code
)
d$agegrp    <- cut(d$age,    c(14, 19, 24, 29, 39, 49), labels = c("15-19", "20-24", "25-29", "30-39", "40-49"))
d$agemgrp   <- cut(d$agem,   c(0, 14, 17, 19, 24, 60),  labels = c("<15", "15-17", "18-19", "20-24", "25+"))
d$husagegrp <- cut(d$husage, c(0, 24, 29, 39, 49, 99),  labels = c("<25", "25-29", "30-39", "40-49", "50+"))
## Age at first birth. Women with no birth are put in the reference group (15-19)
## because a separate "no birth" level is (almost) collinear with "0 living children";
## the nchild = 0 coefficient absorbs them. The afbgrp odds ratios are therefore
## interpreted among women who have given birth.
d$afbgrp <- cut(afb_years, c(0, 14.999, 19.999, 24.999, 60), labels = c("<15", "15-19", "20-24", "25+"))
d$afbgrp_t1 <- factor(ifelse(num(d0$CEB) == 0, "No birth", as.character(d$afbgrp)),
                     levels = c("No birth", "<15", "15-19", "20-24", "25+"))   # for Table 1 only
d$afbgrp[num(d0$CEB) == 0] <- "15-19"
d$afbgrp <- relevel(d$afbgrp, ref = "15-19")
rel <- num(d0$HC1A)
d$religion  <- factor(case_when(rel == 1 ~ "Islam", rel == 2 ~ "Hinduism", rel %in% c(3, 4, 6, 7) ~ "Other"),
                      levels = c("Islam", "Hinduism", "Other"))
d$ethnic    <- factor(case_when(num(d0$ethnicity) == 1 ~ "Bengali", num(d0$ethnicity) == 6 ~ "Other"),
                      levels = c("Bengali", "Other"))
d$nchild    <- cut(num(d0$CSURV), c(-1, 0, 1, 2, 99), labels = c("0", "1", "2", "3+"))
d$desire    <- factor(case_when(desire_raw == 1 ~ "Wants more", desire_raw == 2 ~ "Wants no more",
                                desire_raw == 8 ~ "Undecided",  desire_raw == 3 ~ "Infecund"),
                      levels = c("Wants more", "Wants no more", "Undecided", "Infecund"))
d$residence <- factor(ifelse(num(d0$HH6) == 1, "Urban", "Rural"), levels = c("Rural", "Urban"))
d$wealth    <- factor(c("Poorest", "Second", "Middle", "Fourth", "Richest")[num(d0$windex5)],
                      levels = c("Poorest", "Second", "Middle", "Fourth", "Richest"))
d$educ      <- edu_map(d0$welevel)
d$hhheduc   <- edu_map(d0$helevel)       # proxy for husband's education (not in MICS); see limitations
d$mobile    <- factor(case_when(num(d0$IC1) == 1 ~ "Yes", num(d0$IC1) == 2 ~ "No"), levels = c("No", "Yes"))
ic11 <- num(d0$IC11)                     # NA = never used internet (skipped) -> "No"
d$internet  <- factor(ifelse(ic11 %in% 1:3, "Yes", "No"), levels = c("No", "Yes"))
d$internet[ic11 %in% 9] <- NA
d$division  <- factor(c(`10` = "Barishal", `20` = "Chattogram", `30` = "Dhaka", `40` = "Khulna",
                        `45` = "Mymensingh", `50` = "Rajshahi", `55` = "Rangpur", `60` = "Sylhet")[as.character(num(d0$HH7))])
d$division  <- relevel(d$division, ref = "Dhaka")

## ---- 2. Table 1 (all 52,461 currently married women) ------------------------
t1_vars <- c(agegrp = "Age (years)", agemgrp = "Age at first marriage",
             afbgrp_t1 = "Age at first birth", husagegrp = "Husband's age",
             religion = "Religion (household head)", ethnic = "Ethnicity (household head)",
             nchild = "Number of living children", desire = "Desire for more children",
             residence = "Residence", wealth = "Wealth quintile", educ = "Woman's education",
             hhheduc = "Household head's education", mobile = "Owns a mobile phone",
             internet = "Used internet (last 3 months)", division = "Division")
W <- sum(d$w)
table1 <- do.call(rbind, lapply(names(t1_vars), function(v) {
  rbind(data.frame(Variable = t1_vars[[v]], n = NA, pct = NA, mCPR = NA),
        d %>% filter(!is.na(.data[[v]])) %>% group_by(level = .data[[v]]) %>%
          summarise(n = n(), pct = round(100 * sum(w) / W, 1),
                    mCPR = round(100 * sum(w * modern) / sum(w), 1), .groups = "drop") %>%
          transmute(Variable = paste0("  ", level), n, pct, mCPR))
}))
table1 <- rbind(table1, data.frame(Variable = "Total", n = nrow(d), pct = 100,
                                   mCPR = round(100 * sum(d$w * d$modern) / W, 1)))
write.csv(table1, file.path(out_dir, "table1_descriptives.csv"), row.names = FALSE)

## Analysis sample: complete cases on everything used in any model
model_vars <- c("modern", "w", "psu", "stratum", "age", "agem", "husage", "district_code",
                "agegrp", "agemgrp", "afbgrp", "husagegrp", "religion", "ethnic", "nchild",
                "desire", "residence", "wealth", "educ", "hhheduc", "mobile", "internet", "division")
in_sample <- complete.cases(d[, model_vars])
if (exclude_infecund) in_sample <- in_sample & d$desire != "Infecund"
da <- droplevels(d[in_sample, ])
da$wn <- da$w / mean(da$w)                 # normalised weights (sum to n)
cat("Analysis sample:", nrow(da), " (dropped:", nrow(d) - nrow(da), ")\n")
cat(sprintf("Weighted mCPR, full: %.1f%%  analysis sample: %.1f%%\n",
            100 * sum(d$w * d$modern) / sum(d$w), 100 * sum(da$w * da$modern) / sum(da$w)))

## [ADD 5] Collinearity among the age variables
## (woman's age - age at marriage = marriage duration; husband's age tracks woman's age)
age_mat <- data.frame(age = da$age, agem = da$agem, husage = da$husage,
                      duration = da$age - da$agem, nchild = as.numeric(da$nchild))
cat("\nCorrelations among age variables:\n"); print(round(cor(age_mat), 2))
vif_simple <- sapply(c("age", "agem", "husage"), function(v) {
  others <- setdiff(c("age", "agem", "husage", "nchild"), v)
  1 / (1 - summary(lm(reformulate(others, v), data = age_mat))$r.squared)
})
cat("VIF (ages + number of children):\n"); print(round(vif_simple, 2))

## ---- 3. Survey-weighted logistic regression (six nested models) ------------
fert <- c("afbgrp", "nchild", "desire")
cult <- c("religion", "ethnic")
ict  <- c("mobile", "internet")
ses  <- c("residence", "wealth", "educ", "hhheduc")
logit_terms <- list(
  `1` = "division",
  `2` = c("division", "agegrp"),
  `3` = c("division", "agegrp", "agemgrp", "husagegrp", fert),
  `4` = c("division", "agegrp", "agemgrp", "husagegrp", fert, cult),
  `5` = c("division", "agegrp", "agemgrp", "husagegrp", fert, cult, ict),
  `6` = c("division", "agegrp", "agemgrp", "husagegrp", fert, cult, ict, ses)
)

## [FIX 2] Design on the full data, then subset to the analysis sample
des_full <- svydesign(ids = ~psu, strata = ~stratum, weights = ~w, nest = TRUE, data = d)
des <- subset(des_full, in_sample)
des <- update(des, desire = droplevels(desire))   # matters only if exclude_infecund = TRUE

## Weighted deviance used for the fit comparison (same scale for all three methods)
wdev <- function(eta, y, w) -2 * sum(w * (y * eta - log1p(exp(eta))))

logit_fit <- do.call(rbind, lapply(names(logit_terms), function(m) {
  f <- reformulate(logit_terms[[m]], response = "modern")
  g <- suppressWarnings(glm(f, family = binomial, data = da, weights = wn))
  k <- length(coef(g))
  dev <- wdev(predict(g, type = "link"), da$modern, da$wn)
  data.frame(model = as.integer(m), GLM_k = k, GLM_deviance = round(dev, 1),
             GLM_AIC = round(dev + 2 * k, 1))
}))
print(logit_fit)

svy6 <- svyglm(reformulate(logit_terms[["6"]], response = "modern"), design = des, family = quasibinomial())
ci <- confint(svy6, ddf = degf(des))
table3_logit <- data.frame(term = names(coef(svy6)), aOR = exp(coef(svy6)),
                           lo = exp(ci[, 1]), hi = exp(ci[, 2]),
                           p = summary(svy6)$coefficients[, 4])
write.csv(data.frame(term = table3_logit$term, round(table3_logit[, -1], 3)),
          file.path(out_dir, "table3_logistic_aOR.csv"), row.names = FALSE)

## ---- 4. District map and adjacency -------------------------------------------
geo <- st_read(geo_file, quiet = TRUE)
xwalk <- c(Barisal = "BARISHAL", Bogra = "BOGURA", Brahamanbaria = "BRAHMANBARIA",
           Chittagong = "CHATTOGRAM", Comilla = "CUMILLA", Jessore = "JASHORE",
           Maulvibazar = "MOULVIBAZAR", Nawabganj = "CHAPAINABABGANJ")
geo$mics_name <- ifelse(geo$ADM2_EN %in% names(xwalk), xwalk[geo$ADM2_EN], toupper(geo$ADM2_EN))
lab <- attr(wm$HH7A, "labels")
geo$district_code <- unname(lab[match(geo$mics_name, names(lab))])
stopifnot(!anyNA(geo$district_code), nrow(geo) == 64)
geo <- geo[order(geo$district_code), ]
geo$dist_id <- seq_len(nrow(geo))

nb <- poly2nb(geo, queen = TRUE)             # no islands expected
stopifnot(all(card(nb) > 0))
nb2INLA(file.path(out_dir, "bgd_districts.graph"), nb)
graph <- inla.read.graph(file.path(out_dir, "bgd_districts.graph"))
da$dist_id <- geo$dist_id[match(da$district_code, geo$district_code)]
stopifnot(!anyNA(da$dist_id), length(unique(da$dist_id)) == 64)

## Ages clipped to ranges with enough data (used by both GAM and STAR)
da$age_s    <- pmin(pmax(da$age,    15), 49)
da$agem_s   <- pmin(pmax(da$agem,   10), 35)
da$husage_s <- pmin(pmax(da$husage, 18), 75)

## ---- 5. Frequentist GAM with the same structure as STAR [FIX 3] -------------
## District effect: Gaussian Markov random field over the same adjacency graph
## (the frequentist analogue of the structured ICAR part of BYM2).
## Smooths: penalised thin-plate splines (analogue of RW2 / P-splines).
nb_list <- lapply(seq_along(nb), function(i) as.integer(nb[[i]]))
names(nb_list) <- as.character(seq_along(nb))
da$dist_f <- factor(da$dist_id, levels = seq_along(nb))

g_sp   <- "s(dist_f, bs = 'mrf', xt = list(nb = nb_list))"
g_age  <- "s(age_s, k = 10)"
g_agem <- "s(agem_s, k = 10)"
g_hus  <- "s(husage_s, k = 10)"
gam_terms <- list(
  `1` = c(g_sp),
  `2` = c(g_sp, g_age),
  `3` = c(g_sp, g_age, g_agem, g_hus, fert),
  `4` = c(g_sp, g_age, g_agem, g_hus, fert, cult),
  `5` = c(g_sp, g_age, g_agem, g_hus, fert, cult, ict),
  `6` = c(g_sp, g_age, g_agem, g_hus, fert, cult, ict, ses)
)
gam_fits <- list()
gam_fit <- do.call(rbind, lapply(names(gam_terms), function(m) {
  f <- as.formula(paste("modern ~", paste(gam_terms[[m]], collapse = " + ")))
  g <- suppressWarnings(bam(f, family = binomial, data = da, weights = wn, method = "fREML"))
  gam_fits[[m]] <<- g
  edf <- sum(g$edf)
  dev <- wdev(predict(g, type = "link"), da$modern, da$wn)
  cat("GAM model", m, "AIC", round(dev + 2 * edf, 1), "\n")
  data.frame(model = as.integer(m), GAM_edf = round(edf, 1), GAM_deviance = round(dev, 1),
             GAM_AIC = round(dev + 2 * edf, 1))
}))

## ---- 6. Bayesian STAR models (INLA) -----------------------------------------
## Smooth terms: second-order random walks (RW2) on integer ages, the discrete
## analogue of cubic P-splines with RW2 penalty in the original paper.
## Spatial term: BYM2 (structured ICAR + unstructured iid) over 64 districts.
## NOTE: with sampling weights the likelihood is a pseudo-likelihood, so these
## are pseudo-posteriors and AIC/DIC are approximate.
pc_sd <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
sp  <- "f(dist_id, model = 'bym2', graph = graph, scale.model = TRUE, constr = TRUE,
          hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01)),
                       phi  = list(prior = 'pc', param = c(0.5, 0.5))))"
s_age  <- "f(age_s,    model = 'rw2', scale.model = TRUE, constr = TRUE, hyper = pc_sd)"
s_agem <- "f(agem_s,   model = 'rw2', scale.model = TRUE, constr = TRUE, hyper = pc_sd)"
s_hus  <- "f(husage_s, model = 'rw2', scale.model = TRUE, constr = TRUE, hyper = pc_sd)"
s_psu  <- "f(psu, model = 'iid', hyper = pc_sd)"              # cluster effect [FIX 4]
star_terms <- list(
  `1` = c(sp),
  `2` = c(sp, s_age),
  `3` = c(sp, s_age, s_agem, s_hus, fert),
  `4` = c(sp, s_age, s_agem, s_hus, fert, cult),
  `5` = c(sp, s_age, s_agem, s_hus, fert, cult, ict),
  `6` = c(sp, s_age, s_agem, s_hus, fert, cult, ict, ses)
)

## DIC on the same weighted deviance scale:
## Dbar = mean over posterior samples of weighted deviance; pD = Dbar - D(posterior mean)
weighted_dic <- function(fit, y, w, n_samp = 500) {
  n <- length(y)
  s <- inla.posterior.sample(n_samp, fit, selection = list(Predictor = 0), num.threads = "4:1")
  devs <- vapply(s, function(x) wdev(x$latent[seq_len(n)], y, w), numeric(1))
  dhat <- wdev(fit$summary.linear.predictor$mean[seq_len(n)], y, w)
  c(Dbar = mean(devs), pD = mean(devs) - dhat, DIC = 2 * mean(devs) - dhat)
}

fit_star <- function(terms) {
  f <- as.formula(paste("modern ~", paste(terms, collapse = " + ")))
  inla(f, family = "binomial", Ntrials = 1, data = da, weights = da$wn,
       control.fixed = list(mean = 0, prec = 1 / 100),     # N(0, 10^2) on coefficients
       control.compute = list(config = TRUE, dic = TRUE, waic = TRUE),
       control.predictor = list(compute = TRUE),
       num.threads = "4:1")
}

## [ADD 7] Basic numerical checks on an INLA fit
check_inla <- function(fit, label) {
  mode_status <- if (is.null(fit$mode$mode.status)) NA else fit$mode$mode.status
  cat(sprintf("  [%s] ok = %s, mode.status = %s (0 is good)\n",
              label, isTRUE(fit$ok), mode_status))
  if (!isTRUE(fit$ok) || !identical(as.numeric(mode_status), 0))
    warning("INLA fit '", label, "' may not have converged: rerun with ",
            "control.inla = list(int.strategy = 'grid') or control.mode = list(restart = TRUE)")
}

star_fits <- list()
star_fit <- do.call(rbind, lapply(names(star_terms), function(m) {
  fit <- fit_star(star_terms[[m]])
  check_inla(fit, paste("STAR model", m))
  star_fits[[m]] <<- fit
  dic <- weighted_dic(fit, da$modern, da$wn)
  cat("STAR model", m, "DIC", round(dic["DIC"], 1), "\n")
  data.frame(model = as.integer(m), STAR_Dbar = round(dic["Dbar"], 1), STAR_pD = round(dic["pD"], 1),
             STAR_DIC = round(dic["DIC"], 1), WAIC = round(fit$waic$waic, 1))
}))

table2 <- Reduce(function(a, b) merge(a, b, by = "model"), list(logit_fit, gam_fit, star_fit))
table2$Adds <- c("Spatial/region only", "+ age", "+ marriage & fertility",
                 "+ religion & ethnicity", "+ mobile & internet", "+ socioeconomic")[table2$model]
## Two separate comparisons:
##   GLM_AIC - GAM_AIC : gain from 64 districts + smooth ages (model structure)
##   GAM_AIC - STAR_DIC: Bayesian vs frequentist estimation of the SAME structure
table2$Structure_gain <- table2$GLM_AIC - table2$GAM_AIC
table2$Bayes_vs_freq  <- table2$GAM_AIC - table2$STAR_DIC
table2 <- table2[, c("model", "Adds", "GLM_k", "GLM_deviance", "GLM_AIC",
                     "GAM_edf", "GAM_deviance", "GAM_AIC",
                     "STAR_Dbar", "STAR_pD", "STAR_DIC", "WAIC",
                     "Structure_gain", "Bayes_vs_freq")]
print(table2)
write.csv(table2, file.path(out_dir, "table2_model_fit.csv"), row.names = FALSE)

## ---- 7. Final STAR model with cluster effect [FIX 4] -------------------------
## Model 6 + PSU iid random effect. Used for inference only (Table 3, map, curves);
## its DIC is not comparable with Table 2 because it has an extra random effect.
cat("Clusters in analysis sample:", length(unique(da$psu)), "\n")
fit_final <- fit_star(c(star_terms[["6"]], s_psu))
check_inla(fit_final, "STAR final (model 6 + PSU)")
dic_final <- weighted_dic(fit_final, da$modern, da$wn)
cat("Final model weighted DIC:", round(dic_final["DIC"], 1), "\n")
print(fit_final$summary.hyperpar)
write.csv(round(fit_final$summary.hyperpar, 4), file.path(out_dir, "final_model_hyperparameters.csv"))

fx <- fit_final$summary.fixed
table3_star <- data.frame(term = rownames(fx), post_mean = fx$mean, POR = exp(fx$mean),
                          lo = exp(fx$`0.025quant`), hi = exp(fx$`0.975quant`))
table3 <- merge(table3_logit, table3_star, by = "term", all = TRUE, suffixes = c("_logit", "_star"))
num_cols <- sapply(table3, is.numeric)
table3[num_cols] <- lapply(table3[num_cols], round, 3)
write.csv(table3, file.path(out_dir, "table3_odds_ratios.csv"), row.names = FALSE)

## ---- 8. Figures -------------------------------------------------------------------
## District effects: first 64 rows of the bym2 random effect are the total effect (u + v)
re <- fit_final$summary.random$dist_id[1:64, ]
geo$POR <- exp(re$mean)
geo$lo  <- exp(re$`0.025quant`)
geo$hi  <- exp(re$`0.975quant`)
geo$sig <- geo$lo > 1 | geo$hi < 1
write.csv(st_drop_geometry(geo)[order(geo$POR), c("district_code", "ADM2_EN", "ADM1_EN", "POR", "lo", "hi")],
          file.path(out_dir, "district_spatial_effects.csv"), row.names = FALSE)
cat("Districts lower than expected:", sum(geo$hi < 1), " higher:", sum(geo$lo > 1), "\n")

lim <- max(abs(log(geo$POR)))
p_map <- ggplot(geo) +
  geom_sf(aes(fill = log(POR)), colour = "#fcfcfb", linewidth = 0.3) +
  geom_sf(data = geo[geo$sig, ], fill = NA, colour = "#1a1a19", linewidth = 0.6) +
  scale_fill_gradient2(low = "#e34948", mid = "#f0efec", high = "#2a78d6", midpoint = 0,
                       limits = c(-lim, lim), breaks = log(c(0.5, 0.75, 1, 1.5, 2)),
                       labels = c("0.5", "0.75", "1", "1.5", "2"), name = "Posterior\nodds ratio") +
  labs(title = "District effects on modern contraceptive use",
       subtitle = "Adjusted for individual, household and cluster factors",
       caption = "Bold outline: 95% credible interval excludes 1. Blue = higher use than expected, red = lower.") +
  theme_void(base_size = 11) +
  theme(plot.background = element_rect(fill = "#fcfcfb", colour = NA))
ggsave(file.path(out_dir, "fig_district_map.png"), p_map, width = 6.2, height = 7.6, dpi = 200)

smooth_labels <- c(age_s = "Woman's age (years)", agem_s = "Age at first marriage (years)",
                   husage_s = "Husband's age (years)")
smooth_df <- do.call(rbind, lapply(names(smooth_labels), function(v) {
  r <- fit_final$summary.random[[v]]
  data.frame(term = smooth_labels[[v]], x = r$ID, mean = r$mean,
             lo = r$`0.025quant`, hi = r$`0.975quant`)
}))
smooth_df$term <- factor(smooth_df$term, levels = smooth_labels)
write.csv(smooth_df, file.path(out_dir, "nonlinear_effects.csv"), row.names = FALSE)
p_smooth <- ggplot(smooth_df, aes(x, mean)) +
  geom_hline(yintercept = 0, colour = "#8a8a85", linewidth = 0.4) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#2a78d6", alpha = 0.18) +
  geom_line(colour = "#2a78d6", linewidth = 1) +
  facet_wrap(~term, scales = "free_x", strip.position = "bottom") +
  labs(x = NULL, y = "Effect on log-odds (centred)",
       title = "Nonlinear effects (posterior mean, 95% credible band)",
       caption = "Each curve is conditional on all other covariates, including number of children and fertility desire.") +
  theme_minimal(base_size = 11) +
  theme(strip.placement = "outside", panel.grid.minor = element_blank(),
        plot.background = element_rect(fill = "#fcfcfb", colour = NA))
ggsave(file.path(out_dir, "fig_nonlinear_effects.png"), p_smooth, width = 12, height = 3.6, dpi = 200)

save(da, logit_fit, gam_fit, table2, table3, star_fits, fit_final, gam_fits,
     file = file.path(out_dir, "mics_star_results.RData"))
cat("Done. Outputs in", out_dir, "\n")
