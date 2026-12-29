## =============================================================================
## ADD-ON ANALYSES for 01_main_analysis.R  (focus: nonlinear effects)
##
## Run AFTER the main script, in the same R session. If the main-script objects
## are not in memory, this file sources the main script first (slow).
##
## Sections (switch on/off below)
##   A. Sensitivity analyses of the final Bayesian model
##        A1 exclude women who say they cannot get pregnant
##        A2 drop husband's age (age collinearity)
##        A3 outcome = ANY method (modern + traditional)
##        A4 unweighted model
##   B. Method mix by wealth, internet use and division (descriptive)
##   D. Interaction smooths
##        D1 woman's age curve separately for urban and rural women (INLA)
##        D2 2-D surface of woman's age x age at first marriage (mgcv)
##   G. Nonlinearity
##        G1 linearity tests: is each smooth better than a straight line?
##        G2 wealth score and number of living children as smooth curves
##   F. Summary table of model fit (DIC) for all add-on models
##
## Outputs go to results/addons/
## =============================================================================

## ---- 0. Setup -------------------------------------------------------------------
main_script <- "R/01_main_analysis.R"
needed <- c("d0", "da", "in_sample", "geo", "graph", "fit_final", "gam_fits",
            "star_terms", "s_age", "s_agem", "s_hus", "s_psu", "pc_sd", "wdev", "gam_fit")
if (!all(sapply(needed, exists))) {
  message("Main-script objects not found: running ", main_script, " first ...")
  source(main_script)
}

library(dplyr)
library(ggplot2)
library(mgcv)
library(INLA)

run_A <- TRUE    # sensitivity analyses          (4 INLA fits)
run_B <- TRUE    # method mix tables             (fast)
run_D <- TRUE    # interaction smooths           (1 INLA fit + 1 mgcv fit)
run_G <- TRUE    # linearity tests + new smooths (4 INLA fits + 3 mgcv fits)

add_dir <- file.path(out_dir, "addons")
dir.create(add_dir, showWarnings = FALSE, recursive = TRUE)

## Run each section safely: an error in one section does not stop the others
run_section <- function(name, expr) {
  cat("\n================ ", name, " ================\n")
  t0 <- Sys.time()
  res <- tryCatch(expr, error = function(e) {
    message("  !! Section '", name, "' failed: ", conditionMessage(e)); NULL })
  cat(sprintf("  (%s finished in %.1f min)\n", name,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(res)
}

## ---- 0a. Helper functions ------------------------------------------------------
## Fit an INLA binomial model on any data set / response
fit_inla <- function(terms, data, response = "modern") {
  f <- as.formula(paste(response, "~", paste(terms, collapse = " + ")))
  inla(f, family = "binomial", Ntrials = 1, data = data, weights = data$wn,
       control.fixed = list(mean = 0, prec = 1 / 100),
       control.compute = list(config = TRUE, dic = TRUE, waic = TRUE),
       control.predictor = list(compute = TRUE),
       num.threads = "4:1")
}

## Weighted DIC with a fixed seed, so numbers are identical on every run
weighted_dic_seed <- function(fit, y, w, n_samp = 500) {
  n <- length(y)
  s <- inla.posterior.sample(n_samp, fit, selection = list(Predictor = 0),
                             seed = 2025, num.threads = "1:1")
  devs <- vapply(s, function(x) wdev(x$latent[seq_len(n)], y, w), numeric(1))
  dhat <- wdev(fit$summary.linear.predictor$mean[seq_len(n)], y, w)
  c(Dbar = mean(devs), pD = mean(devs) - dhat, DIC = 2 * mean(devs) - dhat)
}

## Weighted AIC for an mgcv fit (same scale as Table 2)
gam_aic <- function(g) wdev(predict(g, type = "link"), da$modern, da$wn) + 2 * sum(g$edf)

## Posterior odds ratio table from an INLA fit
por_table <- function(fit, label) {
  fx <- fit$summary.fixed
  data.frame(model = label, term = rownames(fx),
             POR = exp(fx$mean), lo = exp(fx$`0.025quant`), hi = exp(fx$`0.975quant`),
             row.names = NULL)
}

## Store a DIC result in the global dic_store list (works from any section)
store_dic <- function(name, value) {
  tmp <- get("dic_store", envir = .GlobalEnv)
  tmp[[name]] <- value
  assign("dic_store", tmp, envir = .GlobalEnv)
}

fmt_or <- function(est, lo, hi) sprintf("%.2f (%.2f-%.2f)", est, lo, hi)

## Smooth-curve data frame from an INLA random effect
curve_df <- function(fit, term, label) {
  r <- fit$summary.random[[term]]
  data.frame(model = label, x = r$ID, mean = r$mean, lo = r$`0.025quant`, hi = r$`0.975quant`)
}

## Key terms reported in comparison tables
key_terms <- c("nchild1", "nchild2", "nchild3+", "desireWants no more", "desireInfecund",
               "religionHinduism", "residenceUrban", "wealthMiddle", "wealthFourth",
               "wealthRichest", "mobileYes", "internetYes", "educHigher secondary+",
               "hhheducHigher secondary+")

final_terms <- c(star_terms[["6"]], s_psu)

## Fixed-seed DIC of the main final model (reference for all comparisons)
dic_store <- list()
dic_store[["Main final model (model 6 + cluster)"]] <-
  weighted_dic_seed(fit_final, da$modern, da$wn)

## ---- Method type (used in B) and any-method outcome (used in A3) ---------------
## Hierarchy when several methods are reported: permanent > long-acting > short-acting > traditional
has <- function(letter) chr(d0[[paste0("CP4", letter)]]) %in% letter
using <- num(d0$CP2) %in% 1
mtype_all <- case_when(
  using & (has("A") | has("B") | has("C") | has("E"))                   ~ "Long-acting/permanent",
  using & (has("D") | has("F") | has("G") | has("H") | has("I") |
           has("J") | has("K"))                                         ~ "Short-acting modern",
  using & (has("L") | has("M") | has("X"))                              ~ "Traditional",
  TRUE                                                                  ~ "No method")
mtype_levels <- c("No method", "Traditional", "Short-acting modern", "Long-acting/permanent")
da$mtype  <- factor(mtype_all[in_sample], levels = mtype_levels)
da$anyuse <- as.integer(d0$anyuse[in_sample])
stopifnot(nrow(da) == sum(in_sample))
cat("Method type (unweighted counts):\n"); print(table(da$mtype))

## =============================================================================
## A. Sensitivity analyses
## =============================================================================
if (run_A) run_section("A. Sensitivity analyses", {

  ## A1: exclude women who say they cannot get pregnant
  da_A1 <- droplevels(subset(da, desire != "Infecund"))
  da_A1$wn <- da_A1$w / mean(da_A1$w)
  fit_A1 <- fit_inla(final_terms, da_A1)

  ## A2: drop husband's age
  fit_A2 <- fit_inla(setdiff(final_terms, s_hus), da)

  ## A3: outcome = any method
  fit_A3 <- fit_inla(final_terms, da, response = "anyuse")

  ## A4: unweighted
  da_A4 <- da; da_A4$wn <- 1
  fit_A4 <- fit_inla(final_terms, da_A4)

  sens <- rbind(por_table(fit_final, "Main"),
                por_table(fit_A1, "A1 Excl. infecund"),
                por_table(fit_A2, "A2 No husband's age"),
                por_table(fit_A3, "A3 Any method"),
                por_table(fit_A4, "A4 Unweighted"))
  sens <- sens[sens$term %in% key_terms, ]
  sens$OR_CrI <- fmt_or(sens$POR, sens$lo, sens$hi)
  sens_wide <- reshape(sens[, c("model", "term", "OR_CrI")], idvar = "term",
                       timevar = "model", direction = "wide")
  names(sens_wide) <- sub("^OR_CrI\\.", "", names(sens_wide))
  sens_wide <- sens_wide[match(intersect(key_terms, sens_wide$term), sens_wide$term), ]
  print(sens_wide, row.names = FALSE)
  write.csv(sens_wide, file.path(add_dir, "A_sensitivity_odds_ratios.csv"), row.names = FALSE)

  ## Woman's age curve: main vs sensitivity models
  cur <- rbind(curve_df(fit_final, "age_s", "Main"),
               curve_df(fit_A1, "age_s", "A1 Excl. infecund"),
               curve_df(fit_A2, "age_s", "A2 No husband's age"),
               curve_df(fit_A3, "age_s", "A3 Any method"))
  write.csv(cur, file.path(add_dir, "A_age_curves.csv"), row.names = FALSE)
  p <- ggplot(cur, aes(x, mean, colour = model, fill = model)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.10, colour = NA) +
    geom_line(linewidth = 0.9) +
    labs(x = "Woman's age (years)", y = "Effect on log-odds (centred)", colour = NULL, fill = NULL,
         title = "Sensitivity of the woman's-age effect") +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")
  ggsave(file.path(add_dir, "A_age_curve_sensitivity.png"), p, width = 7, height = 4.5, dpi = 200)

  store_dic("A2 No husband's age", weighted_dic_seed(fit_A2, da$modern, da$wn))
  assign("sens_fits", list(A1 = fit_A1, A2 = fit_A2, A3 = fit_A3, A4 = fit_A4), envir = .GlobalEnv)
})

## =============================================================================
## B. Method mix (descriptive, weighted)
## =============================================================================
if (run_B) run_section("B. Method mix", {
  mix_by <- function(var) {
    da %>% group_by(group = .data[[var]], mtype) %>%
      summarise(w = sum(w), n = n(), .groups = "drop_last") %>%
      mutate(pct = round(100 * w / sum(w), 1)) %>% ungroup() %>%
      transmute(variable = var, group, mtype, n, pct)
  }
  mix <- bind_rows(mix_by("wealth"), mix_by("internet"), mix_by("mobile"),
                   mix_by("residence"), mix_by("division"))
  mix$group <- as.character(mix$group)
  mix_wide <- reshape(as.data.frame(mix[, c("variable", "group", "mtype", "pct")]),
                      idvar = c("variable", "group"), timevar = "mtype", direction = "wide")
  names(mix_wide) <- sub("^pct\\.", "", names(mix_wide))
  mix_wide$`Any method` <- round(100 - mix_wide$`No method`, 1)
  mix_wide$`Any modern` <- round(mix_wide$`Short-acting modern` + mix_wide$`Long-acting/permanent`, 1)
  print(mix_wide, row.names = FALSE)
  write.csv(mix_wide, file.path(add_dir, "B_method_mix.csv"), row.names = FALSE)

  for (v in c("wealth", "division")) {
    dd <- mix[mix$variable == v, ]
    dd$mtype <- factor(dd$mtype, levels = rev(mtype_levels))
    if (v == "wealth") dd$group <- factor(dd$group, levels = levels(da$wealth))
    p <- ggplot(dd, aes(group, pct, fill = mtype)) +
      geom_col(width = 0.7) +
      scale_fill_manual(values = c("No method" = "#d9d9d6", "Traditional" = "#e3a948",
                                   "Short-acting modern" = "#6da7e3",
                                   "Long-acting/permanent" = "#1f5fae")) +
      labs(x = NULL, y = "Weighted %", fill = NULL,
           title = paste("Contraceptive method mix by", v)) +
      theme_minimal(base_size = 11) + theme(legend.position = "bottom")
    ggsave(file.path(add_dir, paste0("B_method_mix_", v, ".png")), p, width = 8, height = 4.8, dpi = 200)
  }
})

## =============================================================================
## D. Interaction smooths
## =============================================================================
if (run_D) run_section("D. Interaction smooths", {

  ## D1: separate RW2 age curves for urban and rural women (INLA)
  da_D <- da
  da_D$age_urban <- ifelse(da_D$residence == "Urban", da_D$age_s, NA)
  da_D$age_rural <- ifelse(da_D$residence == "Rural", da_D$age_s, NA)
  s_age_u <- "f(age_urban, model = 'rw2', scale.model = TRUE, constr = TRUE, hyper = pc_sd)"
  s_age_r <- "f(age_rural, model = 'rw2', scale.model = TRUE, constr = TRUE, hyper = pc_sd)"
  terms_D1 <- c(setdiff(final_terms, s_age), s_age_u, s_age_r)
  fit_D1 <- fit_inla(terms_D1, da_D)
  cu <- rbind(curve_df(fit_D1, "age_urban", "Urban"), curve_df(fit_D1, "age_rural", "Rural"))
  write.csv(cu, file.path(add_dir, "D1_age_by_residence.csv"), row.names = FALSE)
  p <- ggplot(cu, aes(x, mean, colour = model, fill = model)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 1) +
    scale_colour_manual(values = c(Urban = "#2a78d6", Rural = "#e3a948")) +
    scale_fill_manual(values = c(Urban = "#2a78d6", Rural = "#e3a948")) +
    labs(x = "Woman's age (years)", y = "Effect on log-odds (centred)", colour = NULL, fill = NULL,
         title = "Woman's-age effect by place of residence") +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")
  ggsave(file.path(add_dir, "D1_age_by_residence.png"), p, width = 7, height = 4.5, dpi = 200)
  store_dic("D1 Age curve by residence", weighted_dic_seed(fit_D1, da$modern, da$wn))

  ## D2: 2-D tensor surface of woman's age x age at first marriage (mgcv),
  ## compared with GAM model 6 (separate smooths)
  f_D2 <- as.formula(paste("modern ~ te(age_s, agem_s) + s(husage_s, k = 10) +", g_sp, "+",
                           paste(c(fert, cult, ict, ses), collapse = " + ")))
  g_D2 <- suppressWarnings(bam(f_D2, family = binomial, data = da, weights = wn, method = "fREML"))
  aic_D2 <- gam_aic(g_D2)
  cat(sprintf("  GAM model 6 AIC = %.1f ; with te(age, age at marriage) AIC = %.1f\n",
              gam_fit$GAM_AIC[gam_fit$model == 6], aic_D2))
  write.csv(data.frame(model = c("GAM model 6 (separate smooths)", "GAM with te(age, age at marriage)"),
                       AIC = round(c(gam_fit$GAM_AIC[gam_fit$model == 6], aic_D2), 1)),
            file.path(add_dir, "D2_tensor_surface_AIC.csv"), row.names = FALSE)
  png(file.path(add_dir, "D2_age_x_agemarriage_surface.png"), width = 1400, height = 1200, res = 200)
  vis.gam(g_D2, view = c("age_s", "agem_s"), plot.type = "contour", type = "link",
          color = "topo", main = "Log-odds surface: woman's age x age at first marriage",
          xlab = "Woman's age (years)", ylab = "Age at first marriage (years)", too.far = 0.1)
  dev.off()
  assign("interaction_fits", list(D1 = fit_D1, D2 = g_D2), envir = .GlobalEnv)
})

## =============================================================================
## G. Nonlinearity
## =============================================================================
if (run_G) run_section("G. Nonlinearity", {

  ## ---- G1. Linearity tests ------------------------------------------------------
  ## (i) mgcv: effective degrees of freedom (edf = 1 means a straight line) and
  ##     the approximate test of each smooth, from GAM model 6
  st <- summary(gam_fits[["6"]])$s.table
  st <- st[grepl("age", rownames(st)), , drop = FALSE]
  g1_mgcv <- data.frame(term = rownames(st), edf = round(st[, "edf"], 2),
                        chi_sq = round(st[, "Chi.sq"], 1), p_value = signif(st[, "p-value"], 3),
                        row.names = NULL)

  ## (ii) Replace each smooth with a straight line and compare fit
  ##      Positive delta = the smooth (nonlinear) version fits better.
  smooth_info <- list(
    age_s    = list(inla = s_age,  gam = "s(age_s, k = 10)",    label = "Woman's age"),
    agem_s   = list(inla = s_agem, gam = "s(agem_s, k = 10)",   label = "Age at first marriage"),
    husage_s = list(inla = s_hus,  gam = "s(husage_s, k = 10)", label = "Husband's age"))

  gam6_terms <- c(g_sp, "s(age_s, k = 10)", "s(agem_s, k = 10)", "s(husage_s, k = 10)",
                  fert, cult, ict, ses)
  aic_gam6 <- gam_fit$GAM_AIC[gam_fit$model == 6]
  dic_main <- dic_store[["Main final model (model 6 + cluster)"]]["DIC"]

  lin_tab <- do.call(rbind, lapply(names(smooth_info), function(v) {
    si <- smooth_info[[v]]
    ## mgcv: smooth -> linear
    f_lin <- as.formula(paste("modern ~", paste(sub(si$gam, v, gam6_terms, fixed = TRUE),
                                                collapse = " + ")))
    g_lin <- suppressWarnings(bam(f_lin, family = binomial, data = da, weights = wn, method = "fREML"))
    aic_lin <- gam_aic(g_lin)
    ## INLA: RW2 -> linear fixed effect
    fit_lin <- fit_inla(c(setdiff(final_terms, si$inla), v), da)
    dic_all <- weighted_dic_seed(fit_lin, da$modern, da$wn)
    dic_lin <- dic_all["DIC"]
    store_dic(paste("G1 Linear", si$label), dic_all)
    data.frame(term = si$label,
               GAM_AIC_linear = round(aic_lin, 1), GAM_AIC_smooth = round(aic_gam6, 1),
               delta_AIC = round(aic_lin - aic_gam6, 1),
               STAR_DIC_linear = round(dic_lin, 1), STAR_DIC_smooth = round(dic_main, 1),
               delta_DIC = round(dic_lin - dic_main, 1))
  }))
  cat("  mgcv smooth terms (edf > 1 and small p = nonlinear):\n"); print(g1_mgcv, row.names = FALSE)
  cat("  Linear vs smooth (delta > ~3 means the nonlinear curve fits better):\n"); print(lin_tab, row.names = FALSE)
  write.csv(g1_mgcv, file.path(add_dir, "G1_mgcv_smooth_terms.csv"), row.names = FALSE)
  write.csv(lin_tab, file.path(add_dir, "G1_linear_vs_smooth.csv"), row.names = FALSE)

  ## ---- G2. Wealth score and number of living children as smooth curves -----------
  ## Continuous wealth index score (wscore) grouped into 25 quantile bins for RW2;
  ## number of living children capped at 6 (6+).
  da_G <- da
  da_G$wscore   <- num(d0$wscore)[in_sample]
  da_G$wscore_g <- inla.group(da_G$wscore, n = 25, method = "quantile")
  da_G$nchild_s <- pmin(num(d0$CSURV)[in_sample], 6)
  s_wealth <- "f(wscore_g, model = 'rw2', scale.model = TRUE, constr = TRUE, hyper = pc_sd)"
  s_child  <- "f(nchild_s, model = 'rw2', scale.model = TRUE, constr = TRUE, hyper = pc_sd)"
  ## Replace the wealth and nchild factors with smooth terms
  terms_G2 <- c(setdiff(final_terms, c("wealth", "nchild")), s_wealth, s_child)
  fit_G2 <- fit_inla(terms_G2, da_G)
  store_dic("G2 Smooth wealth score + children", weighted_dic_seed(fit_G2, da$modern, da$wn))

  cg <- rbind(curve_df(fit_G2, "wscore_g", "Wealth index score"),
              curve_df(fit_G2, "nchild_s", "Number of living children (6 = 6+)"))
  write.csv(cg, file.path(add_dir, "G2_smooth_wealth_children.csv"), row.names = FALSE)
  p <- ggplot(cg, aes(x, mean)) +
    geom_hline(yintercept = 0, colour = "#8a8a85", linewidth = 0.4) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#2a78d6", alpha = 0.18) +
    geom_line(colour = "#2a78d6", linewidth = 1) +
    facet_wrap(~model, scales = "free_x", strip.position = "bottom") +
    labs(x = NULL, y = "Effect on log-odds (centred)",
         title = "Nonlinear effects of wealth and number of living children",
         caption = "Posterior mean and 95% credible band; adjusted for all other covariates.") +
    theme_minimal(base_size = 11) +
    theme(strip.placement = "outside", panel.grid.minor = element_blank())
  ggsave(file.path(add_dir, "G2_smooth_wealth_children.png"), p, width = 10, height = 4, dpi = 200)

  assign("nonlinear_fits", list(G2 = fit_G2), envir = .GlobalEnv)
})

## =============================================================================
## F. Model-fit summary (fixed-seed weighted DIC; same scale as Table 2)
## =============================================================================
run_section("F. Fit summary", {
  ref <- dic_store[["Main final model (model 6 + cluster)"]]["DIC"]
  fit_tab <- data.frame(model = names(dic_store),
                        Dbar = sapply(dic_store, `[`, "Dbar"),
                        pD   = sapply(dic_store, `[`, "pD"),
                        DIC  = sapply(dic_store, `[`, "DIC"), row.names = NULL)
  fit_tab$DIC_vs_main <- fit_tab$DIC - ref
  fit_tab[, -1] <- round(fit_tab[, -1], 1)
  print(fit_tab, row.names = FALSE)
  cat("  Negative DIC_vs_main = better fit than the main model (differences < ~3 are negligible).\n")
  write.csv(fit_tab, file.path(add_dir, "F_fit_summary.csv"), row.names = FALSE)
})

save(list = intersect(c("sens_fits", "interaction_fits", "nonlinear_fits", "dic_store"),
                      ls(envir = .GlobalEnv)),
     file = file.path(add_dir, "addon_results.RData"))
cat("\nAdd-on analyses done. Outputs in", add_dir, "\n")
