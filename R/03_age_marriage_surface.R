## =============================================================================
## Figure 3: publication-quality surface of woman's age x age at first marriage
##
## Run after 02_additional_analyses.R (same session), or in a fresh session: the
## script loads the saved results from results/ and results/addons/.
##
## What is plotted: the te(age, age at marriage) term of the GAM (Section D2),
## shown as an odds ratio relative to the average (1 = average). Other covariates
## do not affect this term, so the picture does not depend on reference values.
##
## Output: results/fig3_age_marriage_surface.png (300 dpi) and .pdf
## =============================================================================

library(mgcv)
library(ggplot2)

out_dir <- "results"
if (!exists("interaction_fits")) load(file.path(out_dir, "addons", "addon_results.RData"))
if (!exists("da"))               load(file.path(out_dir, "mics_star_results.RData"))
g <- interaction_fits$D2

## ---- Settings -------------------------------------------------------------------
show_nonsig  <- TRUE                 # dots where the 95% CI includes OR = 1
durations    <- c(5, 15, 25)         # marriage-duration reference lines (years)
bg           <- "#fcfcfb"            # same background as the other figures
too_far_dist <- 0.07                 # mask grid points far from any observed woman

## ---- 1. Prediction grid -----------------------------------------------------------
grid <- expand.grid(age_s  = seq(15, 49, by = 0.25),
                    agem_s = seq(10, 35, by = 0.25))

## Predict ONLY the tensor-product term (other columns are placeholders)
te_label <- grep("^te\\(", sapply(g$smooth, `[[`, "label"), value = TRUE)[1]
nd <- da[rep(1, nrow(grid)), ]
nd$age_s  <- grid$age_s
nd$agem_s <- grid$agem_s
pt <- predict(g, newdata = nd, type = "terms", terms = te_label, se.fit = TRUE)
grid$fit <- as.numeric(pt$fit[, 1])
grid$se  <- as.numeric(pt$se.fit[, 1])
grid$sig <- abs(grid$fit) > 1.96 * grid$se

## Mask (a) impossible combinations (married after current age) and
##      (b) combinations with no nearby data
grid$masked <- grid$agem_s > grid$age_s |
  exclude.too.far(grid$age_s, grid$agem_s, da$age_s, da$agem_s, dist = too_far_dist)

shown <- grid[!grid$masked, ]
lim   <- max(abs(shown$fit))
cat(sprintf("Odds-ratio range shown: %.2f to %.2f\n", exp(min(shown$fit)), exp(max(shown$fit))))

## ---- 2. Plot ----------------------------------------------------------------------
or_breaks <- c(0.5, 0.67, 0.8, 1, 1.25, 1.5, 2)

## Reference lines: age at marriage = age - duration
dur_lines <- data.frame(d = durations)
## labels placed on the upper part of each line, right-aligned to the line,
## so they never run past the panel edges
dur_lab   <- data.frame(d = durations)
dur_lab$y <- pmin(30, 46 - dur_lab$d)
dur_lab$x <- dur_lab$y + dur_lab$d
dur_lab   <- dur_lab[dur_lab$y >= 11, ]

p <- ggplot() +
  ## filled surface (feasible, data-supported region only)
  geom_raster(data = shown, aes(age_s, agem_s, fill = fit), interpolate = TRUE) +
  ## contour lines on the full grid ...
  geom_contour(data = grid, aes(age_s, agem_s, z = fit),
               breaks = log(or_breaks), colour = "grey20", linewidth = 0.3) +
  ## ... then cover the masked region with the background colour
  geom_raster(data = grid[grid$masked, ], aes(age_s, agem_s), fill = bg) +
  ## marriage-duration reference lines
  geom_abline(data = dur_lines, aes(intercept = -d, slope = 1),
              linetype = "dashed", colour = "grey35", linewidth = 0.4) +
  geom_label(data = dur_lab, aes(x, y, label = paste0(d, " years married")),
             size = 2.9, colour = "grey25", fill = bg, label.size = 0,
             label.padding = unit(0.12, "lines"), hjust = 1.05) +
  scale_fill_gradient2(low = "#e34948", mid = "#f0efec", high = "#2a78d6", midpoint = 0,
                       limits = c(-lim, lim),
                       breaks = log(or_breaks), labels = format(or_breaks),
                       name = "Odds ratio\n(vs average)") +
  scale_x_continuous(breaks = seq(15, 50, 5), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(10, 35, 5), expand = c(0, 0)) +
  coord_cartesian(xlim = c(15, 49), ylim = c(10, 35)) +
  labs(x = "Woman's age (years)", y = "Age at first marriage (years)",
       title = "Joint effect of woman's age and age at first marriage",
       subtitle = "Modern contraceptive use, adjusted for all other covariates",
       caption = paste0("Contour lines at odds ratios ", paste(or_breaks, collapse = ", "),
                        ". Dashed lines: constant marriage duration.",
                        if (show_nonsig) "\nDots: 95% confidence interval includes 1." else "",
                        " Blank areas: no data or impossible combination.")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        plot.background  = element_rect(fill = bg, colour = NA),
        panel.background = element_rect(fill = bg, colour = NA),
        legend.key.height = unit(1.4, "cm"),
        plot.caption = element_text(size = 8, colour = "grey30", hjust = 0),
        plot.caption.position = "plot")

## Optional: dots on a 1-year lattice where the effect is not significant
if (show_nonsig) {
  ns <- shown[!shown$sig & shown$age_s %% 1 == 0 & shown$agem_s %% 1 == 0, ]
  p <- p + geom_point(data = ns, aes(age_s, agem_s), size = 0.25, colour = "grey45")
}

ggsave(file.path(out_dir, "fig3_age_marriage_surface.png"), p, width = 7.2, height = 5.6, dpi = 300)
ggsave(file.path(out_dir, "fig3_age_marriage_surface.pdf"), p, width = 7.2, height = 5.6)
print(p)
cat("Saved: results/fig3_age_marriage_surface.png and .pdf\n")
