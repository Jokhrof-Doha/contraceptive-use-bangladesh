# Modern contraceptive use in Bangladesh

How age, marriage history and district relate to modern contraceptive use among 52,313 currently married women, using the 2025 Multiple Indicator Cluster Survey (MICS).

**Oral presentation, paper 286**, [2nd International Conference of Physical Sciences (ICPS 2026)](https://icps2026.sust.edu), Shahjalal University of Science and Technology, Sylhet, 10–12 December 2026.

Jokhrof Ahmed Doha, Anika Afrin Ridika, Sanjidul Alam and Md. Mahmudul Hasan Pranto<br>
Institute of Applied Statistics and Data Science, University of Dhaka

[Slides](slides/ICPS_2026_paper_286.pdf) · [Published abstract, page 569](https://icps2026.sust.edu/26_12_2026_ICPS_2026_Abstract_Book.pdf) · [R code](R)

## The question

Two women are both thirty years old. One first married at fifteen, the other at twenty-five. A table organised by age puts them in the same group. Does their marriage history matter for contraceptive use, and does place still matter once it is taken into account?

<p align="center">
  <img src="results/fig3_age_marriage_surface.png" width="640" alt="Surface of adjusted odds of modern contraceptive use by woman's age and age at first marriage. Odds are highest soon after marriage and lowest after age 40 among women who married before 15.">
</p>

## Findings

- **Use:** 54.6% of currently married women used a modern method, from 46.1% in Chattogram division to 65.0% in Rangpur.
- **Marriage history:** below about age 35, use followed the years since first marriage more than age itself. After 40, it fell most steeply among women who had married before 15.
- **Children:** adjusted odds rose sharply up to two living children, then levelled off.
- **Wealth:** the richest fifth had lower adjusted odds than the poorest (odds ratio 0.75, 95% credible interval 0.69 to 0.81).
- **Place:** after adjustment, 18 mainly eastern districts had lower odds than expected and 19 mainly north-western districts had higher odds.

<p align="center">
  <img src="results/fig_district_map.png" width="440" alt="District map of adjusted odds ratios. Lower use forms a belt along the east; higher use is concentrated in the north-west and around Dhaka.">
</p>

## Did the flexible model help?

All three approaches used the same women, survey weights and covariates. Lower values mean a better fit.

| Model | Age | Place | Criterion | Value |
| :-- | :-- | :-- | :-- | --: |
| Survey-weighted logistic | Age groups | 8 divisions | AIC | 62,513.6 |
| Generalised additive model | Smooth curves | 64 districts | AIC | 61,741.2 |
| Bayesian structured additive model | Smooth curves | 64 districts | DIC | 61,739.7 |

Smooth ages and district effects improved the fit by 772 points. The Bayesian and frequentist versions of the same model fitted almost equally well, so the gain came from the structure of the model and not from Bayesian estimation. AIC and DIC are different, approximate criteria here.

The final Bayesian model, used for the odds ratios and the map, also includes a random effect for each survey cluster.

## Reading these results

- The survey is cross-sectional, so these are associations and not causes.
- Modern use is common, so odds ratios should not be read as ratios of probabilities.
- Lower adjusted use in a district does not by itself show unmet need or poor access.
- Survey weights enter the additive models as a pseudo-likelihood, so their intervals and fit criteria are approximate.

## Reproduce the analysis

The microdata cannot be shared here. [data/README.md](data/README.md) explains how to request them.

```r
install.packages(c("haven", "dplyr", "survey", "sf", "spdep", "mgcv", "ggplot2"))
install.packages("INLA", repos = c(getOption("repos"),
                 INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
```

Run the scripts in order, in one R session, from the repository folder:

```r
source("R/01_main_analysis.R")          # tables 1 to 3, district map, age curves
source("R/02_additional_analyses.R")    # sensitivity analyses, nonlinearity tests
source("R/03_age_marriage_surface.R")   # age and marriage surface
```

The Bayesian models are demanding. The saved model objects take about 2 GB of disk space and contain individual records, so do not share them.

## Results

| File | Contents |
| :-- | :-- |
| [table1_descriptives.csv](results/table1_descriptives.csv) | Sample and prevalence by characteristic |
| [table2_model_fit.csv](results/table2_model_fit.csv) | Fit of six nested models under three approaches |
| [table3_odds_ratios.csv](results/table3_odds_ratios.csv) | Adjusted odds ratios, logistic and Bayesian |
| [district_spatial_effects.csv](results/district_spatial_effects.csv) | Adjusted odds ratio for each district |
| [addons](results/addons) | Sensitivity analyses, method mix, tests of nonlinearity |

## Acknowledgements

We thank the women who took part in the survey, the Bangladesh Bureau of Statistics and UNICEF. The research received no external funding, and the authors declare no conflict of interest. The design follows [Aladekomo and Fagbamigbe (2025)](https://doi.org/10.1186/s12905-025-04059-6).

## Citation

> Doha, J. A., Ridika, A. A., Alam, S., & Pranto, M. M. H. (2026, December 10–12). *Nonlinear age effects and district variation in modern contraceptive use in Bangladesh: Bayesian structured additive regression of MICS 2025* [Oral presentation, paper 286]. 2nd International Conference of Physical Sciences (ICPS 2026), Sylhet, Bangladesh.
