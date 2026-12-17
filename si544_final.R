# SI 544 Final Project: Walkability and Physical Inactivity in Michigan Census Tracts
# Based on the starter skeleton. Lines marked "# NEW" were added in revision.
# Nothing here is a result: run each step and read the output yourself.
# Every "TODO" is something you need to fill in or check.
#
# Data sources (put these links in the README / report):
#   PLACES 2025, census tract, GIS-friendly: https://data.cdc.gov/d/yjkw-uj5s  (filter StateAbbr = MI)
#   EPA Smart Location Database v3:  https://edg.epa.gov/EPADataCommons/public/OA/EPA_SmartLocationDatabase_V3_Jan_2021_Final.csv
#     (saved as EPA_SLD_v3_MI.csv: Michigan rows only, plus a rebuilt GEOID_bg column; see 1b)
#   ACS 2023 5-year B19013 (median household income) and B01002 (median age), MI tracts:
#     downloaded in section 1c with tidycensus (Census API), saved as acs2023_MI_tract.csv

# ---- 0. Packages ----------------------------------------------------------
# NEW: install any missing packages automatically
pkgs <- c("tidyverse", "car", "sandwich", "lmtest", "tidycensus", "patchwork")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
# install.packages(c("tigris", "sf", "spdep"))                    # only for optional Moran's I

# NEW: set the working directory to this script's folder (works with RStudio's Source button)
local({
  p <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(p) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    p <- dirname(rstudioapi::getSourceEditorContext()$path)
  if (!is.null(p) && nzchar(p)) setwd(p)
})
getwd()

library(tidyverse)
library(car)
library(sandwich)   # NEW: robust standard errors
library(lmtest)     # NEW

dir.create("output", showWarnings = FALSE)   # NEW: all figures/tables saved here
sink("output/results.txt", split = TRUE)     # NEW: copy all printed output to a text file
# (use "Source with Echo" so every line's output is printed and captured)

# ---- 1. Read the three files ----------------------------------------------
# TODO: change file names to match what you downloaded

# 1a. CDC PLACES 2025, census tract, GIS-friendly format, filtered to MI
places_raw <- read_csv("places_tract_2025_MI.csv",
                       col_types = cols(.default = col_character()))
names(places_raw)                                  # TODO: check column names
names(places_raw)[str_detect(names(places_raw), "LPA")]   # find the LPA columns
places <- places_raw %>%
  filter(StateAbbr == "MI") %>%                    # TODO: confirm column name
  transmute(GEOID_tract = TractFIPS,               # TODO: confirm column name
            lpa = as.numeric(LPA_CrudePrev))       # % of adults (18+) with no leisure-time PA
nrow(places)                                       # proposal says 2,904

# 1b. EPA Smart Location Database v3 (has NatWalkInd), block groups
# NEW: In EPA's national CSV, GEOID10 is stored in scientific notation (e.g. "2.61476E+11"),
# so its last digits are lost and it cannot be used to merge. EPA_SLD_v3_MI.csv is the
# Michigan subset (STATEFP == 26) of the national file with one added column, GEOID_bg,
# rebuilt as STATEFP(2) + COUNTYFP(3) + TRACTCE(6) + BLKGRPCE(1). All other columns are unchanged.
# Document this in Data & Methods and in the Error audit.
# The GitHub copy is gzipped (EPA_SLD_v3_MI.csv.gz) to fit the upload limit; read_csv reads either file.
epa_file <- if (file.exists("EPA_SLD_v3_MI.csv")) "EPA_SLD_v3_MI.csv" else "EPA_SLD_v3_MI.csv.gz"
epa_raw <- read_csv(epa_file,
                    col_select = c(GEOID_bg, STATEFP, COUNTYFP, TRACTCE, BLKGRPCE, TotPop, NatWalkInd),
                    col_types = cols(.default = col_character()))
# NEW: rebuild the ID again in R so the step is reproducible from the original columns
epa_bg <- epa_raw %>%
  mutate(STATEFP = str_pad(STATEFP, 2, pad = "0"),
         GEOID10 = paste0(STATEFP,
                          str_pad(COUNTYFP, 3, pad = "0"),
                          str_pad(TRACTCE, 6, pad = "0"),
                          BLKGRPCE),
         TotPop = as.numeric(TotPop),
         NatWalkInd = as.numeric(NatWalkInd)) %>%
  filter(STATEFP == "26")                          # Michigan
stopifnot(all(epa_bg$GEOID10 == epa_bg$GEOID_bg))  # NEW: R rebuild matches the file's column
stopifnot(all(nchar(epa_bg$GEOID10) == 12))        # NEW: stops here if GEOIDs are malformed
nrow(epa_bg)
summary(epa_bg$NatWalkInd)                         # index runs 1 to 20

# 1c. ACS 2023 5-year via the Census API (tidycensus), MI tracts:
#     B19013_001 = median household income, B01002_001 = median age (second confounder).
# Needs a Census API key stored once with:
#     tidycensus::census_api_key("YOUR_KEY", install = TRUE)
# The first run downloads and saves acs2023_MI_tract.csv; later runs just read that file.
library(tidycensus)
if (!file.exists("acs2023_MI_tract.csv")) {
  acs_api <- get_acs(geography = "tract", state = "MI", year = 2023, survey = "acs5",
                     variables = c(income = "B19013_001", med_age = "B01002_001"),
                     output = "wide")
  write_csv(acs_api, "acs2023_MI_tract.csv")
}
acs_all <- read_csv("acs2023_MI_tract.csv", col_types = cols(GEOID = col_character()))
names(acs_all)          # expect GEOID, NAME, incomeE, incomeM, med_ageE, med_ageM

acs <- acs_all %>%
  transmute(GEOID_tract = GEOID,
            income = if_else(incomeE < 0, NA_real_, incomeE))   # API missing codes -> NA
nrow(acs)
sum(is.na(acs$income))                             # TODO: report this number
sum(acs$income == 250001, na.rm = TRUE)            # top-coded tracts (API reports "250,000+" as 250001)

age <- acs_all %>%
  transmute(GEOID_tract = GEOID,
            med_age = if_else(med_ageE < 0, NA_real_, med_ageE))
nrow(age)
sum(is.na(age$med_age))                            # TODO: report this number

# ---- 2. Block group -> tract, population-weighted --------------------------
epa_tract <- epa_bg %>%
  mutate(GEOID_tract = str_sub(GEOID10, 1, 11)) %>%
  group_by(GEOID_tract) %>%
  summarise(walk = if (sum(TotPop, na.rm = TRUE) > 0)
                     weighted.mean(NatWalkInd, TotPop, na.rm = TRUE)
                   else NA_real_,
            n_bg = n(),
            pop = sum(TotPop, na.rm = TRUE),
            .groups = "drop")
nrow(epa_tract)

# CHECK by hand: pick 2-3 tracts, recompute the weighted mean in a calculator
# epa_bg %>% filter(str_starts(GEOID10, "26161400100"))   # TODO: pick tracts

# ---- 3. Merge and record N / exclusions ------------------------------------
n_places <- nrow(places)
step1 <- places %>% inner_join(epa_tract, by = "GEOID_tract")
step2 <- step1 %>% inner_join(acs, by = "GEOID_tract")
step3 <- step2 %>% inner_join(age, by = "GEOID_tract")          # NEW
dat <- step3 %>%
  filter(!is.na(lpa), !is.na(walk), !is.na(income), income > 0,
         !is.na(med_age)) %>%                                  # NEW
  mutate(log_inc = log(income))

exclusions <- tibble(stage = c("PLACES MI tracts", "matched EPA walkability",
                               "matched ACS income", "matched ACS median age",
                               "final (no missing)"),
                     n = c(n_places, nrow(step1), nrow(step2), nrow(step3), nrow(dat)))
exclusions
write_csv(exclusions, "output/table_exclusions.csv")   # NEW
# TODO: put this table in the report. EPA uses 2010-based block groups,
# PLACES/ACS use 2020-based tracts, so some tracts will not match.
anti_join(places, epa_tract, by = "GEOID_tract") %>% nrow()  # unmatched count

# NEW (for Error audit, "excluded rows"): are the dropped tracts different?
# If unmatched tracts have different inactivity, the exclusion could bias results.
places %>%
  mutate(in_final = GEOID_tract %in% dat$GEOID_tract) %>%
  group_by(in_final) %>%
  summarise(n = n(), mean_lpa = mean(lpa, na.rm = TRUE), sd_lpa = sd(lpa, na.rm = TRUE))

# ---- 4. Look at the data first ---------------------------------------------
summary(dat[, c("lpa", "walk", "income", "med_age")])
p1 <- ggplot(dat, aes(walk, lpa)) + geom_point(alpha = 0.3) + geom_smooth() +
  labs(x = "Walkability (pop-weighted NatWalkInd)", y = "% adults, no leisure-time PA")
p2 <- ggplot(dat, aes(log_inc, lpa)) + geom_point(alpha = 0.3) + geom_smooth() +
  labs(x = "log(median household income)", y = "% adults, no leisure-time PA")
p3 <- ggplot(dat, aes(log_inc, walk)) + geom_point(alpha = 0.3) + geom_smooth() +
  labs(x = "log(median household income)", y = "Walkability")
p1; p2; p3
ggsave("output/fig1_walk_vs_lpa.png", p1, width = 6, height = 4, dpi = 300)   # NEW
ggsave("output/fig2_income_vs_lpa.png", p2, width = 6, height = 4, dpi = 300) # NEW
ggsave("output/fig3_income_vs_walk.png", p3, width = 6, height = 4, dpi = 300)# NEW
cor(dat[, c("lpa", "walk", "log_inc", "med_age")])

# NEW 4b. Figure 1 for the report: the three panels side by side, journal style
library(patchwork)
paper_theme <- theme_classic(base_size = 9, base_family = "serif") +
  theme(plot.tag = element_text(face = "bold", size = 9),
        axis.title = element_text(size = 8.5), axis.text = element_text(size = 7.5, colour = "black"))
inc_axis <- scale_x_log10(breaks = c(10000, 20000, 40000, 80000, 160000),
                          labels = c("$10k", "$20k", "$40k", "$80k", "$160k"))
pt  <- geom_point(size = 0.4, alpha = 0.3, colour = "grey35", stroke = 0)
fit <- geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), colour = "black", fill = "grey70", linewidth = 0.6)
f1a <- ggplot(dat, aes(walk, lpa)) + pt + fit + paper_theme +
  labs(x = "Walkability index", y = "No leisure-time PA (%)")
f1b <- ggplot(dat, aes(income, lpa)) + pt + fit + inc_axis + paper_theme +
  labs(x = "Median income (log scale)", y = "No leisure-time PA (%)")
f1c <- ggplot(dat, aes(income, walk)) + pt + fit + inc_axis + paper_theme +
  labs(x = "Median income (log scale)", y = "Walkability index")
fig1 <- (f1a | f1b | f1c) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
ggsave("output/figure1_report.png", fig1, width = 6.5, height = 2.3, dpi = 600, bg = "white")

# ---- 5. Models -------------------------------------------------------------
m1    <- lm(lpa ~ walk, data = dat)                            # walkability only
m_inc <- lm(lpa ~ walk + log_inc, data = dat)                  # NEW: + income
m2    <- lm(lpa ~ walk + log_inc + med_age, data = dat)        # + income + age (MAIN model)
m3    <- lm(lpa ~ walk + I(walk^2) + log_inc + med_age, data = dat)  # curved walkability
summary(m1); summary(m_inc); summary(m2); summary(m3)
confint(m2)
anova(m2, m3)              # does the squared term help?

# NEW: robust (HC3) SEs, use these in the report if residual-vs-fitted shows a funnel
coeftest(m2, vcov = vcovHC(m2, type = "HC3"))
coefci(m2, vcov. = vcovHC(m2, type = "HC3"))

# NEW (for Error audit, "confounding"): walk coefficient with and without income
walk_row <- function(m, label) {
  tibble(model = label, est = coef(m)["walk"],
         lo = confint(m)["walk", 1], hi = confint(m)["walk", 2])
}
confounding <- bind_rows(walk_row(m1,    "m1: walk only"),
                         walk_row(m_inc, "m_inc: walk + income"),
                         walk_row(m2,    "m2: walk + income + age"))
confounding
write_csv(confounding, "output/table_walk_coef_by_model.csv")
# TODO: does the walk coefficient shrink, vanish or flip sign as income, then age, are added?

# ---- 5b. NEW: Robustness checks ---------------------------------------------
# (1) Fig 2 and the residual-vs-fitted plot show an S-shaped income-inactivity relation,
#     so a single log-income term may leave residual confounding in the walk coefficient.
#     Refit with a natural spline for log income (df = 4) and compare the walk coefficient.
# (2) Does the walk association hold outside Wayne County (Detroit, county FIPS 26163)?
library(splines)
m2_ns     <- lm(lpa ~ walk + ns(log_inc, df = 4) + med_age, data = dat)
dat_nowayne <- filter(dat, !str_starts(GEOID_tract, "26163"))
m2_nowayne  <- lm(lpa ~ walk + log_inc + med_age, data = dat_nowayne)

robust_row <- function(m, label) {
  ct <- coeftest(m, vcov = vcovHC(m, type = "HC3"))
  ci <- coefci(m, parm = "walk", vcov. = vcovHC(m, type = "HC3"))
  tibble(model = label, n = nobs(m), walk_est = ct["walk", 1], walk_se_hc3 = ct["walk", 2],
         lo_hc3 = ci[1, 1], hi_hc3 = ci[1, 2], p_hc3 = ct["walk", 4],
         r2 = summary(m)$r.squared)
}
robustness <- bind_rows(robust_row(m2,         "m2: main (linear log income)"),
                        robust_row(m2_ns,      "m2_ns: spline log income (df = 4)"),
                        robust_row(m2_nowayne, "m2_nowayne: excluding Wayne County"))
robustness
write_csv(robustness, "output/table_robustness.csv")

png("output/fig5_diagnostics_m2_ns.png", width = 2000, height = 2000, res = 300)
par(mfrow = c(2, 2)); plot(m2_ns); dev.off()
# TODO: is the curvature in Residuals vs Fitted reduced? does the walk coefficient keep its sign and size?

# ---- 5c. NEW: 10-fold cross-validation (is the spline over-fitting?) --------
# Idea: fit each model on 9/10 of the tracts, predict the held-out 1/10, repeat 10 times.
# If the spline only fit noise, its error on held-out tracts would NOT be lower than the
# linear model's. Also checks whether the walk coefficient depends on the choice df = 4.
set.seed(13)
k <- 10
folds <- sample(rep(1:k, length.out = nrow(dat)))
cv_formulas <- list(
  "m2: linear log income"       = lpa ~ walk + log_inc + med_age,
  "m2_ns3: spline df = 3"       = lpa ~ walk + ns(log_inc, df = 3) + med_age,
  "m2_ns: spline df = 4 (main)" = lpa ~ walk + ns(log_inc, df = 4) + med_age,
  "m2_ns5: spline df = 5"       = lpa ~ walk + ns(log_inc, df = 5) + med_age)

fold_rmse <- function(f) {
  sapply(1:k, function(i) {
    fit  <- lm(f, data = dat[folds != i, ])
    test <- dat[folds == i, ]
    sqrt(mean((test$lpa - predict(fit, newdata = test))^2))
  })
}
cv_mat <- sapply(cv_formulas, fold_rmse)          # 10 folds x 4 models: held-out RMSE
cv_mat

walk_hc3 <- function(f) {
  m <- lm(f, data = dat)
  ci <- coefci(m, parm = "walk", vcov. = vcovHC(m, type = "HC3"))
  c(est = unname(coef(m)["walk"]), lo = ci[1, 1], hi = ci[1, 2])
}
cv_results <- tibble(
  model        = names(cv_formulas),
  n_params     = sapply(cv_formulas, function(f) length(coef(lm(f, data = dat)))),
  train_rmse   = sapply(cv_formulas, function(f) sqrt(mean(resid(lm(f, data = dat))^2))),
  cv_rmse_mean = colMeans(cv_mat),
  cv_rmse_sd   = apply(cv_mat, 2, sd),
  walk_est     = sapply(cv_formulas, function(f) walk_hc3(f)["est"]),
  walk_lo_hc3  = sapply(cv_formulas, function(f) walk_hc3(f)["lo"]),
  walk_hi_hc3  = sapply(cv_formulas, function(f) walk_hc3(f)["hi"]))
cv_results
write_csv(cv_results, "output/table_cv.csv")

# In how many of the 10 folds does the df = 4 spline beat the linear model on held-out tracts?
sum(cv_mat[, 3] < cv_mat[, 1])
# TODO: is cv_rmse lower for the spline? does walk_est stay similar for df = 3, 4, 5?

# ---- 5d. NEW: Table 1 for the report (all CIs use HC3) -----------------------
# Report names: Model 1 = m1, Model 2 = m_inc, Model 3 = m2, Model 4 (main) = m2_ns.
# Also refits the Wayne County exclusion with the Model 4 (spline) specification.
m4_nowayne <- lm(lpa ~ walk + ns(log_inc, df = 4) + med_age, data = dat_nowayne)
m4_df3     <- lm(lpa ~ walk + ns(log_inc, df = 3) + med_age, data = dat)
m4_df5     <- lm(lpa ~ walk + ns(log_inc, df = 5) + med_age, data = dat)
table1 <- bind_rows(
  robust_row(m1,          "Model 1: walkability only"),
  robust_row(m_inc,       "Model 2: + log income"),
  robust_row(m2,          "Model 3: + median age (linear income)"),
  robust_row(m2_ns,       "Model 4 (main): spline income, df = 4"),
  robust_row(m4_df3,      "Model 4 with df = 3"),
  robust_row(m4_df5,      "Model 4 with df = 5"),
  robust_row(m2_nowayne,  "Model 3 excluding Wayne County"),
  robust_row(m4_nowayne,  "Model 4 excluding Wayne County"))
table1
write_csv(table1, "output/table1_walk_by_model.csv")

# Descriptive statistics for section 3.1 of the report
dat %>%
  summarise(across(c(lpa, walk, income, med_age),
                   list(mean = mean, sd = sd, min = min, median = median, max = max))) %>%
  pivot_longer(everything(), names_to = c("variable", ".value"), names_sep = "_(?=[^_]+$)") %>%
  print(width = Inf) %>%
  write_csv("output/table_descriptives.csv")

# ---- 5e. NEW: Effect modification (for the Discussion) ----------------------
# (1) Does the walkability association differ by income level?
#     Stratified: income terciles, each with lpa ~ walk + log_inc + med_age (HC3).
dat <- dat %>% mutate(inc_tercile = ntile(income, 3))
tercile_tab <- map_dfr(1:3, function(t) {
  d <- filter(dat, inc_tercile == t)
  m <- lm(lpa ~ walk + log_inc + med_age, data = d)
  robust_row(m, c("Low income", "Middle income", "High income")[t]) %>%
    mutate(income_min = min(d$income), income_max = max(d$income),
           mean_lpa = mean(d$lpa), mean_walk = mean(d$walk))
})
tercile_tab
write_csv(tercile_tab, "output/table_income_terciles.csv")

#     Formal test: walk x centered log income, on top of the Model 4 controls.
#     (No separate log_inc_c main effect: the spline already contains the linear term.)
dat <- dat %>% mutate(log_inc_c = log_inc - mean(log_inc))
m4_int_inc <- lm(lpa ~ walk + walk:log_inc_c + ns(log_inc, df = 4) + med_age, data = dat)
coeftest(m4_int_inc, vcov = vcovHC(m4_int_inc, type = "HC3"))[c("walk", "walk:log_inc_c"), ]

# (2) Is the walkability association different inside Wayne County (Detroit)?
#     Interaction with a Wayne County indicator, Model 4 controls, HC3.
dat <- dat %>% mutate(wayne = str_starts(GEOID_tract, "26163"))
dat %>% group_by(wayne) %>%
  summarise(n = n(), mean_lpa = mean(lpa), mean_walk = mean(walk), median_income = median(income))
m4_int_wayne <- lm(lpa ~ walk * wayne + ns(log_inc, df = 4) + med_age, data = dat)
V  <- vcovHC(m4_int_wayne, type = "HC3")
b  <- coef(m4_int_wayne)
est <- c(b["walk"], b["walk"] + b["walk:wayneTRUE"], b["walk:wayneTRUE"])
se  <- c(sqrt(V["walk", "walk"]),
         sqrt(V["walk", "walk"] + V["walk:wayneTRUE", "walk:wayneTRUE"] + 2 * V["walk", "walk:wayneTRUE"]),
         sqrt(V["walk:wayneTRUE", "walk:wayneTRUE"]))
wayne_tab <- tibble(group = c("Outside Wayne County", "Inside Wayne County", "Difference (inside - outside)"),
                    n = c(sum(!dat$wayne), sum(dat$wayne), NA),
                    walk_slope = unname(est), se_hc3 = unname(se)) %>%
  mutate(lo = walk_slope - 1.96 * se_hc3, hi = walk_slope + 1.96 * se_hc3,
         p = 2 * pnorm(-abs(walk_slope / se_hc3)))
wayne_tab
write_csv(wayne_tab, "output/table_wayne_interaction.csv")

# ---- 6. Diagnostics --------------------------------------------------------
# NEW: the 2x2 diagnostic plots are written straight to a file. Drawing them in RStudio's
# Plots pane stopped the script with "figure margins too large" when the pane was small.
png("output/fig4_diagnostics_m2.png", width = 2000, height = 2000, res = 300)  # NEW
par(mfrow = c(2, 2)); plot(m2); dev.off()
vif(m2)
dat$std_res <- rstandard(m2)
dat$cook <- cooks.distance(m2)
influential <- dat %>% filter(abs(std_res) > 3 | cook > 4 / nrow(dat)) %>% arrange(desc(cook))
influential
# NEW: refit without influential tracts and compare
m2_trim <- lm(lpa ~ walk + log_inc + med_age,
              data = anti_join(dat, influential, by = "GEOID_tract"))
cbind(full = coef(m2), trimmed = coef(m2_trim))
# TODO: do conclusions change?

# ---- 7. Verification appendix ---------------------------------------------
# Plan: Check 1 = Simulation, Check 2 = Error audit (pieces above in sections 3 and 5).
# Optional backup: Hand-scale trace (7c).

# 7a. Simulation with a known answer: does lm recover the slopes you planted?
set.seed(544)
sim <- dat %>% mutate(fake_y = 30 - 0.5 * walk - 2 * log_inc +
                        rnorm(n(), 0, sd(resid(m2))))
m_sim <- lm(fake_y ~ walk + log_inc, data = sim)
coef(m_sim)       # should be near -0.5 and -2
confint(m_sim)    # NEW: does each 95% CI contain the true value (-0.5, -2)?

# 7b. NEW: simulation with a complication (omitted confounder).
# Plant a true walk effect of -0.5, but fit WITHOUT income. Because walk and income
# are correlated in the real data, the walk-only model should give a biased slope.
m_sim_omit <- lm(fake_y ~ walk, data = sim)
coef(m_sim_omit)["walk"]   # compare with the true -0.5; explain the gap in the appendix

# 7c. Hand-scale trace (backup check): RMSE on 10 tracts
set.seed(2026)
trace10 <- dat %>%
  mutate(fitted = fitted(m2), resid = lpa - fitted, resid_sq = resid^2) %>%
  slice_sample(n = 10) %>%
  select(GEOID_tract, lpa, walk, log_inc, med_age, fitted, resid, resid_sq)
trace10
write_csv(trace10, "output/hand_trace_10_tracts.csv")
coef(m2)                          # use these to recompute 'fitted' by hand for each row
sqrt(mean(trace10$resid_sq))      # code's RMSE for these same 10 rows; compare with yours

# ---- 8. Spatial autocorrelation of Model 4 residuals (promised in the proposal) ----
# (a) Moran's I: are residuals of neighboring tracts similar?
sp_pkgs <- c("tigris", "sf", "spdep")
miss_sp <- sp_pkgs[!vapply(sp_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_sp) > 0) install.packages(miss_sp, repos = "https://cloud.r-project.org")
library(tigris); library(sf); library(spdep); options(tigris_use_cache = TRUE)

mi <- tracts("MI", year = 2023, cb = TRUE, progress_bar = FALSE) %>%
  dplyr::select(GEOID) %>%
  inner_join(dat %>% mutate(res_m4 = resid(m2_ns)) %>% dplyr::select(GEOID_tract, res_m4),
             by = c("GEOID" = "GEOID_tract"))
nrow(mi)                                   # should be 2,430
nb <- poly2nb(mi, queen = TRUE)
sum(card(nb) == 0)                         # tracts with no neighbor (e.g. islands)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
moran_m4 <- moran.test(mi$res_m4, lw, zero.policy = TRUE)
moran_m4

# (b) If residuals are spatially correlated, ordinary/HC3 SEs may be too small.
#     Simple fix: standard errors clustered by county (tracts in the same county may share
#     unmeasured conditions). Compare the walkability CI with the HC3 one.
dat <- dat %>% mutate(county = str_sub(GEOID_tract, 1, 5))
length(unique(dat$county))                 # number of county clusters
v_cl <- vcovCL(m2_ns, cluster = dat$county, type = "HC1")   # dat rows = m2_ns rows
spatial_tab <- tibble(
  se_type = c("HC3 (main)", "Clustered by county"),
  walk_est = unname(coef(m2_ns)["walk"]),
  se = c(sqrt(vcovHC(m2_ns, type = "HC3")["walk", "walk"]), sqrt(v_cl["walk", "walk"]))) %>%
  mutate(lo = walk_est - 1.96 * se, hi = walk_est + 1.96 * se,
         p = 2 * pnorm(-abs(walk_est / se)),
         morans_I = unname(moran_m4$estimate["Moran I statistic"]),
         morans_p = moran_m4$p.value)
spatial_tab
write_csv(spatial_tab, "output/table_spatial.csv")

# (c) NEW: two standard models that account for space. Report ALL rows, whatever they show.
#     1. County fixed effects: compare tracts within the same county; SEs clustered by county.
#     2. Spatial error model: lets the errors of neighboring tracts be correlated.
m4_fe <- lm(lpa ~ walk + ns(log_inc, df = 4) + med_age + factor(county), data = dat)
fe_ct <- coeftest(m4_fe, vcov = vcovCL(m4_fe, cluster = dat$county, type = "HC1"))

if (!requireNamespace("spatialreg", quietly = TRUE)) install.packages("spatialreg", repos = "https://cloud.r-project.org")
library(spatialreg)
mi_dat <- mi %>% st_drop_geometry() %>% dplyr::select(GEOID) %>%
  left_join(dat, by = c("GEOID" = "GEOID_tract"))      # same row order as the neighbor list
stopifnot(nrow(mi_dat) == length(nb), !anyNA(mi_dat$lpa))
sem <- errorsarlm(lpa ~ walk + ns(log_inc, df = 4) + med_age, data = mi_dat,
                  listw = lw, zero.policy = TRUE)
sem_sum <- summary(sem, zero.policy = TRUE)
sem_sum
unname(sem$lambda)                                     # spatial error parameter
moran.test(residuals(sem), lw, zero.policy = TRUE)     # autocorrelation left after the SEM?

spatial_tab2 <- tibble(
  model = c("Model 4, HC3 SE",
            "Model 4, SE clustered by county",
            "Model 4 + county fixed effects, SE clustered by county",
            "Spatial error model (Model 4 variables)"),
  walk_est = unname(c(coef(m2_ns)["walk"], coef(m2_ns)["walk"],
                      fe_ct["walk", 1], sem_sum$Coef["walk", 1])),
  se = unname(c(sqrt(vcovHC(m2_ns, type = "HC3")["walk", "walk"]), sqrt(v_cl["walk", "walk"]),
                fe_ct["walk", 2], sem_sum$Coef["walk", 2]))) %>%
  mutate(lo = walk_est - 1.96 * se, hi = walk_est + 1.96 * se,
         p = 2 * pnorm(-abs(walk_est / se)))
spatial_tab2
write_csv(spatial_tab2, "output/table_spatial_models.csv")

# ---- 9. Charts for the presentation slides (NEW) ----------------------------
# Same results as above, drawn in the slide colors. Saved as output/slide_*.png.
TEAL <- "#0F766E"; TINT <- "#CFE7E3"; GREY <- "#9CA3AF"; INK <- "#1F2937"; BG <- "#FAFAFA"
slide_theme <- theme_minimal(base_size = 13) +
  theme(plot.background = element_rect(fill = BG, colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        axis.text = element_text(colour = INK), axis.title = element_text(colour = INK),
        strip.text = element_text(face = "bold", size = 13, hjust = 0, colour = INK),
        plot.title = element_text(face = "bold", size = 13, colour = INK))

# 9a. Distributions of the outcome and of walkability
h_lpa <- ggplot(dat, aes(lpa)) +
  geom_histogram(binwidth = 2, fill = TINT, colour = TEAL, linewidth = 0.3) +
  geom_vline(xintercept = mean(dat$lpa), linetype = "dashed", colour = INK) +
  annotate("text", x = mean(dat$lpa) + 1, y = Inf, vjust = 1.5, hjust = 0, colour = INK, size = 4,
           label = sprintf("Mean %.1f%%", mean(dat$lpa))) +
  labs(title = "No leisure-time physical activity (%)",
       x = "% of adults in the tract", y = "Number of tracts") + slide_theme
h_walk <- ggplot(dat, aes(walk)) +
  geom_histogram(binwidth = 0.75, fill = "grey88", colour = "grey45", linewidth = 0.3) +
  geom_vline(xintercept = mean(dat$walk), linetype = "dashed", colour = INK) +
  annotate("text", x = mean(dat$walk) + 0.4, y = Inf, vjust = 1.5, hjust = 0, colour = INK, size = 4,
           label = sprintf("Mean %.1f", mean(dat$walk))) +
  labs(title = "National Walkability Index (1 to 20)",
       x = "Population-weighted tract score", y = "Number of tracts") + slide_theme
ggsave("output/slide_histograms.png", h_lpa | h_walk, width = 9, height = 3, dpi = 300, bg = BG)

# 9b. Walkability coefficient across models (dot and 95% CI)
coef_plot_dat <- bind_rows(
  read_csv("output/table1_walk_by_model.csv", show_col_types = FALSE) %>%
    slice(1:4) %>% transmute(model, est = walk_est, lo = lo_hc3, hi = hi_hc3),
  read_csv("output/table_spatial_models.csv", show_col_types = FALSE) %>%
    slice(2:4) %>% transmute(model, est = walk_est, lo, hi)) %>%
  mutate(label = c("1: walkability only", "2: + log income", "3: + median age",
                   "4: income spline (main)", "4, SE clustered by county",
                   "4 + county fixed effects", "Spatial error model"),
         label = factor(label, levels = rev(label)),
         main = label == "4: income spline (main)")
coef_plot <- ggplot(coef_plot_dat, aes(est, label, colour = main)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.8) +
  geom_point(size = 3.2) +
  scale_colour_manual(values = c(`FALSE` = "grey45", `TRUE` = TEAL), guide = "none") +
  labs(x = "Walkability coefficient with 95% CI", y = NULL) +
  slide_theme + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "grey90"))
ggsave("output/slide_coefficients.png", coef_plot, width = 5.9, height = 3.1, dpi = 300, bg = BG)

# 9c. Walkability and inactivity by income tercile (box plots)
box_dat <- dat %>%
  mutate(tercile = factor(c("Low", "Middle", "High")[inc_tercile], levels = c("Low", "Middle", "High"))) %>%
  dplyr::select(tercile, `Walkability index` = walk, `No leisure-time PA (%)` = lpa) %>%
  pivot_longer(-tercile)
box_plot <- ggplot(box_dat, aes(tercile, value, fill = tercile == "Low")) +
  geom_boxplot(width = 0.55, outlier.size = 0.6, outlier.alpha = 0.4, colour = INK, linewidth = 0.4) +
  facet_wrap(~ factor(name, levels = c("Walkability index", "No leisure-time PA (%)")), scales = "free_y") +
  scale_fill_manual(values = c(`FALSE` = "grey88", `TRUE` = TINT), guide = "none") +
  labs(x = "Household income tercile (810 tracts each)", y = NULL) + slide_theme
ggsave("output/slide_boxplots.png", box_plot, width = 9, height = 3, dpi = 300, bg = BG)

sink()   # NEW: stop copying output to output/results.txt
