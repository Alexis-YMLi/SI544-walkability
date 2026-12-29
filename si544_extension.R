# SI 544 Final Project -- Extension (after grading)
# Walkability and Physical Inactivity in Michigan Census Tracts
# Yumeng Li
#
# This script goes beyond the graded project. It reuses the same three input files
# and the same main model (Model 4: lpa ~ walk + ns(log_inc, df = 4) + med_age) and asks:
#   E2. Which part of the walkability index carries the association?
#   E3. Does walkability relate to other health outcomes in the same way?
#   E4. Does car ownership explain the Wayne County (Detroit) pattern?
#   E5. Does the association differ between metro and non-metro tracts?
# Maps (E6-E8) are added in si544_maps.R, which needs tract boundaries.
#
# Standard errors: HC3 (robust) and clustered by county, as in the graded report.
# Read every estimate here as an association, not a causal effect.

pkgs <- c("tidyverse", "sandwich", "lmtest", "patchwork")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
library(tidyverse); library(sandwich); library(lmtest); library(splines); library(patchwork)

local({
  p <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(p) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    p <- dirname(rstudioapi::getSourceEditorContext()$path)
  if (!is.null(p) && nzchar(p)) setwd(p)
})
dir.create("output/extension", recursive = TRUE, showWarnings = FALSE)
sink("output/extension/results_extension.txt", split = TRUE)

# ---- E1. Build the tract data -----------------------------------------------
# Outcomes from CDC PLACES 2025 (crude prevalence, % of adults)
outcomes <- c(lpa = "LPA", obesity = "OBESITY", diabetes = "DIABETES",
              bphigh = "BPHIGH", depression = "DEPRESSION", smoking = "CSMOKING")
places <- read_csv("places_tract_2025_MI.csv", col_types = cols(.default = col_character())) %>%
  filter(StateAbbr == "MI") %>%
  transmute(GEOID_tract = TractFIPS, county = CountyName,
            across(all_of(paste0(outcomes, "_CrudePrev")), as.numeric)) %>%
  rename_with(~ names(outcomes)[match(str_remove(.x, "_CrudePrev"), outcomes)],
              ends_with("_CrudePrev"))

# EPA Smart Location Database v3, block groups.
# The National Walkability Index is built from four ranked parts (1-20). Regressing the index
# on them reproduces it exactly: NatWalkInd = D2A/6 + D2B/6 + D3B/3 + D4A/3, where
#   D2A_Ranked = mix of jobs and households,   D2B_Ranked = mix of job types,
#   D3B_Ranked = street intersection density,  D4A_Ranked = distance to the nearest transit stop.
epa_file <- if (file.exists("EPA_SLD_v3_MI.csv")) "EPA_SLD_v3_MI.csv" else "EPA_SLD_v3_MI.csv.gz"
epa_bg <- read_csv(epa_file, col_types = cols(.default = col_character())) %>%
  mutate(STATEFP = str_pad(STATEFP, 2, pad = "0"),
         GEOID_tract = paste0(STATEFP, str_pad(COUNTYFP, 3, pad = "0"), str_pad(TRACTCE, 6, pad = "0")),
         across(c(TotPop, HH, NatWalkInd, D2A_Ranked, D2B_Ranked, D3B_Ranked, D4A_Ranked,
                  AutoOwn0, D1B, D4A), as.numeric),
         transit_data = D4A >= 0) %>%            # D4A = -99999 means no transit stop data
  filter(STATEFP == "26")
stopifnot(isTRUE(all.equal(epa_bg$NatWalkInd,
  epa_bg$D2A_Ranked / 6 + epa_bg$D2B_Ranked / 6 + epa_bg$D3B_Ranked / 3 + epa_bg$D4A_Ranked / 3,
  tolerance = 1e-6)))

wm <- function(x, w) if (sum(w, na.rm = TRUE) > 0) weighted.mean(x, w, na.rm = TRUE) else NA_real_
epa_tract <- epa_bg %>%
  group_by(GEOID_tract) %>%
  summarise(walk = wm(NatWalkInd, TotPop),
            mix_jobs_homes = wm(D2A_Ranked, TotPop), mix_job_types = wm(D2B_Ranked, TotPop),
            intersections = wm(D3B_Ranked, TotPop), transit = wm(D4A_Ranked, TotPop),
            share_transit_data = wm(transit_data, TotPop),
            pct_no_car = 100 * sum(AutoOwn0, na.rm = TRUE) / sum(HH, na.rm = TRUE),
            pop_density = wm(D1B, TotPop),            # people per acre, pop-weighted
            metro = first(!is.na(CBSA_Name) & str_detect(CBSA_Name, ", MI")),
            cbsa = first(CBSA_Name),
            .groups = "drop")

acs <- read_csv("acs2023_MI_tract.csv", col_types = cols(GEOID = col_character())) %>%
  transmute(GEOID_tract = GEOID,
            income = if_else(incomeE < 0, NA_real_, incomeE),
            med_age = if_else(med_ageE < 0, NA_real_, med_ageE))

dat <- places %>% inner_join(epa_tract, by = "GEOID_tract") %>% inner_join(acs, by = "GEOID_tract") %>%
  filter(!is.na(lpa), !is.na(walk), !is.na(income), income > 0, !is.na(med_age)) %>%
  mutate(log_inc = log(income), county_fips = str_sub(GEOID_tract, 1, 5),
         wayne = county_fips == "26163")
nrow(dat)
stopifnot(nrow(dat) == 2430)   # same sample as the graded report

# Helper: walkability-type coefficient with HC3 and county-clustered 95% CIs
coef_row <- function(m, term, label, outcome = "lpa") {
  b  <- coef(m)[term]
  s3 <- sqrt(diag(vcovHC(m, type = "HC3")))[term]
  sc <- sqrt(diag(vcovCL(m, cluster = ~ county_fips, type = "HC1")))[term]
  tibble(outcome = outcome, model = label, term = term, n = nobs(m), est = unname(b),
         lo_hc3 = unname(b - 1.96 * s3), hi_hc3 = unname(b + 1.96 * s3),
         lo_cl = unname(b - 1.96 * sc), hi_cl = unname(b + 1.96 * sc),
         p_hc3 = unname(2 * pnorm(-abs(b / s3))), p_cl = unname(2 * pnorm(-abs(b / sc))))
}
controls <- "ns(log_inc, df = 4) + med_age"

# Reproduce Model 4 from the graded report (check: -0.193, county-clustered CI includes 0)
m4 <- lm(as.formula(paste("lpa ~ walk +", controls)), data = dat)
main_row <- coef_row(m4, "walk", "Model 4 (graded report)")
main_row
stopifnot(abs(main_row$est - (-0.193)) < 0.001)

# ---- E2. Which part of the index carries the association? ---------------------
# How much of Michigan has transit stop data at all?
dat %>% summarise(tracts = n(),
                  share_with_any_transit_data = mean(share_transit_data > 0),
                  share_transit_rank_1 = mean(transit <= 1.0001))

parts <- c(mix_jobs_homes = "Jobs-homes mix (D2A)", mix_job_types = "Job-type mix (D2B)",
           intersections = "Intersection density (D3B)", transit = "Transit access (D4A)")
# (a) each part on its own with the Model 4 controls; (b) all four together.
# Each part is a 1-20 rank, so a 1-point change means the same thing for every part.
comp_one <- map_dfr(names(parts), function(v) {
  m <- lm(as.formula(paste("lpa ~", v, "+", controls)), data = dat)
  coef_row(m, v, "one part at a time")
})
m_all <- lm(as.formula(paste("lpa ~", paste(names(parts), collapse = " + "), "+", controls)), data = dat)
comp_all <- map_dfr(names(parts), ~ coef_row(m_all, .x, "all four parts together"))
components <- bind_rows(comp_one, comp_all) %>% mutate(part = parts[term])
components %>% select(model, part, est, lo_hc3, hi_hc3, lo_cl, hi_cl, p_cl) %>% print(width = Inf)
round(cor(dat[, names(parts)]), 2)
write_csv(components, "output/extension/table_E2_index_parts.csv")

# ---- E3. Other health outcomes ------------------------------------------------
# Same Model 4 right-hand side, different PLACES outcome. Smoking is a behaviour that
# street design should not change much, so it works as a rough check on what the index
# picks up beyond income and age.
outcome_labels <- c(lpa = "No leisure-time physical activity", obesity = "Obesity",
                    diabetes = "Diabetes", bphigh = "High blood pressure",
                    depression = "Depression", smoking = "Current smoking")
other <- map_dfr(names(outcome_labels), function(y) {
  d <- dat %>% filter(!is.na(.data[[y]]))
  m <- lm(as.formula(paste(y, "~ walk +", controls)), data = d)
  coef_row(m, "walk", "Model 4 controls", outcome = y) %>%
    mutate(outcome_mean = mean(d[[y]]), sd_walk_effect = est * sd(dat$walk))
}) %>% mutate(label = outcome_labels[outcome])
other %>% select(label, n, outcome_mean, est, lo_hc3, hi_hc3, lo_cl, hi_cl, sd_walk_effect) %>% print(width = Inf)
write_csv(other, "output/extension/table_E3_other_outcomes.csv")

# ---- E4. Car ownership and the Wayne County pattern ---------------------------
dat %>% group_by(wayne) %>%
  summarise(n = n(), mean_no_car = mean(pct_no_car), mean_walk = mean(walk), mean_lpa = mean(lpa))
cor(dat$pct_no_car, dat$walk)

# Does adding % households with no car change the walkability coefficient?
m4_car <- lm(as.formula(paste("lpa ~ walk + pct_no_car +", controls)), data = dat)
# Wayne interaction, with and without the car-ownership control
m_w     <- lm(as.formula(paste("lpa ~ walk * wayne +", controls)), data = dat)
m_w_car <- lm(as.formula(paste("lpa ~ walk * wayne + pct_no_car +", controls)), data = dat)
slopes <- function(m, label) {
  V <- vcovHC(m, type = "HC3"); b <- coef(m)
  est <- c(b["walk"], b["walk"] + b["walk:wayneTRUE"])
  se  <- c(sqrt(V["walk", "walk"]),
           sqrt(V["walk", "walk"] + V["walk:wayneTRUE", "walk:wayneTRUE"] + 2 * V["walk", "walk:wayneTRUE"]))
  tibble(model = label, group = c("Outside Wayne County", "Inside Wayne County"),
         slope = unname(est), lo = unname(est - 1.96 * se), hi = unname(est + 1.96 * se))
}
car_tab <- bind_rows(coef_row(m4, "walk", "Model 4"),
                     coef_row(m4_car, "walk", "Model 4 + % households with no car"),
                     coef_row(m4_car, "pct_no_car", "Model 4 + % households with no car"))
car_tab %>% select(model, term, est, lo_hc3, hi_hc3, lo_cl, hi_cl) %>% print(width = Inf)
wayne_tab <- bind_rows(slopes(m_w, "Wayne interaction"),
                       slopes(m_w_car, "Wayne interaction + % no car"))
wayne_tab
write_csv(car_tab, "output/extension/table_E4_car_ownership.csv")
write_csv(wayne_tab, "output/extension/table_E4_wayne_slopes.csv")

# ---- E5. Metro vs non-metro, and by population density ------------------------
dat <- dat %>% mutate(density_tercile = ntile(pop_density, 3))
table(dat$metro)
by_area <- bind_rows(
  map_dfr(c(TRUE, FALSE), function(g) {
    d <- filter(dat, metro == g)
    coef_row(lm(as.formula(paste("lpa ~ walk +", controls)), data = d), "walk",
             if (g) "Metro tracts (in a Michigan CBSA)" else "Non-metro tracts")
  }),
  map_dfr(1:3, function(k) {
    d <- filter(dat, density_tercile == k)
    coef_row(lm(as.formula(paste("lpa ~ walk +", controls)), data = d), "walk",
             c("Low density tercile", "Middle density tercile", "High density tercile")[k])
  }))
by_area %>% select(model, n, est, lo_hc3, hi_hc3, lo_cl, hi_cl) %>% print(width = Inf)
write_csv(by_area, "output/extension/table_E5_by_area.csv")
write_csv(dat, "output/extension/tract_data_extension.csv")   # used by si544_maps.R

# ---- E6. Charts for the two main extension results ----------------------------
TEAL <- "#0F766E"; INK <- "#1F2937"
chart_theme <- theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", colour = INK), plot.title.position = "plot",
        plot.subtitle = element_text(colour = "grey35", size = 9), axis.text = element_text(colour = INK),
        legend.position = "bottom", plot.caption = element_text(colour = "grey45", size = 7.5))
ci_cols <- c("Robust (HC3) 95% CI" = TEAL, "Clustered by county 95% CI" = "grey55")
dot_whisker <- function(df, ylab_var) {
  long <- bind_rows(
    df %>% transmute(y = .data[[ylab_var]], est, lo = lo_hc3, hi = hi_hc3, ci = "Robust (HC3) 95% CI"),
    df %>% transmute(y = .data[[ylab_var]], est, lo = lo_cl, hi = hi_cl, ci = "Clustered by county 95% CI")) %>%
    mutate(ci = factor(ci, levels = names(ci_cols)))
  ggplot(long, aes(est, y, colour = ci)) +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.9,
                   position = position_dodge(width = 0.55)) +
    geom_point(size = 2.4, position = position_dodge(width = 0.55)) +
    scale_colour_manual(values = ci_cols, name = NULL) + chart_theme
}
p_parts <- dot_whisker(comp_one %>% mutate(part = factor(parts[term], levels = rev(parts))), "part") +
  labs(title = "Land-use mix carries the link; street connectivity and transit do not",
       subtitle = "Each part of the National Walkability Index (1-20 rank) entered separately with Model 4 controls (income spline, median age)",
       x = "Change in % of adults with no leisure-time physical activity per 1-point higher rank", y = NULL,
       caption = "Transit access is the lowest rank in 77% of tracts because EPA had no transit stop data there. n = 2,430 Michigan tracts.")
ggsave("output/extension/fig_E2_index_parts.png", p_parts, width = 9, height = 4.2, dpi = 300, bg = "white")

p_out <- dot_whisker(other %>% mutate(label = factor(label, levels = rev(outcome_labels))), "label") +
  labs(title = "Walkable tracts also smoke less, so the index picks up more than street design",
       subtitle = "Walkability coefficient for six CDC PLACES outcomes, same Model 4 controls",
       x = "Change in outcome prevalence (percentage points) per 1-point higher walkability", y = NULL,
       caption = "Smoking should not respond much to street design; a similar coefficient points to unmeasured differences between places. n = 2,430.")
ggsave("output/extension/fig_E3_other_outcomes.png", p_out, width = 9, height = 4.2, dpi = 300, bg = "white")

sink()
