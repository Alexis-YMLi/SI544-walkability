# SI 544 Final Project -- Extension maps
# Yumeng Li
# Run si544_extension.R first: it writes output/extension/tract_data_extension.csv.
#
#   M1. Where are inactivity and walkability high?           (statewide + Detroit area)
#   M2. Where does Model 4 miss? Residuals and LISA clusters (the spatial clustering that
#       made the county-clustered interval include zero)
#   M3. Where is walkability linked to inactivity? Geographically weighted regression (GWR)

pkgs <- c("tidyverse", "sf", "spdep", "patchwork")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
library(tidyverse); library(sf); library(spdep); library(splines); library(patchwork)

local({
  p <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(p) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    p <- dirname(rstudioapi::getSourceEditorContext()$path)
  if (!is.null(p) && nzchar(p)) setwd(p)
})
out <- "output/extension"
sink(file.path(out, "results_maps.txt"), split = TRUE)

# ---- Data and boundaries -----------------------------------------------------
dat <- read_csv(file.path(out, "tract_data_extension.csv"),
                col_types = cols(GEOID_tract = col_character(), county_fips = col_character()))
# Census cartographic boundary file, 2023, 1:500k (same file tigris::tracts(cb = TRUE) returns).
# Use the local copy if present, otherwise download it with tigris.
if (file.exists("cb/cb_2023_26_tract_500k.shp")) {
  tr <- st_read("cb/cb_2023_26_tract_500k.shp", quiet = TRUE)
} else {
  if (!requireNamespace("tigris", quietly = TRUE)) install.packages("tigris")
  tr <- tigris::tracts("MI", year = 2023, cb = TRUE, progress_bar = FALSE)
}
tr <- tr %>% st_transform(3078) %>%              # Michigan GeoRef (meters)
  select(GEOID, geometry)
mi_outline <- st_union(tr)
map_dat <- tr %>% inner_join(dat, by = c("GEOID" = "GEOID_tract"))
nrow(map_dat)                                    # 2,430: every analysis tract has a boundary
no_data <- tr %>% filter(!GEOID %in% dat$GEOID_tract)   # drawn in light grey

# Detroit-area window: the city of Detroit and its inner suburbs (about 8 Mile to the river)
detroit_box <- st_bbox(st_transform(st_as_sfc(st_bbox(c(xmin = -83.40, xmax = -82.88, ymin = 42.24, ymax = 42.50),
                                                      crs = 4326)), 3078))

TEAL <- "#0F766E"; INK <- "#1F2937"; NA_GREY <- "grey92"
map_theme <- theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold", colour = INK, size = 11),
        plot.subtitle = element_text(colour = "grey35", size = 8.5),
        legend.position = "bottom", legend.title = element_text(size = 8.5, colour = INK),
        legend.text = element_text(size = 7.5), legend.key.width = unit(1.4, "cm"),
        legend.key.height = unit(0.25, "cm"), plot.caption = element_text(size = 7, colour = "grey45"))
caption <- paste("White: tract not in the analysis (no match between 2010-based EPA block groups and 2020 tracts, or missing data).",
                 "Data: CDC PLACES 2025; EPA Smart Location Database v3; ACS 2019-2023; Census cartographic boundaries 2023", sep = "\n")

base_layers <- function() list(
  geom_sf(data = no_data, fill = "white", colour = "grey75", linewidth = 0.05),
  geom_sf(data = mi_outline, fill = NA, colour = "grey60", linewidth = 0.2))
zoom <- function() coord_sf(xlim = detroit_box[c("xmin", "xmax")], ylim = detroit_box[c("ymin", "ymax")],
                            expand = FALSE, datum = NA)
state <- function() coord_sf(datum = NA)

state_and_detroit <- function(var, fill_scale, title, subtitle, file) {
  p_state <- ggplot(map_dat) + base_layers() + geom_sf(aes(fill = .data[[var]]), colour = NA) +
    fill_scale + state() + labs(title = "Michigan")
  p_det <- ggplot(map_dat) + base_layers() + geom_sf(aes(fill = .data[[var]]), colour = NA) +
    geom_sf(data = map_dat, fill = NA, colour = "white", linewidth = 0.03) +
    fill_scale + zoom() + labs(title = "Detroit and inner suburbs")
  p <- (p_state | p_det) + plot_layout(guides = "collect", widths = c(1, 1.15)) +
    plot_annotation(title = title, subtitle = subtitle, caption = caption,
                    theme = theme(plot.title = element_text(face = "bold", size = 13, colour = INK),
                                  plot.subtitle = element_text(size = 9, colour = "grey30"))) &
    map_theme & theme(legend.position = "bottom")
  ggsave(file.path(out, file), p, width = 10, height = 6.2, dpi = 300, bg = "white")
  invisible(p)
}

# ---- M1. Inactivity and walkability ---------------------------------------------
seq_teal <- function(name, limits = NULL) scale_fill_gradientn(
  name = name, colours = c("#F0F7F6", "#B9DDD8", "#5FB0A6", TEAL, "#073B37"), limits = limits,
  guide = guide_colourbar(title.position = "top"))
state_and_detroit("lpa", seq_teal("% of adults with no leisure-time physical activity"),
                  "Inactivity is highest in Detroit's core and in Flint",
                  "No leisure-time physical activity, CDC PLACES 2025 model-based estimates, 2,430 tracts",
                  "map_M1a_inactivity.png")
state_and_detroit("walk", seq_teal("National Walkability Index (1 to 20, population-weighted)"),
                  "Walkability is concentrated in city cores, and Detroit's is high",
                  "EPA National Walkability Index, block groups averaged to tracts by population",
                  "map_M1b_walkability.png")

# ---- M2. Where Model 4 misses: residuals and local clusters ---------------------
m4 <- lm(lpa ~ walk + ns(log_inc, df = 4) + med_age, data = map_dat)
map_dat$resid <- resid(m4)
nb <- poly2nb(map_dat, queen = TRUE)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
moran.test(map_dat$resid, lw, zero.policy = TRUE)          # graded report: about 0.45

# Local Moran's I (LISA): High-High = tracts with large positive residuals next to
# other large positive residuals. p < 0.05 without multiple-testing correction, as is common.
lisa <- localmoran(map_dat$resid, lw, zero.policy = TRUE)
z  <- as.numeric(scale(map_dat$resid))
lz <- lag.listw(lw, z, zero.policy = TRUE)
map_dat$lisa <- case_when(lisa[, 5] >= 0.05 ~ "Not significant",
                          z > 0 & lz > 0 ~ "Higher than predicted, next to higher",
                          z < 0 & lz < 0 ~ "Lower than predicted, next to lower",
                          TRUE ~ "Mixed (outlier)") %>%
  factor(levels = c("Higher than predicted, next to higher", "Lower than predicted, next to lower",
                    "Mixed (outlier)", "Not significant"))
table(map_dat$lisa)
lisa_by_county <- st_drop_geometry(map_dat) %>% count(county, lisa) %>%
  filter(lisa == "Higher than predicted, next to higher") %>% arrange(desc(n))
head(lisa_by_county, 10)

resid_lim <- max(abs(quantile(map_dat$resid, c(0.01, 0.99))))
state_and_detroit("resid",
  scale_fill_gradientn(name = "Model 4 residual (percentage points; actual minus predicted)",
                       colours = c("#2C6E91", "#9CC3D5", "#F7F7F7", "#E3A37A", "#A8431B"),
                       limits = c(-resid_lim, resid_lim), oob = scales::squish,
                       guide = guide_colourbar(title.position = "top")),
  "After income, age and walkability, inactivity is still under-predicted in Detroit and Flint",
  "Residuals cluster in space (Moran's I = 0.45): neighbours share errors, so tracts are not independent",
  "map_M2a_residuals.png")
lisa_cols <- c("Higher than predicted, next to higher" = "#A8431B",
               "Lower than predicted, next to lower" = "#2C6E91",
               "Mixed (outlier)" = "#C9B27C", "Not significant" = "#E5E7EB")
state_and_detroit("lisa", scale_fill_manual(name = NULL, values = lisa_cols, drop = FALSE,
                                            guide = guide_legend(nrow = 2)),
  "The clusters of error the county-clustered interval was reacting to",
  "Local Moran's I of Model 4 residuals, queen contiguity, p < 0.05 (not adjusted for multiple tests)",
  "map_M2b_lisa_clusters.png")

# ---- M3. Geographically weighted regression ---------------------------------------
# For every tract, fit the model on its k nearest tracts (by centroid), weighting closer
# tracts more (adaptive bisquare kernel). The local walkability slope shows where the
# association is negative, near zero or positive. Income enters as log income (linear)
# because a 4-df spline is unstable in small local samples. k is chosen by
# leave-one-out cross-validation.
cent <- st_coordinates(st_centroid(st_geometry(map_dat)))
X <- cbind(1, map_dat$walk, map_dat$log_inc, map_dat$med_age)
y <- map_dat$lpa
D <- as.matrix(dist(cent))
gwr_fit <- function(k, loo = FALSE) {
  n <- nrow(X); B <- matrix(NA, n, ncol(X)); SE <- B; yhat <- numeric(n)
  for (i in seq_len(n)) {
    d <- D[i, ]; h <- sort(d)[k + 1]
    w <- ifelse(d < h, (1 - (d / h)^2)^2, 0)
    if (loo) w[i] <- 0
    XtW <- t(X * w); A <- solve(XtW %*% X)
    b <- A %*% XtW %*% y
    B[i, ] <- b; yhat[i] <- X[i, ] %*% b
    if (!loo) {
      r <- y - X %*% b
      s2 <- sum(w * r^2) / (sum(w) - ncol(X))
      SE[i, ] <- sqrt(diag(A %*% (XtW %*% (X * w)) %*% A) * s2)
    }
  }
  list(B = B, SE = SE, yhat = yhat)
}
ks <- c(40, 50, 60, 75, 100, 150, 200, 300, 450, 600)
cv <- sapply(ks, function(k) sqrt(mean((y - gwr_fit(k, loo = TRUE)$yhat)^2)))
tibble(k = ks, loo_rmse = cv)
k_best <- ks[which.min(cv)]
k_best
g <- gwr_fit(k_best)
map_dat$gwr_walk <- g$B[, 2]
map_dat$gwr_t    <- g$B[, 2] / g$SE[, 2]
map_dat$gwr_class <- case_when(map_dat$gwr_t <= -1.96 ~ "Negative (|t| >= 1.96)",
                               map_dat$gwr_t >=  1.96 ~ "Positive (|t| >= 1.96)",
                               TRUE ~ "Not distinguishable from zero") %>%
  factor(levels = c("Negative (|t| >= 1.96)", "Not distinguishable from zero", "Positive (|t| >= 1.96)"))
global_ols <- coef(lm(lpa ~ walk + log_inc + med_age, data = map_dat))["walk"]
global_ols
summary(map_dat$gwr_walk)
table(map_dat$gwr_class)
gwr_by_county <- st_drop_geometry(map_dat) %>%
  group_by(county) %>%
  summarise(n = n(), median_local_slope = median(gwr_walk),
            share_negative = mean(gwr_class == "Negative (|t| >= 1.96)"),
            share_positive = mean(gwr_class == "Positive (|t| >= 1.96)")) %>%
  filter(n >= 40) %>% arrange(median_local_slope)
gwr_by_county %>% print(n = Inf)
write_csv(gwr_by_county, file.path(out, "table_M3_gwr_by_county.csv"))

slope_lim <- max(abs(quantile(map_dat$gwr_walk, c(0.02, 0.98))))
state_and_detroit("gwr_walk",
  scale_fill_gradientn(name = "Local walkability slope (percentage points of inactivity per index point)",
                       colours = c(TEAL, "#8CC5BC", "#F7F7F7", "#E3A37A", "#A8431B"),
                       limits = c(-slope_lim, slope_lim), oob = scales::squish,
                       guide = guide_colourbar(title.position = "top")),
  "The walkability link is negative in most of Michigan but changes sign inside the Detroit area",
  sprintf("Geographically weighted regression, %d nearest tracts, controls: log income and median age (global slope %.2f)",
          k_best, global_ols),
  "map_M3a_gwr_slope.png")
state_and_detroit("gwr_class",
  scale_fill_manual(name = NULL, drop = FALSE,
                    values = c("Negative (|t| >= 1.96)" = TEAL,
                               "Not distinguishable from zero" = "#E5E7EB",
                               "Positive (|t| >= 1.96)" = "#A8431B")),
  "Where the local slope is clearly different from zero",
  "Local t-statistics from the GWR; pointwise, so read as a pattern, not as tract-by-tract tests",
  "map_M3b_gwr_significance.png")

st_write(map_dat %>% select(GEOID, county, lpa, walk, income, resid, lisa, gwr_walk, gwr_t, gwr_class),
         file.path(out, "tracts_with_results.geojson"), delete_dsn = TRUE, quiet = TRUE)
sink()
