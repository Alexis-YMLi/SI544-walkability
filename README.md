# Walkability and Physical Inactivity in Michigan Census Tracts

SI 544 Final Project, Yumeng Li, University of Michigan, December 2026

**Research question:** In Michigan census tracts, is higher walkability associated with a lower share of adults who report no leisure-time physical activity, after controlling for median household income and median age?

**Main result:** In the main model (Model 4, income modeled with a natural spline), a one-point higher National Walkability Index score is associated with a 0.19 percentage point lower inactivity rate (95% CI: −0.264 to −0.122, n = 2,430 tracts). After accounting for spatial autocorrelation (county fixed effects, spatial error model), a more reliable estimate is 0.10 to 0.15 percentage points. The association appears only in middle- and high-income tracts and outside Wayne County.

## Files

| File | What it is |
|---|---|
| `si544_final.R` | The full analysis. Runs start to finish and writes every figure and table to `output/`. |
| `places_tract_2025_MI.csv` | CDC PLACES 2025, census tract, Michigan rows |
| `EPA_SLD_v3_MI.csv.gz` | EPA Smart Location Database v3, Michigan block groups, with a rebuilt `GEOID_bg` column (gzipped to fit GitHub's upload limit; the script reads it directly, no need to unzip) |
| `acs2023_MI_tract.csv` | ACS 2019–2023 5-year estimates: median household income (B19013) and median age (B01002) |
| `output/` | Figures (`figure1_report.png` is Figure 1 of the report), regression tables and the printed log (`results.txt`) |

## Data sources

- **Outcome:** CDC PLACES 2025 release, census tract data (GIS friendly format), `LPA_CrudePrev` = % of adults with no leisure-time physical activity. https://data.cdc.gov/d/yjkw-uj5s (filtered to `StateAbbr = MI`)
- **Walkability:** U.S. EPA Smart Location Database v3, `NatWalkInd` (National Walkability Index, 1–20). https://www.epa.gov/smartgrowth/smart-location-mapping. Block groups are aggregated to tracts with a population-weighted mean.
- **Controls:** U.S. Census Bureau, American Community Survey 2019–2023 5-year estimates, tables B19013 and B01002, downloaded with the `tidycensus` R package.

## How to run

1. Install R (and optionally RStudio).
2. Download this repository (green **Code** button → **Download ZIP**) and keep the data files in the same folder as `si544_final.R`.
3. Open `si544_final.R` in RStudio and click **Source**. Missing packages are installed automatically.
4. Results appear in `output/`; the full printed log is `output/results.txt`.

The ACS file is already included, so no Census API key is needed. To download it again, delete `acs2023_MI_tract.csv` and store a free key once with `tidycensus::census_api_key("YOUR_KEY", install = TRUE)`. The optional spatial section also uses `tigris`, `sf`, `spdep` and `spatialreg` to download tract boundaries.

## Methods in brief

OLS regression with variables added step by step (walkability only; + log income; + median age; + income spline), HC3 robust standard errors, residual diagnostics, VIF and Cook's distance, 10-fold cross-validation, income-tercile and Wayne County interaction models, Moran's I, county-clustered standard errors, county fixed effects and a spatial error model. A simulation with known coefficients checks that the code recovers them (Appendix A of the report).
