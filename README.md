# Walkability and Physical Inactivity in Michigan Census Tracts

**Yumeng Li** · Master of Urban and Regional Planning, University of Michigan · R, Python, spatial statistics

Do people in more walkable neighborhoods get more exercise? Using 2,430 Michigan census tracts, this project links the EPA National Walkability Index to CDC estimates of adults with no leisure-time physical activity, controls for income and age, and then asks where, and through which part of "walkability", the link holds.

![Local walkability slope from a geographically weighted regression](output/extension/map_M3a_gwr_slope.png)

*Local slope of inactivity on walkability (geographically weighted regression, 50 nearest tracts). Teal: more walkable tracts have less inactivity. Rust: the reverse. The link holds across most of Michigan but changes sign within the Detroit area.*

## Key findings

1. **Income hides the relationship.** Without controls, more walkable tracts look *less* active (+0.72 points of inactivity per index point), because Michigan's most walkable tracts are also among its lowest-income ones. Adding income alone flips the sign.
2. **With income and age controlled, the association is negative but small and not settled.** One index point goes with 0.19 percentage points less inactivity (robust 95% CI −0.26 to −0.12), about 0.6 points for one standard deviation. Neighboring tracts share errors (Moran's I = 0.45), and with standard errors clustered by county the interval widens to −0.46 to +0.07. Read this as suggestive evidence, not a firm result.
3. **Land-use mix carries the link; street connectivity and transit do not.** The index is built from four ranked parts. The two land-use-mix parts (jobs-homes mix, job-type mix) are each linked to about 0.2 points less inactivity per rank, and stay clear of zero even with county-clustered errors. Intersection density shows a weak link, transit access none, partly because EPA had no transit stop data for 77% of tracts and gave them all the lowest rank.
4. **The index captures more than street design.** Walkable tracts also have lower smoking rates, by about as much as lower inactivity. Street design should do little to smoking, so the walkability coefficient is likely picking up other differences between places. All results are associations.
5. **Detroit does not follow the state pattern.** Inside Wayne County the walkability slope is +0.14 (95% CI −0.02 to +0.30): no sign of the negative association, and a small positive one cannot be ruled out. Wayne County households are twice as likely to have no car (15% vs 7%); controlling for car ownership moves the slope to +0.06. Walking for transport out of necessity, and street quality the index does not measure, are likely parts of the story.

![Parts of the walkability index](output/extension/fig_E2_index_parts.png)

## Same score, different walk: a 15-minute test

The index gives a neighborhood one number. My instructor suggested checking what that number means on the ground: take two tracts with the same score and map where you can actually walk in 15 minutes (1.2 km on the OpenStreetMap walking network), and see whether a freeway cuts one walk short.

![15-minute walksheds in Ann Arbor and Detroit](output/extension/map_W1_walksheds.png)

| | Ann Arbor, tract 4005 | Detroit, tract 5234 |
|---|---|---|
| National Walkability Index | 15.39 | 15.44 |
| Median household income | $34,000 | $42,000 |
| Adults with no leisure-time physical activity | 20.9% | 32.8% |
| Area reachable in 15 minutes | 2.88 km² | 2.42 km² |
| Share of the 1.2 km circle actually reachable | 64% | 54% |
| Destinations reached (shops, food, schools, clinics, parks, bus stops) | 362 | 139 |
| Freeways within 1.2 km | none | I-75, I-96 (Fisher and Jeffries freeways) |

In Detroit the walk reaches 69% of the circle on the start point's side of the freeways but only 19% beyond them, because the trench can only be crossed at a few bridges. The two tracts score the same on the index, yet the Detroit one reaches less than half as many destinations. This is one concrete reason the index can over-state how walkable a place is, and it fits the weak result inside Wayne County. Caveats: two tracts are an illustration, not a test, and OpenStreetMap is mapped in more detail in some places than others (Ann Arbor's sidewalks and shops are well mapped), which can inflate the gap in destinations.

## Maps

| | |
|---|---|
| ![Inactivity](output/extension/map_M1a_inactivity.png) | ![Walkability](output/extension/map_M1b_walkability.png) |
| **Where inactivity is high:** Detroit's core and Flint | **Where walkability is high:** city cores, including much of Detroit |
| ![Residual clusters](output/extension/map_M2b_lisa_clusters.png) | ![GWR significance](output/extension/map_M3b_gwr_significance.png) |
| **Where the model misses:** clusters of under-predicted inactivity in Detroit, Flint and Saginaw (local Moran's I) | **Where the local slope is clearly non-zero** (GWR t-statistics, pointwise) |

## Data

| Source | Variable | Level |
|---|---|---|
| [CDC PLACES 2025](https://data.cdc.gov/d/yjkw-uj5s) | % of adults with no leisure-time physical activity (`LPA_CrudePrev`); obesity, diabetes, high blood pressure, depression and smoking for the extension | Census tract |
| [EPA Smart Location Database v3](https://www.epa.gov/smartgrowth/smart-location-mapping) | National Walkability Index (1-20) and its four ranked parts; households without a car; population density | Block group, averaged to tracts by population |
| ACS 2019-2023 5-year (tables B19013, B01002) | Median household income, median age | Census tract |
| Census cartographic boundaries 2023 | Tract polygons for the maps | Census tract |
| [OpenStreetMap](https://www.openstreetmap.org/copyright) | Walking network and destinations around two example tracts | Street segment |

**Sample:** 2,430 of Michigan's 2,904 PLACES tracts. EPA uses 2010 block groups and PLACES/ACS use 2020 tracts, so tracts whose boundaries changed do not match. The excluded Wayne County tracts have higher inactivity (35.0%) than the included ones (31.3%), so Detroit's hardest-hit areas are under-represented.

## Methods

- **Graded project (`si544_final.R`):** OLS models built step by step (walkability; + log income; + median age; + natural-spline income), HC3 robust standard errors, diagnostics (VIF, Cook's distance, residual plots), 10-fold cross-validation, income-tercile and Wayne County interactions, Moran's I, county-clustered standard errors, county fixed effects and a spatial error model. A simulation with known coefficients checks that the code recovers them.
- **Extension (`si544_extension.R`):** the walkability index split into its four parts; the same model for five other health outcomes, with smoking as a check on what the index captures; car ownership and the Wayne County slope; metro vs non-metro tracts.
- **15-minute walksheds (`si544_walksheds.py`, Python/osmnx):** network distance of 1,200 m from the walk-network node nearest each tract centroid, walkshed drawn as the reachable streets buffered by 40 m, destinations counted inside it, and the 1.2 km circle split along freeways to compare the near and far sides.
- **Maps (`si544_maps.R`):** choropleths, residual maps, local Moran's I clusters, and a geographically weighted regression (adaptive bisquare kernel, bandwidth of 50 nearest tracts chosen by leave-one-out cross-validation; written out by hand so each step is visible).

## Repository

| File | What it does |
|---|---|
| `si544_final.R` | Graded analysis; writes figures, tables and `results.txt` to `output/` |
| `si544_extension.R` | Extension analyses; writes to `output/extension/` |
| `si544_maps.R` | Maps and GWR; run after `si544_extension.R` |
| `si544_walksheds.py` | 15-minute walksheds for the two example tracts (needs `osmnx`, `geopandas`) |
| `si544_osm_walksheds.json.gz` | OpenStreetMap streets and destinations around the two tracts, from the OSM map API, December 2026 (© OpenStreetMap contributors, ODbL) |
| `places_tract_2025_MI.csv`, `EPA_SLD_v3_MI.csv.gz`, `acs2023_MI_tract.csv` | Input data (the EPA file is gzipped; R reads it directly) |
| `output/` | Results of the graded analysis |
| `output/extension/` | Extension tables (`table_E*.csv`), charts, maps (`map_M*.png`) and printed logs |

## How to run

1. Install R (RStudio optional) and download this repository (**Code → Download ZIP**).
2. Run `si544_final.R`, then `si544_extension.R`, then `si544_maps.R` (in RStudio: **Source with Echo**). Missing packages install automatically; the maps script downloads tract boundaries with `tigris`.
3. For the walksheds: `pip install osmnx geopandas matplotlib`, then `python si544_walksheds.py` (it reads the Census boundary files straight from census.gov if they are not in the folder).
4. The ACS file is included, so no Census API key is needed.

## Feedback that shaped the extension

The graded version (94%) lost points for stating the conclusion too strongly: the county-clustered interval includes zero, and the Wayne County interval does not rule out a positive association. The findings above are worded with that in mind, and the extension tests where the result is robust (land-use mix) and where it is not (the overall index, Detroit).
