"""
SI 544 Final Project -- Extension: what can you actually reach on foot in 15 minutes?
Yumeng Li

Follows the instructor's suggestion: take two Michigan tracts with almost the same EPA
National Walkability Index, map what is reachable on foot in 15 minutes on the
OpenStreetMap walking network, and check whether a freeway cuts one of the walks short.

  Ann Arbor, tract 4005 (26161400500): walkability 15.39, no freeway within 3 km
  Detroit,   tract 5234 (26163523400): walkability 15.44, crossed by I-75 (Fisher Freeway)

Method
  * Walking network: OpenStreetMap, downloaded from the OSM map API (api.openstreetmap.org)
    for a ~4 x 4 km box around each tract and saved as si544_osm_walksheds.json. Ways tagged
    as motorways, motorway ramps, private, foot=no, construction or proposed are dropped;
    the rest becomes a graph with osmnx.
  * Start point: the walk-network node nearest to the tract's centroid.
  * 15 minutes at 4.8 km/h = 1,200 m of network distance.
  * Walkshed: every network edge reachable within 1,200 m, buffered by 40 m and merged.
  * "Detour index": walkshed area / area of a 1,200 m straight-line circle. 1.0 would mean
    you could walk in every direction as the crow flies.
  * Destinations: OSM shops, food and drink places, schools, clinics, pharmacies, grocery
    stores, parks and transit stops inside each walkshed.
  * Freeways: Census TIGER/Line 2023 primary roads (limited-access, MTFCC S1100).
Needs: pip install osmnx geopandas matplotlib (osmnx >= 2.0). Run from the project folder.
The OSM file holds OpenStreetMap data (c) OpenStreetMap contributors, ODbL.
"""
import gzip
import json
import os
import geopandas as gpd
import matplotlib.pyplot as plt
import networkx as nx
import osmnx as ox
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

OUT = "output/extension"
os.makedirs(OUT, exist_ok=True)
CRS = 3078                      # Michigan GeoRef, meters
WALK_M = 1200                   # 15 min x 80 m/min
TRACTS = {"26161400500": "Ann Arbor, tract 4005",
          "26163523400": "Detroit, tract 5234"}
OSM_KEY = {"26161400500": "annarbor", "26163523400": "detroit"}
OSM_FILE = "si544_osm_walksheds.json"
OSM = (json.load(open(OSM_FILE)) if os.path.exists(OSM_FILE)
       else json.load(gzip.open(OSM_FILE + ".gz", "rt")))   # GitHub copy is gzipped
NOT_WALK = {"motorway", "motorway_link", "construction", "proposed", "abandoned", "raceway",
            "platform", "bus_guideway", "escape", "razed"}
TEAL, INK, RUST = "#0F766E", "#1F2937", "#A8431B"
ox.settings.use_cache = True
ox.settings.log_console = False

# Census files: read the local copies if present, otherwise read them straight from census.gov
TRACT_SRC = ("cb/cb_2023_26_tract_500k.shp" if os.path.exists("cb/cb_2023_26_tract_500k.shp") else
             "https://www2.census.gov/geo/tiger/GENZ2023/shp/cb_2023_26_tract_500k.zip")
ROAD_SRC = ("roads/tl_2023_26_prisecroads.shp" if os.path.exists("roads/tl_2023_26_prisecroads.shp") else
            "https://www2.census.gov/geo/tiger/TIGER2023/PRISECROADS/tl_2023_26_prisecroads.zip")
tracts = gpd.read_file(TRACT_SRC).to_crs(CRS)
roads = gpd.read_file(ROAD_SRC).to_crs(CRS)
freeways = roads[roads["MTFCC"] == "S1100"]
data = pd.read_csv(f"{OUT}/tract_data_extension.csv", dtype={"GEOID_tract": str})



def osm_graph(key):
    """Walkable OSM ways -> osmnx MultiDiGraph (both directions, edge lengths in meters)."""
    d = OSM[key]
    coords = {n[0]: (n[1], n[2]) for n in d["nodes"]}
    G = nx.MultiDiGraph(crs="EPSG:4326")
    for wid, nodes, tags in d["ways"]:
        hw = tags.get("highway")
        if (not hw or hw in NOT_WALK or tags.get("area") == "yes" or tags.get("foot") == "no"
                or tags.get("access") in ("private", "no") and tags.get("foot") not in ("yes", "designated")):
            continue
        nodes = [n for n in nodes if n in coords]
        for u, v in zip(nodes[:-1], nodes[1:]):
            for a in (u, v):
                if a not in G:
                    G.add_node(a, y=coords[a][0], x=coords[a][1])
            G.add_edge(u, v, osmid=wid, highway=hw)
            G.add_edge(v, u, osmid=wid, highway=hw)
    G = ox.distance.add_edge_lengths(G)
    return G


def osm_destinations(key):
    """Tagged shops, food and drink, schools, clinics, parks and bus stops as points."""
    d = OSM[key]
    coords = {n[0]: (n[1], n[2]) for n in d["nodes"]}
    rows = [(n[3], n[2], n[1]) for n in d["nodes"] if n[3]]
    for wid, nodes, tags in d["ways"]:                       # shops/parks drawn as areas
        if tags.get("highway") or not tags:
            continue
        pts = [coords[n] for n in nodes if n in coords]
        if pts:
            rows.append((tags, sum(p[1] for p in pts) / len(pts), sum(p[0] for p in pts) / len(pts)))
    def kind(t):
        if t.get("shop"): return "shop"
        if t.get("amenity") in ("restaurant", "cafe", "fast_food", "bar"): return "food and drink"
        if t.get("amenity") in ("school", "library", "community_centre"): return "school or library"
        if t.get("amenity") in ("pharmacy", "clinic", "doctors"): return "health"
        if t.get("leisure"): return "park or recreation"
        if t.get("highway") == "bus_stop": return "bus stop"
        return "other services"
    g = gpd.GeoDataFrame({"kind": [kind(t) for t, _, _ in rows], "name": [t.get("name") for t, _, _ in rows]},
                         geometry=gpd.points_from_xy([r[1] for r in rows], [r[2] for r in rows]), crs=4326)
    return g.to_crs(CRS)


def walkshed(geoid):
    poly = tracts.loc[tracts["GEOID"] == geoid, "geometry"].iloc[0]
    centre = poly.centroid
    G = osm_graph(OSM_KEY[geoid])
    Gp = ox.project_graph(G, to_crs=f"EPSG:{CRS}")
    origin = ox.distance.nearest_nodes(Gp, centre.x, centre.y)
    reach = nx.single_source_dijkstra_path_length(Gp, origin, cutoff=WALK_M, weight="length")
    sub = Gp.subgraph(reach.keys())
    edges = ox.graph_to_gdfs(sub, nodes=False)
    shed = edges.buffer(40).union_all()
    circle = centre.buffer(WALK_M)

    feats = osm_destinations(OSM_KEY[geoid])
    in_shed = feats[feats.within(shed)]
    in_circle = feats[feats.within(circle)]

    fw_near = freeways[freeways.intersects(circle)]
    # Freeway as a barrier: split the 1.2 km circle along the freeways and compare how much of
    # the near side (where the start point is) and the far side the 15-minute walk reaches.
    near_share = far_share = None
    if len(fw_near):
        pieces = circle.difference(fw_near.buffer(25).union_all())
        parts = list(pieces.geoms) if pieces.geom_type == "MultiPolygon" else [pieces]
        near = [q for q in parts if q.distance(centre) < 1]
        far = [q for q in parts if q.distance(centre) >= 1]
        if near and far:
            near_poly = near[0]
            far_area = sum(q.area for q in far)
            near_share = round(shed.intersection(near_poly).area / near_poly.area, 2)
            far_share = round(sum(shed.intersection(q).area for q in far) / far_area, 2)
    all_edges = ox.graph_to_gdfs(Gp, nodes=False)
    row = data.loc[data["GEOID_tract"] == geoid].iloc[0]
    stats = {"tract": TRACTS[geoid], "GEOID": geoid, "walkability": round(row["walk"], 2),
             "median_income": int(row["income"]), "pct_inactive": row["lpa"],
             "pct_no_car": round(row["pct_no_car"], 1),
             "walkshed_km2": round(shed.area / 1e6, 2),
             "detour_index": round(shed.intersection(circle).area / circle.area, 2),
             "street_km_reached": round(edges["length"].sum() / 2000, 1),   # each street is stored in both directions
             "destinations_reached": len(in_shed),
             **{f"reached_{k.replace(' ', '_')}": int((in_shed["kind"] == k).sum())
                for k in ["shop", "food and drink", "school or library", "health", "park or recreation", "bus stop"]},
             "destinations_within_1200m_crow_flies": len(in_circle),
             "share_reached_near_side_of_freeway": near_share,
             "share_reached_far_side_of_freeway": far_share,
             "freeways_in_circle": "; ".join(sorted(set(fw_near["FULLNAME"].dropna()))) or "none"}
    return dict(stats=stats, poly=poly, centre=centre, shed=shed, circle=circle,
                all_edges=all_edges, edges=edges, fw=fw_near, dest=in_shed)


results = {g: walkshed(g) for g in TRACTS}
table = pd.DataFrame([r["stats"] for r in results.values()])
print(table.T.to_string())
table.to_csv(f"{OUT}/table_W1_walksheds.csv", index=False)

fig, axes = plt.subplots(1, 2, figsize=(12, 6.6))
for ax, (g, r) in zip(axes, results.items()):
    c = r["circle"]
    x0, y0, x1, y1 = c.buffer(150).bounds
    r["all_edges"].plot(ax=ax, color="#D1D5DB", linewidth=0.5)
    gpd.GeoSeries([c], crs=CRS).boundary.plot(ax=ax, color="grey", linewidth=0.8, linestyle="--")
    gpd.GeoSeries([r["shed"]], crs=CRS).plot(ax=ax, color=TEAL, alpha=0.18)
    r["edges"].plot(ax=ax, color=TEAL, linewidth=1.0)
    gpd.GeoSeries([r["poly"]], crs=CRS).boundary.plot(ax=ax, color=INK, linewidth=1.2)
    if len(r["fw"]):
        r["fw"].plot(ax=ax, color=RUST, linewidth=3.2, alpha=0.9)
    if len(r["dest"]):
        r["dest"].plot(ax=ax, color=INK, markersize=7, zorder=5)
    ax.scatter([r["centre"].x], [r["centre"].y], s=70, color="white", edgecolor=INK, zorder=6)
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_axis_off()
    s = r["stats"]
    extra = (f"\nBeyond the freeways: {s['share_reached_far_side_of_freeway']:.0%} of the circle reached "
             f"(near side: {s['share_reached_near_side_of_freeway']:.0%})"
             if s["share_reached_far_side_of_freeway"] is not None else "\nNo freeway within 1.2 km")
    ax.set_title(f"{s['tract']}\nWalkability {s['walkability']}  |  {s['walkshed_km2']} km\u00b2 reachable"
                 f"  |  {s['destinations_reached']} destinations" + extra, fontsize=11, color=INK, loc="left")
handles = [Line2D([], [], color=TEAL, lw=2, label="Streets and paths reachable in 15 min (1.2 km)"),
           Line2D([], [], color="grey", lw=1, ls="--", label="1.2 km straight-line circle"),
           Line2D([], [], color=RUST, lw=3, label="Limited-access freeway"),
           Line2D([], [], color=INK, lw=1.2, label="Tract boundary"),
           Line2D([], [], marker="o", color=INK, lw=0, markersize=4, label="Shops, food, schools, clinics, parks, bus stops")]
fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=9)
fig.suptitle("Same walkability score, different 15-minute walks: I-75 cuts the Detroit walk short", fontsize=15, fontweight="bold",
             color=INK, x=0.02, ha="left")
fig.text(0.02, 0.905, "Walking network and destinations: OpenStreetMap contributors. Freeways: Census TIGER/Line 2023. "
         "Walkability: EPA Smart Location Database v3.", fontsize=8.5, color="grey")
fig.subplots_adjust(left=0.02, right=0.98, top=0.80, bottom=0.12, wspace=0.05)
fig.savefig(f"{OUT}/map_W1_walksheds.png", dpi=250, facecolor="white")
print("saved", f"{OUT}/map_W1_walksheds.png")
