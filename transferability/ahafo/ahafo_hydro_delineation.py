import geopandas as gpd
import pandas as pd
import numpy as np
from shapely.geometry import Point, LineString, MultiLineString
from shapely.ops import linemerge, substring

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)

HYDROBASE = "/mnt/c/Users/mikeha/Work/Vizz/LEON/Impact_assessment_working/Pilot1-Mining/Transferability/Catoca/Data/Data/Inputs"
OUTBASE = "/mnt/c/Users/mikeha/Work/Vizz/LEON/Impact_assessment_working/Pilot1-Mining/Transferability/Ahafo/Data/Outputs"
RIV_PATH = f"{HYDROBASE}/HydroRIVERS/HydroRIVERS_v10_af_shp/HydroRIVERS_v10_af.shp"
BAS_PATH = f"{HYDROBASE}/HydroBASINS/hybas_af_lev07_v1c.shp"

UTM = 32630  # UTM zone 30N, appropriate for Ghana ~2W

mine_lonlat = (-2.363761, 7.027456)
mine_pt_geo = gpd.GeoSeries([Point(*mine_lonlat)], crs=4326)

# ---------------------------------------------------------------------------
# 1) Load river network in a generous bbox around the mine, build routing graph
# ---------------------------------------------------------------------------
rivers = gpd.read_file(RIV_PATH, bbox=(-2.9, 6.5, -1.9, 7.5)).to_crs(UTM)
mine_pt = mine_pt_geo.to_crs(UTM).iloc[0]

rivers = rivers.set_index("HYRIV_ID", drop=False)
next_down = rivers["NEXT_DOWN"].to_dict()
upland = rivers["UPLAND_SKM"].to_dict()
length_km = rivers["LENGTH_KM"].to_dict()

# reverse graph: reach_id -> list of reach_ids flowing INTO it
upstream_of = {}
for rid, nd in next_down.items():
    if nd != 0 and nd in rivers.index:
        upstream_of.setdefault(nd, []).append(rid)

# ---------------------------------------------------------------------------
# 2) Identify the reach nearest the mine (local headwater tributary)
# ---------------------------------------------------------------------------
rivers["dist_to_mine_m"] = rivers.geometry.distance(mine_pt)
nearest_id = rivers["dist_to_mine_m"].idxmin()
print("Nearest reach to mine:", nearest_id, "dist_m=", rivers.loc[nearest_id, "dist_to_mine_m"],
      "upland_skm=", upland[nearest_id])

# ---------------------------------------------------------------------------
# 3) Walk downstream from the nearest reach until UPLAND_SKM jumps sharply
#    (i.e. until the local tributary joins a much larger mainstem) -> that
#    junction is the operational outlet point (OP), following the same logic
#    used for Jequitinhonha (Piaui->Jequitinhonha) and Catoca (Lova->Tshikapa).
# ---------------------------------------------------------------------------
JUMP_RATIO = 5.0  # next reach's upland area at least 5x the current -> tributary junction
path = [nearest_id]
cur = nearest_id
while True:
    nd = next_down.get(cur, 0)
    if nd == 0 or nd not in rivers.index:
        break
    if upland[nd] >= JUMP_RATIO * max(upland[cur], 1e-6):
        op_reach_up = cur     # last small-tributary reach
        op_reach_down = nd    # first mainstem reach
        break
    path.append(nd)
    cur = nd

print("OP is the junction between tributary reach", op_reach_up, "(upland",
      upland[op_reach_up], "km2) and mainstem reach", op_reach_down, "(upland", upland[op_reach_down], "km2)")

# OP coordinate = shared vertex (end of tributary reach == start of mainstem reach)
trib_geom = rivers.loc[op_reach_up, "geometry"]
main_first_geom = rivers.loc[op_reach_down, "geometry"]
op_point = Point(trib_geom.coords[-1])
print("OP coordinate (UTM):", op_point, " matches mainstem start:", Point(main_first_geom.coords[0]))

# ---------------------------------------------------------------------------
# 4) Trace the mainstem DOWNSTREAM from OP by cumulative distance (5/10/15 km)
# ---------------------------------------------------------------------------
def trace_downstream(start_id, max_km):
    """Return list of (reach_id, geometry) from start_id downstream up to max_km."""
    collected = []
    cum = 0.0
    cur = start_id
    while cur in rivers.index and cum < max_km:
        geom = rivers.loc[cur, "geometry"]
        seg_len = length_km[cur]
        if cum + seg_len > max_km:
            # clip this segment proportionally
            frac = (max_km - cum) / seg_len
            geom = substring(geom, 0, frac, normalized=True)
        collected.append(geom)
        cum += seg_len
        cur = next_down.get(cur, 0)
        if cur == 0:
            break
    return collected

def trace_upstream(start_geom_end_id, max_km):
    """From the reach whose downstream end is OP, trace upstream along the
    largest-UPLAND_SKM parent at every junction (i.e. follow the main channel)."""
    collected = []
    cum = 0.0
    cur = start_geom_end_id
    while cum < max_km:
        geom = rivers.loc[cur, "geometry"]
        seg_len = length_km[cur]
        if cum + seg_len > max_km:
            frac = (max_km - cum) / seg_len
            geom = substring(geom, 1 - frac, 1, normalized=True)
        collected.append(geom)
        cum += seg_len
        parents = upstream_of.get(cur, [])
        if not parents:
            break
        cur = max(parents, key=lambda r: upland.get(r, 0))
    return collected

down_5 = trace_downstream(op_reach_down, 5)
down_10 = trace_downstream(op_reach_down, 10)
down_15 = trace_downstream(op_reach_down, 15)

# The upstream CONTROL zone must continue along the same hydrological main
# channel that the downstream reach belongs to -- NOT back up the mine's own
# small tributary (op_reach_up), which is a different, much smaller stream
# that happens to define where the OP sits. At the OP junction, pick the
# sibling inflow with the largest upstream drainage area as the mainstem
# continuation upstream of the confluence.
op_siblings = upstream_of.get(op_reach_down, [])
upstream_mainstem_start = max(
    [r for r in op_siblings if r != op_reach_up], key=lambda r: upland.get(r, 0)
)
print("Upstream mainstem continuation (not the mine's tributary):", upstream_mainstem_start,
      "upland_skm=", upland[upstream_mainstem_start])

up_5 = trace_upstream(upstream_mainstem_start, 5)
up_10 = trace_upstream(upstream_mainstem_start, 10)
up_15 = trace_upstream(upstream_mainstem_start, 15)

print("downstream 15km total length check (km):", sum(g.length for g in down_15) / 1000.0)
print("upstream 15km total length check (km):", sum(g.length for g in up_15) / 1000.0)

# ---------------------------------------------------------------------------
# 5) Assemble output layers matching the Catoca GeoPackage structure
# ---------------------------------------------------------------------------
def merge_lines(geoms):
    return linemerge(MultiLineString(geoms)) if len(geoms) > 1 else geoms[0]

downstream_reaches = gpd.GeoDataFrame(
    {"zone": ["downstream"] * 3, "distance_km": [5, 10, 15]},
    geometry=[merge_lines(down_5), merge_lines(down_10), merge_lines(down_15)],
    crs=UTM,
)
upstream_reaches = gpd.GeoDataFrame(
    {"zone": ["upstream"] * 3, "distance_km": [5, 10, 15]},
    geometry=[merge_lines(up_5), merge_lines(up_10), merge_lines(up_15)],
    crs=UTM,
)

mainstem_route = gpd.GeoDataFrame(
    {"name": ["mainstem_route"]},
    geometry=[merge_lines(up_15 + down_15)],
    crs=UTM,
)

# mainstem network: all reaches sharing the same MAIN_RIV as the mainstem reach, within the AOI buffer
main_riv_id = rivers.loc[op_reach_down, "MAIN_RIV"]
aoi_buffer = op_point.buffer(20000)  # 20 km buffer around OP for context
mainstem_network = rivers[(rivers["MAIN_RIV"] == main_riv_id) & (rivers.geometry.intersects(aoi_buffer))].copy()
mainstem_network.index.name = None
mainstem_network = mainstem_network.reset_index(drop=True)

outlet_point_snapped = gpd.GeoDataFrame(
    {"name": ["Snapped outlet point"], "point_type": ["snapped_outlet_point"]},
    geometry=[op_point], crs=UTM,
)

mine_gdf = gpd.GeoDataFrame(
    {"mine_name": ["Newmont Ahafo Gold Mine"], "country": ["Ghana"], "mine_type": ["Gold"]},
    geometry=[Point(*mine_lonlat)], crs=4326,
)

# ---------------------------------------------------------------------------
# 6) Watershed delineation (HydroBASINS level 7 unit containing the mine)
# ---------------------------------------------------------------------------
basins = gpd.read_file(BAS_PATH, bbox=(-2.9, 6.5, -1.9, 7.5))
mine_pt_geo4326 = mine_pt_geo.iloc[0]
watershed = basins[basins.geometry.contains(mine_pt_geo4326)].copy()
print("watershed level7 units containing mine:", len(watershed))

# GEE AOI: buffer around the full upstream+downstream corridor
gee_aoi = gpd.GeoDataFrame(
    {"name": ["gee_aoi"]},
    geometry=[merge_lines(up_15 + down_15).buffer(500)],  # 500 m corridor buffer
    crs=UTM,
).to_crs(4326)

# ---------------------------------------------------------------------------
# 7) Write outputs
# ---------------------------------------------------------------------------
import os
os.makedirs(OUTBASE, exist_ok=True)

hydro_gpkg = f"{OUTBASE}/ahafo_hydrology.gpkg"
watershed.to_crs(4326).to_file(hydro_gpkg, layer="watershed_level7", driver="GPKG")
outlet_point_snapped.to_crs(4326).to_file(hydro_gpkg, layer="outlet_point_snapped", driver="GPKG")
mainstem_network.to_crs(4326).to_file(hydro_gpkg, layer="mainstem_network", driver="GPKG")
mainstem_route.to_crs(4326).to_file(hydro_gpkg, layer="mainstem_route", driver="GPKG")
upstream_reaches.to_crs(4326).to_file(hydro_gpkg, layer="upstream_control_reaches", driver="GPKG")
downstream_reaches.to_crs(4326).to_file(hydro_gpkg, layer="downstream_influence_reaches", driver="GPKG")
gee_aoi.to_file(hydro_gpkg, layer="gee_aoi", driver="GPKG")

mine_gpkg = f"{OUTBASE}/ahafo_mine.gpkg"
mine_gdf.to_file(mine_gpkg, layer="ahafo_mine", driver="GPKG")

print("\nWrote:", hydro_gpkg)
print("Wrote:", mine_gpkg)

op_geo = outlet_point_snapped.to_crs(4326).geometry.iloc[0]
print("\nOP (lon, lat):", op_geo.x, op_geo.y)
print("GEE AOI bounds (lon/lat):", gee_aoi.total_bounds)
