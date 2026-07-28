import geopandas as gpd
import rasterio
from rasterio.mask import mask as rio_mask
import numpy as np
import pandas as pd
import glob
import os

BASE = "/mnt/c/Users/mikeha/Work/Vizz/LEON/Impact_assessment_working/Pilot1-Mining/Transferability/Ahafo/Data/Outputs"
UTM = 32630
CORRIDOR_BUFFER_M = 500  # same buffer used when the reach lines were built into the GEE AOI

up = gpd.read_file(f"{BASE}/ahafo_hydrology.gpkg", layer="upstream_control_reaches")
down = gpd.read_file(f"{BASE}/ahafo_hydrology.gpkg", layer="downstream_influence_reaches")

def zone_polygon(gdf, distance_km):
    row = gdf[gdf["distance_km"] == distance_km].iloc[0]
    geom_utm = gpd.GeoSeries([row.geometry], crs=gdf.crs).to_crs(UTM)
    return geom_utm.buffer(CORRIDOR_BUFFER_M).to_crs(4326).iloc[0]

def zonal_bands(raster_path, polygon):
    with rasterio.open(raster_path) as ds:
        out, _ = rio_mask(ds, [polygon], crop=True, filled=True, nodata=255)
        exceed, hotspot, valid = out[0], out[1], out[2]
    v = valid == 1
    return exceed[v], hotspot[v]

def compute_wqri(exceed_u, hot_u, exceed_d, hot_d, weights):
    wH, wP, wS = weights
    n_water_u, n_water_d = hot_u.size, hot_d.size
    n_hot_u, n_hot_d = int((hot_u == 1).sum()), int((hot_d == 1).sum())
    HFI_U = n_hot_u / n_water_u if n_water_u else np.nan
    HFI_D = n_hot_d / n_water_d if n_water_d else np.nan
    ER = HFI_D / HFI_U if HFI_U and HFI_U > 0 else np.inf
    SEI = ER / (ER + 1) if np.isfinite(ER) else 1.0
    hot_exceed_d = exceed_d[hot_d == 1]
    PDI = hot_exceed_d.mean() / 12 if hot_exceed_d.size else 0.0
    WQRI = wH * HFI_D + wP * PDI + wS * SEI
    return dict(HFI_U=HFI_U, HFI_D=HFI_D, ER=ER, SEI=SEI, PDI=PDI, WQRI=WQRI,
                n_water_u=n_water_u, n_water_d=n_water_d, n_hot_u=n_hot_u, n_hot_d=n_hot_d)

def risk_class(w):
    if w < 0.25: return "Low"
    if w < 0.50: return "Moderate"
    if w < 0.75: return "High"
    return "Very High"

WEIGHT_SCHEMES = {"equal_thirds": (1/3, 1/3, 1/3), "atbd_example_0.4_0.3_0.3": (0.4, 0.3, 0.3)}

rasters = sorted(glob.glob(f"{BASE}/GEE_exports/AnnualHotspot_ExceedCount_ValidMask_*_NDTI.tif"))
rows = []
for rpath in rasters:
    year = int(os.path.basename(rpath).split("_")[-2])
    for dist in (5, 10, 15):
        poly_u = zone_polygon(up, dist)
        poly_d = zone_polygon(down, dist)
        exceed_u, hot_u = zonal_bands(rpath, poly_u)
        exceed_d, hot_d = zonal_bands(rpath, poly_d)
        for scheme_name, weights in WEIGHT_SCHEMES.items():
            r = compute_wqri(exceed_u, hot_u, exceed_d, hot_d, weights)
            r.update(year=year, reach_km=dist, weighting=scheme_name,
                      risk=risk_class(r["WQRI"]))
            rows.append(r)

df = pd.DataFrame(rows)
cols = ["year", "reach_km", "weighting", "HFI_D", "HFI_U", "SEI", "PDI", "WQRI", "risk",
        "n_water_d", "n_hot_d", "n_water_u", "n_hot_u"]
df = df[cols].round(4)
df.to_csv(f"{BASE}/WQRI_Summary_Table_Ahafo.csv", index=False)
print(df.to_string(index=False))
