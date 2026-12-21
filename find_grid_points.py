"""Step 1 helper: find which ERA5 wave grid points near Bangladesh have data, and their depths.
Usage:  python find_grid_points.py
It asks Open-Meteo for one day (1 Jan 2000) at every 0.5-degree point between 18-22 N and 88-92.5 E,
and prints the wave height there. Points on land return no data or snap to a nearby sea point.
Then it prints the ETOPO 2022 depth at each point (needs data/etopo2022_1min.csv from
bob_wave_energy.py, or run that first)."""
import json, itertools, urllib.request, os
import numpy as np, pandas as pd

lats = [x / 2 for x in range(36, 45)]       # 18.0 ... 22.0
lons = [x / 2 for x in range(176, 186)]     # 88.0 ... 92.5
pts = list(itertools.product(lats, lons))
url = ("https://marine-api.open-meteo.com/v1/marine?"
       f"latitude={','.join(str(p[0]) for p in pts)}&longitude={','.join(str(p[1]) for p in pts)}"
       "&start_date=2000-01-01&end_date=2000-01-01&hourly=wave_height,wave_period&models=era5_ocean")
data = json.load(urllib.request.urlopen(url, timeout=120))

et = pd.read_csv("data/etopo2022_1min.csv", skiprows=[1]) if os.path.exists("data/etopo2022_1min.csv") else None
print("asked_lat asked_lon -> returned_lat returned_lon  Hs(m)  depth_at_point(m)  sea_fraction_of_cell")
for (la, lo), r in zip(pts, data):
    hs = r["hourly"]["wave_height"][0]
    line = f"{la:5.1f} {lo:5.1f} -> {r['latitude']:5.1f} {r['longitude']:5.1f}  {hs}"
    if et is not None:
        pt = et[(abs(et.latitude - la) < 0.01) & (abs(et.longitude - lo) < 0.01)].z
        box = et[(abs(et.latitude - la) <= 0.25) & (abs(et.longitude - lo) <= 0.25)].z
        line += f"  {(-pt.iloc[0]) if len(pt) else np.nan:7.0f}  {(box < 0).mean():.2f}"
    print(line)
