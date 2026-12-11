#!/usr/bin/env python3
"""Fetch SRTM-30m elevation grid for the Pskov area (Open-Meteo elevation API).

Writes data/dem.json: {lat0, lon0, dlat, dlon, rows, cols, elev[][], valid[]}
One request per latitude row (up to 500 longitude points each) -> ~16 requests.
"""
import json, math, os, sys, time, urllib.parse, urllib.request

LAT0, LAT1 = 57.8040, 57.8295
LON0, LON1 = 28.3180, 28.3500
STEP_LAT = (LAT1 - LAT0) / 28          # ~198 m
MAX_PTS = 100                          # chunk longitudes for safety

def fetch(url):
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "pskov-map-draft/0.1"})
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.load(r)
        except Exception as e:
            print("retry", type(e).__name__, str(e)[:120], file=sys.stderr)
            time.sleep(3 + 3 * attempt)
    raise RuntimeError("failed: " + url)

def main():
    dlat = STEP_LAT
    rows = int(round((LAT1 - LAT0) / dlat)) + 1
    # longitude step so that east-west spacing ~ same meters as north-south
    latmid = (LAT0 + LAT1) / 2
    m_per_deg_lon = 111320.0 * math.cos(math.radians(latmid))
    dlon = (dlat * 110540.0) / m_per_deg_lon
    cols = int(round((LON1 - LON0) / dlon)) + 1
    lons = [LON0 + i * dlon for i in range(cols)]

    elev = [[None] * cols for _ in range(rows)]
    for ri in range(rows):
        la = LAT0 + ri * dlat
        for c0 in range(0, cols, MAX_PTS):
            chunk = lons[c0:c0 + MAX_PTS]
            qs = urllib.parse.urlencode({
                "latitude": ",".join(f"{la:.5f}" for _ in chunk),
                "longitude": ",".join(f"{lo:.5f}" for lo in chunk),
            })
            d = fetch("https://api.open-meteo.com/v1/elevation?" + qs)
            vals = d["elevation"]
            for j, v in enumerate(vals):
                elev[ri][c0 + j] = float(v)
            time.sleep(0.25)
        print(f"row {ri+1}/{rows}", flush=True)

    os.makedirs("data", exist_ok=True)
    json.dump({"lat0": LAT0, "lon0": LON0, "dlat": dlat, "dlon": dlon,
               "rows": rows, "cols": cols, "elev": elev},
              open("data/dem.json", "w"))
    vs = [v for r_ in elev for v in r_]
    print("DEM saved:", rows, "x", cols, "min", min(vs), "max", max(vs))

if __name__ == "__main__":
    main()
