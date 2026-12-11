#!/usr/bin/env python3
"""
Stage 1 (draft) of the Pskov center model: Teatralnaya pl. -> pl. Lenina,
Narodnaya st., etc.

Reads  data/osm.json  (Overpass extract) and data/dem.json (SRTM grid),
writes out/unity/{terrain.obj, buildings.obj, roads.json, trees.json, meta.json}

Local frame: X = east, Z = south (Unity left-handed, Y up). Origin at map center.
Units: meters. Terrain vertices are snapped to real OSM geometry (roads, water,
building centroids keep their true DEM elevation); everything else is interpolated.
"""
import json, math, os, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
OUTD = os.path.join(ROOT, "out", "unity")
os.makedirs(OUTD, exist_ok=True)

# ------------------------------------------------------------------ constants
LAT_C, LON_C = 57.81690, 28.33450          # map origin (near Detki park / Okt. pl.)
M_PER_DEG_LAT = 110540.0
M_PER_DEG_LON = 111320.0 * math.cos(math.radians(LAT_C))
MAP_W = 2800.0                             # east-west extent, m
MAP_H = 2800.0                             # north-south extent, m
GRID_N = 140                               # terrain grid resolution (cells per side)
EXAG = 1.0                                 # vertical exaggeration (keep 1 = true heights)
ROAD_HALF = {"primary": 9.0, "secondary": 8.0, "tertiary": 7.0, "residential": 5.0,
             "unclassified": 5.0, "pedestrian": 4.0, "service": 3.0, "footway": 1.6,
             "path": 1.4, "cycleway": 1.4, "steps": 1.6, "living_street": 5.0,
             "primary_link": 8.0}
WATER_DEPTH = 3.5                          # carve river bed below local terrain

def to_xy(lat, lon):
    x = (lon - LON_C) * M_PER_DEG_LON      # east
    z = -(lat - LAT_C) * M_PER_DEG_LAT     # north -> -Z
    return x, z

def to_latlon(x, z):
    return LAT_C - z / M_PER_DEG_LAT, LON_C + x / M_PER_DEG_LON

# ------------------------------------------------------------------ load OSM
osm = json.load(open(os.path.join(DATA, "osm.json")))
nodes = {e["id"]: (e["lat"], e["lon"]) for e in osm["elements"] if e["type"] == "node"}
ways = [e for e in osm["elements"] if e["type"] == "way"]

def way_pts(w):
    return [nodes[i] for i in w.get("nodes", []) if i in nodes]

highways, buildings, waters, greenz = [], [], [], []
for w in ways:
    t = w.get("tags", {})
    pts = way_pts(w)
    if len(pts) < 2:
        continue
    xy = [to_xy(*p) for p in pts]
    if t.get("highway"):
        highways.append({"hw": t["highway"], "name": t.get("name", ""), "xy": xy})
    elif t.get("natural") == "water" or t.get("landuse") == "reservoir" or \
         (t.get("waterway") in ("riverbank", "stream", "canal") and len(pts) >= 3 and
          abs(xy[0][0]-xy[-1][0]) < 1 and abs(xy[0][1]-xy[-1][1]) < 1):
        waters.append({"xy": xy, "name": t.get("name", "")})
    elif t.get("building"):
        xs = [p[0] for p in xy]; zs = [p[1] for p in xy]
        h = None
        try:
            h = float(t.get("height", ""))
        except Exception:
            h = None
        if h is None:
            try:
                lvl = int(t.get("levels", ""))
            except Exception:
                lvl = 0
            btype = t.get("building", "")
            per = lvl if lvl else (5 if btype in ("apartments", "residential") else 2)
            h = max(4.0, per * 3.0)
            if btype in ("cathedral", "church", "chapel", "religious"):
                h = max(h, 25.0)
        area = 0.5 * abs(sum(xs[i]*zs[i+1]-xs[i+1]*zs[i] for i in range(len(xs)-1)))
        buildings.append({"xy": xy, "h": min(h, 60.0), "area": area,
                          "kind": t.get("building", "yes"), "name": t.get("name", "")})
    elif t.get("leisure") in ("park", "garden", "recreation_ground") or \
         t.get("landuse") in ("grass", "forest", "meadow", "recreation_ground"):
        greenz.append({"xy": xy, "kind": t.get("leisure") or t.get("landuse"),
                       "name": t.get("name", "")})

print(f"OSM: {len(highways)} highways, {len(buildings)} buildings, "
      f"{len(waters)} water polygons, {len(greenz)} green")

# --------------------------------------------------------------------- load DEM
try:
    dem = json.load(open(os.path.join(DATA, "dem.json")))
except Exception as e:
    print("DEM missing:", e); sys.exit(1)

drows, dcols = dem["rows"], dem["cols"]
delev = dem["elev"]

def dem_at(lat, lon):
    """Bilinear sample of the coarse SRTM grid."""
    fr = (lat - dem["lat0"]) / dem["dlat"]
    fc = (lon - dem["lon0"]) / dem["dlon"]
    r0 = max(0, min(drows - 2, int(math.floor(fr))))
    c0 = max(0, min(dcols - 2, int(math.floor(fc))))
    tr = min(1.0, max(0.0, fr - r0)); tc = min(1.0, max(0.0, fc - c0))
    a = delev[r0][c0]*(1-tc) + delev[r0][c0+1]*tc
    b = delev[r0+1][c0]*(1-tc) + delev[r0+1][c0+1]*tc
    return a*(1-tr) + b*tr

# ------------------------------------------------------- snap terrain grid to OSM
gx = GRID_N + 1
step_x = MAP_W / GRID_N
step_z = MAP_H / GRID_N

# For each vertex find nearest feature point within its cell -> exact elevation.
cell_features = defaultdict(list)   # (ci,cj) -> [(x,z,elev)]
CS = step_x                          # bucket cell size

def add_snap(x, z, e):
    ci = int((x + MAP_W/2) // CS); cj = int((z + MAP_H/2) // CS)
    cell_features[(ci, cj)].append((x, z, e))

for hwy in highways:
    xy = hwy["xy"]
    for i in range(len(xy)-1):
        x0, z0 = xy[i]; x1, z1 = xy[i+1]
        L = math.hypot(x1-x0, z1-z0)
        n = max(1, int(L/12))
        for k in range(n+1):
            t = k/n
            lat, lon = to_latlon(x0+(x1-x0)*t, z0+(z1-z0)*t)
            add_snap(x0+(x1-x0)*t, z0+(z1-z0)*t, dem_at(lat, lon))
for b in buildings:
    cx = sum(p[0] for p in b["xy"])/len(b["xy"]); cz = sum(p[1] for p in b["xy"])/len(b["xy"])
    lat, lon = to_latlon(cx, cz)
    add_snap(cx, cz, dem_at(lat, lon))

base = [[0.0]*gx for _ in range(gx)]
for j in range(gx):
    for i in range(gx):
        x = -MAP_W/2 + i*step_x; z = -MAP_H/2 + j*step_z
        lat, lon = to_latlon(x, z)
        base[j][i] = dem_at(lat, lon) * EXAG

snapped = [[None]*gx for _ in range(gx)]
R = CS * 1.05
for j in range(gx):
    for i in range(gx):
        x = -MAP_W/2 + i*step_x; z = -MAP_H/2 + j*step_z
        ci = int((x + MAP_W/2) // CS); cj = int((z + MAP_H/2) // CS)
        best = None; bd = R*R
        for dj in (-1, 0, 1):
            for di in (-1, 0, 1):
                for (fx, fz, fe) in cell_features.get((ci+di, cj+dj), ()):
                    dd = (fx-x)**2 + (fz-z)**2
                    if dd < bd:
                        bd = dd; best = fe
        snapped[j][i] = best

H = [[0.0]*gx for _ in range(gx)]
for j in range(gx):
    for i in range(gx):
        H[j][i] = snapped[j][i] if snapped[j][i] is not None else base[j][i]

# small smoothing pass that preserves snapped values
def smooth(H, iters=1):
    for _ in range(iters):
        N = [row[:] for row in H]
        for j in range(1, gx-1):
            for i in range(1, gx-1):
                if snapped[j][i] is not None:
                    continue
                s = H[j][i]*4 + H[j-1][i] + H[j+1][i] + H[j][i-1] + H[j][i+1]
                N[j][i] = s/8.0
        for j in range(gx):
            for i in range(gx):
                H[j][i] = N[j][i]
smooth(H, 2)

# ------------------------------------------------------------- carve water bodies
def poly_inside(poly, x, z):
    inside = False
    n = len(poly)
    for i in range(n):
        x0, z0 = poly[i]; x1, z1 = poly[(i+1) % n]
        if (z0 > z) != (z1 > z):
            xi = x0 + (z - z0)*(x1-x0)/(z1-z0)
            if xi > x:
                inside = not inside
    return inside

def dist_to_polyline(xy, x, z):
    best = 1e18
    for i in range(len(xy)-1):
        x0, z0 = xy[i]; x1, z1 = xy[i+1]
        dx, dz = x1-x0, z1-z0
        L2 = dx*dx + dz*dz
        t = 0.0 if L2 == 0 else max(0.0, min(1.0, ((x-x0)*dx + (z-z0)*dz)/L2))
        px, pz = x0 + dx*t, z0 + dz*t
        best = min(best, math.hypot(x-px, z-pz))
    return best

water_polys = [w for w in waters if len(w["xy"]) >= 3 and
               abs(w["xy"][0][0]-w["xy"][-1][0]) < 1 and abs(w["xy"][0][1]-w["xy"][-1][1]) < 1]
water_lines = [w for w in waters if w not in water_polys]
big_rivers = [w for w in water_polys if
              max(abs(p[0]) for p in w["xy"]) > 60 or
              sum(dist_to_polyline([w["xy"][i], w["xy"][(i+1) % len(w["xy"])]],
                                   sum(p[0] for p in w["xy"])/len(w["xy"]),
                                   sum(p[1] for p in w["xy"])/len(w["xy"]))
                  for i in range(len(w["xy"]))) > 250]

river_mask = [[False]*gx for _ in range(gx)]
for j in range(gx):
    for i in range(gx):
        x = -MAP_W/2 + i*step_x; z = -MAP_H/2 + j*step_z
        for w in big_rivers:
            if poly_inside(w["xy"], x, z) or dist_to_polyline(w["xy"], x, z) < 25:
                river_mask[j][i] = True
                break

if any(any(r) for r in river_mask):
    # river surface level: median elevation on the bank band
    bank = []
    for j in range(gx):
        for i in range(gx):
            if river_mask[j][i]:
                for dj, di in ((1,0),(-1,0),(0,1),(0,-1)):
                    jj, ii = j+dj, i+di
                    if 0 <= jj < gx and 0 <= ii < gx and not river_mask[jj][ii]:
                        bank.append(H[jj][ii])
    bank.sort()
    surf = bank[len(bank)//2] if bank else min(min(r) for r in H)
    for j in range(gx):
        for i in range(gx):
            if river_mask[j][i]:
                H[j][i] = surf - WATER_DEPTH
    print(f"River carved: surface ~{surf:.1f} m, {sum(r.count(True) for r in river_mask)} cells")

# -------------------------------------------------------------------- export obj
def write_obj(path, verts, faces, name):
    with open(path, "w") as f:
        f.write(f"# {name} (stage-1 draft, Pskov center)\n")
        for v in verts:
            f.write(f"v {v[0]:.3f} {v[1]:.3f} {v[2]:.3f}\n")
        for fa in faces:
            f.write(f"f {' '.join(str(k) for k in fa)}\n")

verts = []
for j in range(gx):
    for i in range(gx):
        verts.append((-MAP_W/2 + i*step_x, H[j][i], -MAP_H/2 + j*step_z))
faces = []
for j in range(GRID_N):
    for i in range(GRID_N):
        a = j*gx+i+1; b = a+1; c = a+gx+1; d = a+gx
        faces.append((a, d, c))
        faces.append((a, c, b))
write_obj(os.path.join(OUTD, "terrain.obj"), verts, faces, "terrain")
print(f"terrain.obj: {len(verts)} verts, {len(faces)} tris")

# buildings: prism with roof slightly above ground (ground = mean snapped elev)
bverts, bfaces = [], []
bi = 0
for b in buildings:
    if b["area"] < 25:            # skip tiny sheds for the draft
        continue
    ring = b["xy"]
    if abs(ring[0][0]-ring[-1][0]) < 1e-6 and abs(ring[0][1]-ring[-1][1]) < 1e-6:
        ring = ring[:-1]
    if len(ring) < 3:
        continue
    gsum = 0.0
    for (x, z) in ring:
        lat, lon = to_latlon(x, z)
        gsum += dem_at(lat, lon)
    g = gsum/len(ring)
    bot = g - 0.6
    top = g + b["h"]
    n = len(ring)
    base_i = bi
    for (x, z) in ring:
        bverts.append((x, bot, z)); bi += 1
    for (x, z) in ring:
        bverts.append((x, top, z)); bi += 1
    for k in range(n):
        a = base_i+k+1; bnext = base_i+(k+1)%n+1
        c = base_i+n+k+1; d = base_i+n+(k+1)%n+1
        bfaces.append((a, bnext, d, c))
    # caps (reverse winding so normals face out/down)
    bfaces.append(tuple(range(base_i+n, base_i, -1)))
    bfaces.append(tuple(range(base_i+1, base_i+n+1)))
write_obj(os.path.join(OUTD, "buildings.obj"), bverts, bfaces, "buildings")
print(f"buildings.obj: {len(bverts)//2} buildings")

# roads.json: polylines with sampled elevations (for Unity RoadMesh builder stage 2)
def interp_h(x, z):
    fi = (x + MAP_W/2)/step_x; fj = (z + MAP_H/2)/step_z
    i0 = max(0, min(gx-2, int(fi))); j0 = max(0, min(gx-2, int(fj)))
    ti = fi-i0; tj = fj-j0
    a = H[j0][i0]*(1-ti)+H[j0][i0+1]*ti
    b2 = H[j0+1][i0]*(1-ti)+H[j0+1][i0+1]*ti
    return a*(1-tj)+b2*tj

roads_out = []
for hwy in highways:
    pts = []
    xy = hwy["xy"]
    for i in range(len(xy)-1):
        x0, z0 = xy[i]; x1, z1 = xy[i+1]
        L = math.hypot(x1-x0, z1-z0)
        n = max(1, int(L/8))
        for k in range(n):
            t = k/n
            x = x0+(x1-x0)*t; z = z0+(z1-z0)*t
            pts.append([round(x,2), round(interp_h(x, z),2), round(z,2)])
    pts.append([round(xy[-1][0],2), round(interp_h(*xy[-1]),2), round(xy[-1][1],2)])
    roads_out.append({"hw": hwy["hw"], "name": hwy["name"],
                      "width": ROAD_HALF.get(hwy["hw"], 4.0)*2, "pts": pts})
json.dump(roads_out, open(os.path.join(OUTD, "roads.json", ), "w"))
print("roads.json:", len(roads_out), "polylines")

# trees.json: pseudo-random points inside green polygons + along big streets
import random
random.seed(42)
trees = []
for gz in greenz:
    xy = gz["xy"]
    xs = [p[0] for p in xy]; zs = [p[1] for p in xy]
    if not xs: continue
    x0, x1 = min(xs), max(xs); z0, z1 = min(zs), max(zs)
    span = max(x1-x0, z1-z0)
    density = 1.0/(14*14) if gz["kind"] in ("park","forest","garden") else 1.0/(22*22)
    count = int(span*span*density*0.55)
    for _ in range(count):
        x = random.uniform(x0, x1); z = random.uniform(z0, z1)
        if not poly_inside(xy, x, z):
            continue
        ci = min(gx-1, max(0, int((x+MAP_W/2)//step_x)))
        cj = min(gx-1, max(0, int((z+MAP_H/2)//step_z)))
        if river_mask[cj][ci]:
            continue
        trees.append([round(x,1), round(interp_h(x,z),1), round(z,1),
                      round(random.uniform(4.5, 9.0), 1)])
json.dump(trees, open(os.path.join(OUTD, "trees.json"), "w"))
print("trees.json:", len(trees), "tree spots")

meta = {"origin_lat": LAT_C, "origin_lon": LON_C, "units": "meters",
        "axes": "X=east, Y=up, Z=south (Unity LH)", "map_w": MAP_W, "map_h": MAP_H,
        "grid_n": GRID_N, "vertical_exaggeration": EXAG,
        "min_elev": min(min(r) for r in H), "max_elev": max(max(r) for r in H),
        "n_buildings": len(bverts)//2, "n_roads": len(roads_out), "n_trees": len(trees),
        "landmarks": {
            "Ploschad Lenina": to_xy(57.8190047, 28.3322467),
            "Okttyabrskaya ploshchad (u teatralnoy)": to_xy(57.8169423, 28.3348675),
            "Ploschad Pobedy": to_xy(57.8080204, 28.3396660),
            "Narodnaya st. (north end)": to_xy(57.8214766, 28.3070953),
            "Narodnaya st. (south end)": to_xy(57.8130493, 28.3081829),
            "Detsky park": to_xy(57.8150921, 28.3371545),
        }}
json.dump(meta, open(os.path.join(OUTD, "meta.json"), "w"), indent=1)
print("meta:", meta["min_elev"], "-", meta["max_elev"])
