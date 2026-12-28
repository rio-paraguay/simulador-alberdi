"""Alberdi SIN MURO: que se inunda y cuanta agua habria con 10,50, 11 y 12 m en la regla.

Supuesto "sin muro": el agua del rio entra a todo lo que queda por debajo de su nivel.
Calibracion con agua real: Sentinel-1 del 19/12/2026 (regla de Alberdi 8,60 m).
La altura del borde del agua en campo abierto da la altura real del rio ese dia.
Agua(R) = altura del rio el 19/12 + (R - 8,60).
"""
import base64, csv, gzip, json, math, os, ssl, subprocess, urllib.request
import numpy as np
from osgeo import gdal
from scipy import ndimage

gdal.UseExceptions()
ssl._create_default_https_context = ssl._create_unverified_context
gdal.SetConfigOption("GDAL_HTTP_UNSAFESSL", "YES")
gdal.SetConfigOption("GDAL_HTTP_TIMEOUT", "120")
gdal.SetConfigOption("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")

BASE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(BASE, "datos"); W = os.path.join(BASE, "web")
os.makedirs(D, exist_ok=True); os.makedirs(W, exist_ok=True)
BBOX = (-58.22, -26.26, -58.06, -26.12)
REGLA_S1, S1_ID = 8.60, "S1C_IW_GRDH_1SDV_20261219T091200_20261219T091225_010841_015B49_rtc"
ESCENARIOS = [10.5, 11.0, 12.0]
HOY = 10.55
opts = dict(outputBounds=BBOX, outputBoundsSRS="EPSG:4326", dstSRS="EPSG:4326",
            format="GTiff", creationOptions=["COMPRESS=DEFLATE"])

def bajar(url, dst):
    if not os.path.exists(dst):
        subprocess.run(["curl.exe", "-s", "-L", "-m", "1200", "-o", dst, url], check=True)

def warp(dst, src, **kw):
    if not os.path.exists(dst):
        print("Bajando", os.path.basename(dst)); gdal.Warp(dst, src, **opts, **kw)

warp(os.path.join(D, "fabdem.tif"), "/vsizip//vsicurl/https://data.bris.ac.uk/datasets/s5hqmjcdj8yo2ibzi9b4ew3sn/"
     "S30W060-S20W050_FABDEM_V1-2.zip/S27W059_FABDEM_V1-2.tif")
ds = gdal.Open(os.path.join(D, "fabdem.tif")); dem = ds.GetRasterBand(1).ReadAsArray().astype("float32")
gt = ds.GetGeoTransform(); H, Wd = dem.shape
warp(os.path.join(D, "cobertura.tif"), "/vsicurl/https://esa-worldcover.s3.eu-central-1.amazonaws.com/"
     "v200/2021/map/ESA_WorldCover_10m_2021_v200_S27W060_Map.tif", width=Wd, height=H, resampleAlg="mode")
dc = gdal.Open(os.path.join(D, "cobertura.tif")); cob = dc.GetRasterBand(1).ReadAsArray()

# Sentinel-1 del 19/12
s1p = os.path.join(D, "s1_20261219.tif")
if not os.path.exists(s1p):
    tok = json.load(urllib.request.urlopen("https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-1-rtc"))["token"]
    it = json.load(urllib.request.urlopen("https://planetarycomputer.microsoft.com/api/stac/v1/collections/sentinel-1-rtc/items/" + S1_ID))
    print("Bajando Sentinel-1 19/12")
    gdal.Warp(s1p, "/vsicurl/" + it["assets"]["vv"]["href"] + "?" + tok, outputBounds=BBOX, width=Wd, height=H,
              dstSRS="EPSG:4326", resampleAlg="average", format="GTiff", creationOptions=["COMPRESS=DEFLATE"])
dsd = gdal.Open(s1p); vv = dsd.GetRasterBand(1).ReadAsArray().astype("float32")
ok = np.isfinite(vv) & (vv > 0)
db = ndimage.median_filter(np.where(ok, 10 * np.log10(np.maximum(vv, 1e-6)), 0), 3)
agua = ndimage.binary_opening((db < -15) & ok, iterations=1)
g, n = ndimage.label(agua)
tam = ndimage.sum(np.ones_like(dem), g, range(1, n + 1))
rio = g == int(np.argmax(tam)) + 1                     # agua unida al rio el 19/12
print(f"S1 valido {100*ok.mean():.0f}% | agua 19/12 {rio.sum()*0.00079:.1f} km2")

# Edificaciones (Microsoft)
LINKS = os.path.join(D, "ms_links.csv")
bajar("https://minedbuildings.z5.web.core.windows.net/global-buildings/dataset-links.csv", LINKS)
z = 9
def tile(lon, lat):
    s = math.sin(math.radians(lat))
    return int((lon + 180) / 360 * 2**z), int((0.5 - math.log((1 + s) / (1 - s)) / (4 * math.pi)) * 2**z)
x0, y0 = tile(BBOX[0], BBOX[3]); x1, y1 = tile(BBOX[2], BBOX[1])
claves = {"".join(str((1 if x & (1 << (i-1)) else 0) + (2 if y & (1 << (i-1)) else 0)) for i in range(z, 0, -1))
          for x in range(x0, x1+1) for y in range(y0, y1+1)}
lon, lat = [], []
with open(LINKS, encoding="utf-8") as fh:
    for f in csv.DictReader(fh):
        if f["Location"] != "Paraguay" or f["QuadKey"] not in claves: continue
        a = os.path.join(D, "edif_" + f["QuadKey"] + ".csv.gz"); bajar(f["Url"], a)
        with gzip.open(a, "rt", encoding="utf-8") as gz:
            for ln in gz:
                geo = json.loads(ln)["geometry"]
                an = geo["coordinates"][0] if geo["type"] == "Polygon" else geo["coordinates"][0][0]
                cx = sum(p[0] for p in an)/len(an); cy = sum(p[1] for p in an)/len(an)
                if BBOX[0] <= cx <= BBOX[2] and BBOX[1] <= cy <= BBOX[3]: lon.append(cx); lat.append(cy)
lon, lat = np.array(lon), np.array(lat)
ec = np.clip(((lon - gt[0]) / gt[1]).astype(int), 0, Wd-1); ef = np.clip(((lat - gt[3]) / gt[5]).astype(int), 0, H-1)
casas = np.zeros(dem.shape, bool); casas[ef, ec] = True
cerca_casas = ndimage.binary_dilation(casas, iterations=10)     # ~300 m
print("Edificaciones:", len(lon))

# Altura del rio el 19/12: terreno en el borde del agua, en campo abierto lejos del pueblo.
borde = ndimage.binary_dilation(rio, iterations=2) & ~rio
borde &= np.isin(cob, [30, 40, 60, 90]) & ~cerca_casas & ok
z_borde = dem[borde]
Z0 = float(np.median(z_borde))
print(f"Borde del agua 19/12: {borde.sum()} celdas, altura mediana {Z0:.2f} m (p25 {np.percentile(z_borde,25):.2f}, p75 {np.percentile(z_borde,75):.2f})")

# Calibracion final (ver control_s1.py y ver_muro.py):
#  probable: borde del agua del 07/12 (regla 6,22 -> 53,01 m). Con el rio bajo el radar ve mejor el agua.
#            Cuadra con la historia: en 1983 el agua entro al pueblo (suelo 55-57 m).
#  minimo:   borde del agua del 19/12 (regla 8,60 -> 53,78 m). Con pasto inundado el radar ve menos agua.
CAL = {"probable": (53.01, 6.22), "minimo": (53.78, 8.60)}

# WorldPop personas por edificacion
POP = os.path.join(D, "worldpop.tif")
bajar("https://data.worldpop.org/GIS/Population/Global_2015_2030/R2025A/2025/PRY/v1/100m/constrained/pry_pop_2025_CN_100m_R2025A_v1.tif", POP)
pds = gdal.Warp("", POP, format="MEM", outputBounds=BBOX, dstSRS="EPSG:4326"); pgt = pds.GetGeoTransform()
pop = np.clip(np.nan_to_num(pds.GetRasterBand(1).ReadAsArray().astype("float64")), 0, None); pop[pop > 1e6] = 0
pc = np.clip(((lon - pgt[0]) / pgt[1]).astype(int), 0, pds.RasterXSize-1); pf = np.clip(((lat - pgt[3]) / pgt[5]).astype(int), 0, pds.RasterYSize-1)
cel = pf * pds.RasterXSize + pc; cnt = np.bincount(cel, minlength=pop.size)
pers = pop.ravel()[cel] / np.maximum(cnt[cel], 1)

# Escenarios sin muro
CORTES = [0, 1.0, 2.0, 3.0]  # 0-1 m, 1-2, 2-3, >3 (llega al 2do piso)
alt_e = dem[ef, ec]
res = []
for R, cal in [(r, c) for c in ("probable", "minimo") for r in ESCENARIOS + [HOY]]:
    Z = CAL[cal][0] + (R - CAL[cal][1])
    prof = np.clip(Z - alt_e, 0, None)
    moj = prof > 0
    clases = [int(((prof > 0) & (prof < 1)).sum()), int(((prof >= 1) & (prof < 2)).sum()),
              int(((prof >= 2) & (prof < 3)).sum()), int((prof >= 3).sum())]
    res.append({"cal": cal, "regla": R, "agua_msnm": round(Z, 2), "edif": int(moj.sum()), "pers": int(round(pers[moj].sum(), -1)),
                "clases": clases, "pers2piso": int(round(pers[prof >= 3].sum(), -1)),
                "km2": round(float(((Z - dem) > 0).sum() * abs(gt[1]*111.32*math.cos(math.radians(-26.19)) * gt[5]*110.57)), 1)})
    print(f"{cal:8} Regla {R:5.2f} -> agua {Z:.2f} msnm | {moj.sum()} edif con agua, ~{res[-1]['pers']} pers | "
          f"0-1m {clases[0]} · 1-2m {clases[1]} · 2-3m {clases[2]} · >3m {clases[3]} (2do piso)")

# Grilla de profundidad para la pagina: dm sobre la base de 10,50 m (0-250), 255 seco o fuera.
base = 50.0       # piso de la escala
alt = np.clip(np.round((dem - base) * 10), 0, 254).astype("uint8")
mem = gdal.GetDriverByName("MEM").Create("", Wd, H, 1, gdal.GDT_Byte); mem.GetRasterBand(1).WriteArray(alt)
png = os.path.join(D, "alt.png"); gdal.GetDriverByName("PNG").CreateCopy(png, mem, options=["ZLEVEL=9"]); mem = None
oeste, norte = gt[0], gt[3]; este, sur = oeste + gt[1]*Wd, norte + gt[5]*H
with open(os.path.join(W, "datos.js"), "w", encoding="utf-8") as f:
    f.write("window.DATOS=" + json.dumps({
        "png": "data:image/png;base64," + base64.b64encode(open(png, "rb").read()).decode(),
        "w": Wd, "h": H, "bounds": [[sur, oeste], [norte, este]], "base": base, "cal": CAL,
        "hoy": HOY, "esc": res,
        "edif": [[round(a, 5), round(b, 5), round(float(c), 2)] for a, b, c in zip(lat, lon, alt_e)]}, ensure_ascii=False) + ";")
print("Listo")
