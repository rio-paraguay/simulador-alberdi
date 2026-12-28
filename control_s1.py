import json, ssl, urllib.request, os
import numpy as np
from osgeo import gdal
from scipy import ndimage
gdal.UseExceptions(); ssl._create_default_https_context = ssl._create_unverified_context
gdal.SetConfigOption("GDAL_HTTP_UNSAFESSL", "YES"); gdal.SetConfigOption("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
D = r"S:\proyectos\simulacion-alberdi\datos"
BBOX = (-58.22, -26.26, -58.06, -26.12)
ds = gdal.Open(D + r"\fabdem.tif"); dem = ds.GetRasterBand(1).ReadAsArray(); H, W = dem.shape
dc = gdal.Open(D + r"\cobertura.tif"); cob = dc.GetRasterBand(1).ReadAsArray()
tok = json.load(urllib.request.urlopen("https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-1-rtc"))["token"]
for fecha, iid, regla in [("24/12", "S1C_IW_GRDH_1SDV_20261224T092000_20261224T092025_010914_015DCD_rtc", 9.75), ("12/12", "S1C_IW_GRDH_1SDV_20261212T092000_20261212T092025_010739_0157E5_rtc", 6.91), ("07/12", "S1C_IW_GRDH_1SDV_20261207T091200_20261207T091225_010666_015558_rtc", 6.22),
                          ("19/12", "S1C_IW_GRDH_1SDV_20261219T091200_20261219T091225_010841_015B49_rtc", 8.60)]:
    p = D + r"\s1_" + fecha.replace("/", "") + ".tif"
    if not os.path.exists(p):
        it = json.load(urllib.request.urlopen("https://planetarycomputer.microsoft.com/api/stac/v1/collections/sentinel-1-rtc/items/" + iid))
        gdal.Warp(p, "/vsicurl/" + it["assets"]["vv"]["href"] + "?" + tok, outputBounds=BBOX, width=W, height=H,
                  dstSRS="EPSG:4326", resampleAlg="average", format="GTiff")
    s = gdal.Open(p); vv = s.GetRasterBand(1).ReadAsArray().astype("float32")
    ok = np.isfinite(vv) & (vv > 0)
    db = ndimage.median_filter(np.where(ok, 10 * np.log10(np.maximum(vv, 1e-6)), 0), 3)
    a = ndimage.binary_opening((db < -15) & ok)
    g, n = ndimage.label(a); t = ndimage.sum(np.ones(dem.shape), g, range(1, n + 1)); rio = g == int(np.argmax(t)) + 1
    b = ndimage.binary_dilation(rio, iterations=2) & ~rio & np.isin(cob, [30, 40, 60, 90]) & ok
    rv = db[rio]; print("  rio dB mediana %.1f, validos %.0f%%" % (np.median(rv) if rv.size else 0, 100*ok.mean()))
    print(fecha, "regla", regla, "agua km2 %.1f" % (rio.sum() * 0.00079), "borde mediana %.2f" % np.median(dem[b]), "celdas", b.sum())
