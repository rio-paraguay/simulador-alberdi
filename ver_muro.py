import json, numpy as np
from osgeo import gdal
from scipy import ndimage
gdal.UseExceptions()
D = r"S:\proyectos\simulacion-alberdi\datos"
ds = gdal.Open(D + r"\fabdem.tif"); dem = ds.GetRasterBand(1).ReadAsArray(); gt = ds.GetGeoTransform()
t = open(r"S:\proyectos\simulacion-alberdi\web\datos.js", encoding="utf-8").read()
d = json.loads(t[t.index("=") + 1:].rstrip().rstrip(";"))
e = np.array(d["edif"]); f = ((e[:, 0] - gt[3]) / gt[5]).astype(int); c = ((e[:, 1] - gt[0]) / gt[1]).astype(int)
casas = np.zeros(dem.shape, bool); casas[f, c] = True
dens = ndimage.uniform_filter(casas.astype(float), 7)
pueblo = ndimage.binary_closing(dens > 0.15, iterations=3)
g, n = ndimage.label(pueblo); tam = ndimage.sum(pueblo, g, range(1, n + 1)); pueblo = g == int(np.argmax(tam)) + 1
for w in (2, 4, 6):
    banda = ndimage.binary_dilation(pueblo, iterations=w) & ~ndimage.binary_dilation(pueblo, iterations=max(w - 2, 1))
    print(f"banda {w*30} m: p50 {np.percentile(dem[banda],50):.2f} p90 {np.percentile(dem[banda],90):.2f} p98 {np.percentile(dem[banda],98):.2f}")
print(f"dentro del pueblo: p10 {np.percentile(dem[pueblo],10):.2f} p50 {np.percentile(dem[pueblo],50):.2f} p90 {np.percentile(dem[pueblo],90):.2f}, km2 {pueblo.sum()*0.00079:.1f}")
print("edificaciones dentro:", int(pueblo[f, c].sum()), "de", len(e))
