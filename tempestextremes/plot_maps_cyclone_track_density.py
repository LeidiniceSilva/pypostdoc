#!/usr/bin/env python
"""
Densidade global de posições de ciclones (saída do StitchNodes, TempestExtremes)
com o contorno de cada domínio RegCM5 (CORDEX-12).

Linhas dos arquivos Stitch:
    start  N  yyyy mm dd hh                               -> início de uma trajetória
    i  j  lon  lat  psl  wind  zs  yyyy  mm  dd  hh        -> uma posição

Densidade = nº de posições por célula de RES° / nº de anos (por domínio).
"""
import glob
import os
import re

import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature

# ----------------------------------------------------------------------------
# Configuração
# ----------------------------------------------------------------------------
BASE     = "/leonardo/home/userexternal/mdasilva/leonardo_work/TempestExtremes"
OROG_DIR = f"{BASE}/ECyclone/orog"
FIG_DIR  = f"{BASE}/figs"
FIG_NAME = "pyplt_maps_ECyclone_density_domains.png"

DOMAINS  = ["SAM-12", "NAM-12", "EUR-12", "AFR-12", "EAS-12", "AUS-12"]
STITCH   = BASE + "/ECyclone/{dom}/ERA5/output/Stitch_{dom}_1981*.dat"   # "_*.dat" = todos os anos
OROG     = OROG_DIR + "/orog_{dom}_ERA5_evaluation_r1i1p1f1_ICTP_RegCM5-0_v1-r1_fx.nc"

RES    = 2.0     # tamanho da célula (graus)
BUFFER = 50      # nº de pontos de grade da borda até a linha tracejada (0 = sem linha)
VMAX   = None    # limite superior da escala de cores (None = automático)


# ----------------------------------------------------------------------------
# Leitura
# ----------------------------------------------------------------------------
def read_stitch(files):
    """Lon, lat de todas as posições e nº de anos (pelos nomes dos arquivos)."""
    lon, lat = [], []
    for fn in files:
        with open(fn) as f:
            for line in f:
                p = line.split()
                if p and p[0] != "start":
                    lon.append(float(p[2]))
                    lat.append(float(p[3]))
    years = {m.group(1) for fn in files if (m := re.search(r"(\d{4})\d{2}\.dat$", fn))}
    lon = (np.array(lon) + 180) % 360 - 180
    return lon, np.array(lat), max(len(years), 1)


def outline(dom_file, buffer=0):
    """Contorno (lon, lat) da grade do domínio, `buffer` pontos para dentro da borda."""
    ds = xr.open_dataset(dom_file)
    lat, lon = ds["lat"].values, ds["lon"].values
    b = buffer
    lat, lon = lat[b:lat.shape[0] - b, b:lat.shape[1] - b], lon[b:lon.shape[0] - b, b:lon.shape[1] - b]
    edge = lambda a: np.concatenate([a[0, :], a[:, -1], a[-1, ::-1], a[::-1, 0]])
    return edge(lon), edge(lat)


# ----------------------------------------------------------------------------
# Densidade (soma dos domínios, cada um dividido pelos seus anos)
# ----------------------------------------------------------------------------
lon_edges = np.arange(-180, 180 + RES, RES)
lat_edges = np.arange(-90, 90 + RES, RES)
dens = np.zeros((lat_edges.size - 1, lon_edges.size - 1))

for dom in DOMAINS:
    files = sorted(glob.glob(STITCH.format(dom=dom)))
    if not files:
        continue
    lon, lat, nyears = read_stitch(files)
    counts, _, _ = np.histogram2d(lon, lat, bins=[lon_edges, lat_edges])
    dens += counts.T / nyears
    print(f"{dom}: {len(files)} arquivos, {lon.size} posições, {nyears} ano(s)")

dens = np.ma.masked_less_equal(dens, 0)     # células sem posições ficam em branco

# ----------------------------------------------------------------------------
# Figura
# ----------------------------------------------------------------------------
fig = plt.figure(figsize=(14, 7))
ax = fig.add_subplot(1, 1, 1, projection=ccrs.PlateCarree())
ax.set_global()

pm = ax.pcolormesh(lon_edges, lat_edges, dens, cmap="YlOrRd", vmin=0, vmax=VMAX,
                   transform=ccrs.PlateCarree(), zorder=1)
ax.add_feature(cfeature.COASTLINE.with_scale("50m"), linewidth=0.6, zorder=3)

for dom in DOMAINS:
    f = OROG.format(dom=dom)
    if not os.path.exists(f):
        continue
    # Geodetic: as linhas cruzam a linha de data sem riscar o mapa inteiro
    ax.plot(*outline(f), color="k", lw=1.0, transform=ccrs.Geodetic(), zorder=4)
    if BUFFER > 0:
        ax.plot(*outline(f, BUFFER), color="grey", lw=0.8, ls="--",
                transform=ccrs.Geodetic(), zorder=4)

gl = ax.gridlines(draw_labels=True, linestyle=":", linewidth=0.5, color="grey", alpha=0.6,
                  xlocs=np.arange(-180, 181, 30), ylocs=np.arange(-90, 91, 30))
gl.top_labels = gl.right_labels = False

cb = fig.colorbar(pm, ax=ax, shrink=0.7, pad=0.04)
cb.set_label(f"Detected track positions per year per {RES:g}° cell")
ax.set_title("Cyclone track-position density")

os.makedirs(FIG_DIR, exist_ok=True)
fig.savefig(f"{FIG_DIR}/{FIG_NAME}", dpi=400, bbox_inches="tight")
print(f"Salvo: {FIG_DIR}/{FIG_NAME}")
