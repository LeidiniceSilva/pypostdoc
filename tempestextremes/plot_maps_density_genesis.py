# -*- coding: utf-8 -*-

__author__      = "Leidinice Silva"
__email__       = "leidinicesilva@gmail.com"
__date__        = "Dec 14, 2026"
__description__ = "This script plots ECs genesis density"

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
from matplotlib.path import Path

# Setup
data     = "ERA5"
exp      = "evaluation"

BASE     = "/leonardo/home/userexternal/mdasilva/leonardo_work/TempestExtremes"
OROG_DIR = f"{BASE}/ECyclone/orog"
FIG_DIR  = f"{BASE}/figs"
FIG_NAME = "pyplt_maps_ECyclone_density_genesis_domains.png"

DOMAINS  = ["SAM-12", "NAM-12", "EUR-12", "AFR-12", "EAS-12", "AUS-12"]
STITCH   = BASE + f"/ECyclone/{{dom}}/{data}/output/Stitch_{{dom}}_{data}_{exp}_1981*.dat"
OROG     = OROG_DIR + f"/orog_{{dom}}_{data}_{exp}_r1i1p1f1_ICTP_RegCM5-0_v1-r1_fx.nc"

RES    = 2.0     # tamanho da célula (graus)
BUFFER = 50      # nº de pontos de grade da borda até a linha tracejada (0 = sem linha)
EDGE   = 50      # descarta posições a menos de EDGE pontos de grade da borda (0 = não descarta)
VMAX   = None    # limite superior da escala de cores (None = automático)

# Sobreposição: posições de um domínio que caem dentro de outro são descartadas
# (ex.: AFR-12 no norte da África/Mediterrâneo -> usa só EUR-12)
OVERLAP = {"AFR-12": ["EUR-12"]}

# Function to read data
def read_genesis(files, ny, nx, edge=0):
    """Lon, lat da gênese (1ª posição de cada trajetória) longe da borda e nº de anos."""
    lon, lat = [], []
    for fn in files:
        with open(fn) as f:
            first = False
            for line in f:
                p = line.split()
                if not p:
                    continue
                if p[0] == "start":
                    first = True                    # a próxima linha é a gênese
                    continue
                if first:
                    first = False
                    i, j = int(p[0]), int(p[1])     # i = índice em x, j = índice em y
                    if edge <= i < nx - edge and edge <= j < ny - edge:
                        lon.append(float(p[2]))
                        lat.append(float(p[3]))
    years = {m.group(1) for fn in files if (m := re.search(r"(\d{4})\d{2}\.dat$", fn))}
    lon = (np.array(lon) + 180) % 360 - 180
    return lon, np.array(lat), max(len(years), 1)


def read_grid(dom_file):
    """Lat, lon 2-D da grade do domínio."""
    ds = xr.open_dataset(dom_file)
    return ds["lat"].values, ds["lon"].values


def outline(lat, lon, buffer=0):
    """Contorno (lon, lat) da grade do domínio, `buffer` pontos para dentro da borda."""
    b = buffer
    lat, lon = lat[b:lat.shape[0] - b, b:lat.shape[1] - b], lon[b:lon.shape[0] - b, b:lon.shape[1] - b]
    edge = lambda a: np.concatenate([a[0, :], a[:, -1], a[-1, ::-1], a[::-1, 0]])
    return edge(lon), edge(lat)


def inside(lon, lat, dom_file, buffer=0):
    """True para as posições dentro do domínio, `buffer` pontos para dentro da borda."""
    x, y = outline(*read_grid(dom_file), buffer)
    x = (x + 180) % 360 - 180
    return Path(np.column_stack([x, y])).contains_points(np.column_stack([lon, lat]))


# Densidade de gênese (soma dos domínios, cada um dividido pelos seus anos)
lon_edges = np.arange(-180, 180 + RES, RES)
lat_edges = np.arange(-90, 90 + RES, RES)
dens = np.zeros((lat_edges.size - 1, lon_edges.size - 1))

for dom in DOMAINS:
    files = sorted(glob.glob(STITCH.format(dom=dom)))
    if not files or not os.path.exists(OROG.format(dom=dom)):
        continue
    ny, nx = read_grid(OROG.format(dom=dom))[0].shape
    lon, lat, nyears = read_genesis(files, ny, nx, EDGE)
    for other in OVERLAP.get(dom, []):
        if os.path.exists(OROG.format(dom=other)):
            keep = ~inside(lon, lat, OROG.format(dom=other), EDGE)
            lon, lat = lon[keep], lat[keep]
    counts, _, _ = np.histogram2d(lon, lat, bins=[lon_edges, lat_edges])
    dens += counts.T / nyears
    print(f"{dom}: {len(files)} arquivos, {lon.size} gêneses, {nyears} ano(s)")

dens = np.ma.masked_less_equal(dens, 0)     # células sem posições ficam em branco

# Figura
fig = plt.figure(figsize=(14, 7))
ax = fig.add_subplot(1, 1, 1, projection=ccrs.PlateCarree())
ax.set_global()

pm = ax.pcolormesh(lon_edges, lat_edges, dens, cmap="viridis_r", vmin=0, vmax=VMAX,
                   transform=ccrs.PlateCarree(), zorder=1)
ax.add_feature(cfeature.COASTLINE.with_scale("50m"), linewidth=0.6, zorder=3)

for dom in DOMAINS:
    f = OROG.format(dom=dom)
    if not os.path.exists(f):
        continue
    lat2d, lon2d = read_grid(f)
    # Geodetic: as linhas cruzam a linha de data sem riscar o mapa inteiro
    ax.plot(*outline(lat2d, lon2d), color="k", lw=1.0, transform=ccrs.Geodetic(), zorder=4)
    if BUFFER > 0:
        ax.plot(*outline(lat2d, lon2d, BUFFER), color="grey", lw=0.8, ls="--",
                transform=ccrs.Geodetic(), zorder=4)

gl = ax.gridlines(draw_labels=True, linestyle=":", linewidth=0.5, color="grey", alpha=0.6,
                  xlocs=np.arange(-180, 181, 30), ylocs=np.arange(-90, 91, 30))
gl.top_labels = gl.right_labels = False

cb = fig.colorbar(pm, ax=ax, shrink=0.7, pad=0.04)
cb.set_label(f"Cyclogenesis per year per {RES:g}° cell")
ax.set_title("Cyclogenesis density")

os.makedirs(FIG_DIR, exist_ok=True)
fig.savefig(f"{FIG_DIR}/{FIG_NAME}", dpi=400, bbox_inches="tight")
print(f"Saved: {FIG_DIR}/{FIG_NAME}")
