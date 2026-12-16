# -*- coding: utf-8 -*-

__author__      = "Leidinice Silva"
__email__       = "leidinicesilva@gmail.com"
__date__        = "Dec 16, 2026"
__description__ = "This script plots maps with histograms of pressure and wind speed at ECs genesis for each domain"

import glob
import os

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
FIG_NAME = "pyplt_graph_ECyclone_histogram_genesis.png"

DOMAINS  = ["SAM-12", "NAM-12", "EUR-12", "AFR-12", "EAS-12", "AUS-12"]
STITCH   = BASE + f"/ECyclone/{{dom}}/{data}/output/Stitch_{{dom}}_{data}_{exp}_1981*.dat"
OROG     = OROG_DIR + f"/orog_{{dom}}_{data}_{exp}_r1i1p1f1_ICTP_RegCM5-0_v1-r1_fx.nc"

EDGE     = 50                         # descarta gêneses a menos de EDGE pontos de grade da borda
OVERLAP  = {"AFR-12": ["EUR-12"]}     # gêneses de AFR-12 dentro de EUR-12 são descartadas

PSL_BINS = np.arange(960, 1032, 4)    # hPa
WND_BINS = np.arange(0, 42, 3)        # m/s
INSET_W  = 50                         # largura do histograma no mapa (graus de longitude)
INSET_H  = 36                         # altura do histograma no mapa (graus de latitude)
INSET_SHIFT = {}                      # desloca um histograma (graus), ex.: {"EUR-12": (0, 5)}

# Function to read data
def read_genesis(files, ny, nx, edge=0):
    """Lon, lat, psl (hPa) e vento (m/s) da gênese (1ª posição de cada trajetória) longe da borda."""
    lon, lat, psl, wnd = [], [], [], []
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
                        psl.append(float(p[4]) / 100.0)     # Pa -> hPa
                        wnd.append(float(p[5]))
    lon = (np.array(lon) + 180) % 360 - 180
    return lon, np.array(lat), np.array(psl), np.array(wnd)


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


# Lê a gênese de cada domínio
grids, genesis = {}, {}
for dom in DOMAINS:
    if not os.path.exists(OROG.format(dom=dom)):
        continue
    grids[dom] = read_grid(OROG.format(dom=dom))
    files = sorted(glob.glob(STITCH.format(dom=dom)))
    if not files:
        continue
    ny, nx = grids[dom][0].shape
    lon, lat, psl, wnd = read_genesis(files, ny, nx, EDGE)
    for other in OVERLAP.get(dom, []):
        if os.path.exists(OROG.format(dom=other)):
            keep = ~inside(lon, lat, OROG.format(dom=other), EDGE)
            psl, wnd = psl[keep], wnd[keep]
    if psl.size > 0:
        genesis[dom] = {"psl": psl, "wnd": wnd}
        print(f"{dom}: {psl.size} gêneses, psl médio {psl.mean():.1f} hPa, vento médio {wnd.mean():.1f} m/s")


def plot_panel(ax, var, bins, xlabel, title):
    """Mapa global com contornos dos domínios e um histograma no centro de cada domínio."""
    ax.set_global()
    ax.add_feature(cfeature.OCEAN, facecolor="#dceaf5", zorder=0)
    ax.add_feature(cfeature.LAND, facecolor="0.93", zorder=0)
    ax.add_feature(cfeature.COASTLINE.with_scale("110m"), linewidth=0.4, color="0.5", zorder=1)
    gl = ax.gridlines(draw_labels=True, linestyle=":", linewidth=0.5, color="grey", alpha=0.6,
                      xlocs=np.arange(-180, 181, 30), ylocs=np.arange(-90, 91, 30))
    gl.top_labels = gl.right_labels = False
    ax.set_title(title, loc="left", fontweight="bold")

    # Mesmo eixo y em todos os histogramas (frequência em %), para comparar domínios
    ymax = max([np.histogram(g[var], bins)[0].max() * 100 / g[var].size for g in genesis.values()] + [1])

    for dom, (lat2d, lon2d) in grids.items():
        ax.plot(*outline(lat2d, lon2d), color="k", lw=0.75, transform=ccrs.Geodetic(), zorder=2)
        if dom not in genesis:
            continue

        # Centro do domínio (ponto central da grade), sem deixar o histograma sair do mapa
        ny, nx = lat2d.shape
        clon = (lon2d[ny // 2, nx // 2] + 180) % 360 - 180
        clat = lat2d[ny // 2, nx // 2]
        clon += INSET_SHIFT.get(dom, (0, 0))[0]
        clat += INSET_SHIFT.get(dom, (0, 0))[1]
        clon = np.clip(clon, -180 + INSET_W / 2, 180 - INSET_W / 2)
        clat = np.clip(clat, -90 + INSET_H / 2, 90 - INSET_H / 2)

        x = genesis[dom][var]
        ins = ax.inset_axes([clon - INSET_W / 2, clat - INSET_H / 2, INSET_W, INSET_H],
                            transform=ax.transData, zorder=5)
        ins.hist(x, bins=bins, weights=np.full(x.size, 100.0 / x.size),
                 color="red", edgecolor="k", linewidth=0.3)
        ins.axvline(np.median(x), color="k", ls="--", lw=0.8)
        ins.set_xlim(bins[0], bins[-1])
        ins.set_ylim(0, ymax * 1.1)
        ins.set_facecolor((1, 1, 1, 0.85))
        ins.tick_params(labelsize=5, length=2, pad=1)
        ins.set_xlabel(xlabel, fontsize=5, labelpad=1)
        ins.set_ylabel("%", fontsize=5, labelpad=1)


# Figura
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 10), subplot_kw={"projection": ccrs.PlateCarree()})

plot_panel(ax1, "psl", PSL_BINS, "Pressure (hPa)", "(a) Sea level pressure at cyclogenesis")
plot_panel(ax2, "wnd", WND_BINS, "Wind speed (m s$^{-1}$)", "(b) Wind speed at cyclogenesis")

os.makedirs(FIG_DIR, exist_ok=True)
fig.savefig(f"{FIG_DIR}/{FIG_NAME}", dpi=400, bbox_inches="tight")
print(f"Saved: {FIG_DIR}/{FIG_NAME}")
