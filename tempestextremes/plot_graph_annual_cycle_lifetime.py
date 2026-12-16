# -*- coding: utf-8 -*-

__author__      = "Leidinice Silva"
__email__       = "leidinicesilva@gmail.com"
__date__        = "Dec 16, 2026"
__description__ = "This script plots maps with the annual cycle of ECs genesis and the ECs lifetime for each domain"

import glob
import os
import re
from datetime import datetime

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
FIG_NAME = "pyplt_graph_ECyclone_annual_cycle_lifetime.png"

DOMAINS  = ["SAM-12", "NAM-12", "EUR-12", "AFR-12", "EAS-12", "AUS-12"]
STITCH   = BASE + f"/ECyclone/{{dom}}/{data}/output/Stitch_{{dom}}_{data}_{exp}_1981*.dat"
OROG     = OROG_DIR + f"/orog_{{dom}}_{data}_{exp}_r1i1p1f1_ICTP_RegCM5-0_v1-r1_fx.nc"

EDGE     = 50                         # descarta gêneses a menos de EDGE pontos de grade da borda
OVERLAP  = {"AFR-12": ["EUR-12"]}     # gêneses de AFR-12 dentro de EUR-12 são descartadas

LIFE_BINS = np.arange(0, 15.5, 1)     # duração (dias)
INSET_W  = 50                         # largura do gráfico no mapa (graus de longitude)
INSET_H  = 36                         # altura do gráfico no mapa (graus de latitude)
INSET_SHIFT = {}                      # desloca um gráfico (graus), ex.: {"EUR-12": (0, 5)}

# Function to read data
def read_tracks(files, ny, nx, edge=0):
    """Lon, lat e mês da gênese e duração (dias) de cada trajetória com gênese longe da borda,
    e nº de anos (pelos nomes dos arquivos)."""
    tracks = []                               # [lon, lat, mês, 1ª data, última data, gênese ok]
    for fn in files:
        with open(fn) as f:
            for line in f:
                p = line.split()
                if not p:
                    continue
                if p[0] == "start":
                    tracks.append(None)               # nova trajetória
                    continue
                t = datetime(int(p[-4]), int(p[-3]), int(p[-2]), int(p[-1]))
                if tracks[-1] is None:                # 1ª linha = gênese
                    i, j = int(p[0]), int(p[1])       # i = índice em x, j = índice em y
                    ok = edge <= i < nx - edge and edge <= j < ny - edge
                    tracks[-1] = [float(p[2]), float(p[3]), t.month, t, t, ok]
                else:
                    tracks[-1][4] = t                 # última data
    tracks = [tr for tr in tracks if tr is not None and tr[5]]
    lon = (np.array([tr[0] for tr in tracks]) + 180) % 360 - 180
    lat = np.array([tr[1] for tr in tracks])
    mon = np.array([tr[2] for tr in tracks], dtype=int)
    life = np.array([(tr[4] - tr[3]).total_seconds() / 86400.0 for tr in tracks])
    years = {m.group(1) for fn in files if (m := re.search(r"(\d{4})\d{2}\.dat$", fn))}
    return lon, lat, mon, life, max(len(years), 1)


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


# Lê as trajetórias de cada domínio
grids, cyclones = {}, {}
for dom in DOMAINS:
    if not os.path.exists(OROG.format(dom=dom)):
        continue
    grids[dom] = read_grid(OROG.format(dom=dom))
    files = sorted(glob.glob(STITCH.format(dom=dom)))
    if not files:
        continue
    ny, nx = grids[dom][0].shape
    lon, lat, mon, life, nyears = read_tracks(files, ny, nx, EDGE)
    for other in OVERLAP.get(dom, []):
        if os.path.exists(OROG.format(dom=other)):
            keep = ~inside(lon, lat, OROG.format(dom=other), EDGE)
            mon, life = mon[keep], life[keep]
    if mon.size > 0:
        cycle = np.bincount(mon, minlength=13)[1:] / nyears      # gêneses por mês (média por ano)
        cyclones[dom] = {"cycle": cycle, "life": life}
        print(f"{dom}: {mon.size} ciclones, {nyears} ano(s), duração mediana {np.median(life):.1f} dias")


def plot_panel(ax, title, plot_inset, ymax):
    """Mapa global com contornos dos domínios e um gráfico no centro de cada domínio."""
    ax.set_global()
    ax.add_feature(cfeature.OCEAN, facecolor="#dceaf5", zorder=0)
    ax.add_feature(cfeature.LAND, facecolor="0.93", zorder=0)
    ax.add_feature(cfeature.COASTLINE.with_scale("110m"), linewidth=0.4, color="0.5", zorder=1)
    gl = ax.gridlines(draw_labels=True, linestyle=":", linewidth=0.5, color="grey", alpha=0.6,
                      xlocs=np.arange(-180, 181, 30), ylocs=np.arange(-90, 91, 30))
    gl.top_labels = gl.right_labels = False
    ax.set_title(title, loc="left", fontweight="bold")

    for dom, (lat2d, lon2d) in grids.items():
        ax.plot(*outline(lat2d, lon2d), color="k", lw=0.75, transform=ccrs.Geodetic(), zorder=2)
        if dom not in cyclones:
            continue

        # Centro do domínio (ponto central da grade), sem deixar o gráfico sair do mapa
        ny, nx = lat2d.shape
        clon = (lon2d[ny // 2, nx // 2] + 180) % 360 - 180
        clat = lat2d[ny // 2, nx // 2]
        clon += INSET_SHIFT.get(dom, (0, 0))[0]
        clat += INSET_SHIFT.get(dom, (0, 0))[1]
        clon = np.clip(clon, -180 + INSET_W / 2, 180 - INSET_W / 2)
        clat = np.clip(clat, -90 + INSET_H / 2, 90 - INSET_H / 2)

        ins = ax.inset_axes([clon - INSET_W / 2, clat - INSET_H / 2, INSET_W, INSET_H],
                            transform=ax.transData, zorder=5)
        plot_inset(ins, cyclones[dom])
        ins.set_ylim(0, ymax * 1.1)
        ins.set_facecolor((1, 1, 1, 0.85))
        ins.tick_params(labelsize=7, length=2, pad=1)


def inset_cycle(ins, c):
    """Ciclo anual: nº médio de gêneses por mês."""
    ins.bar(np.arange(1, 13), c["cycle"], width=0.8, color="red", edgecolor="k", linewidth=0.3)
    ins.set_xticks(np.arange(1, 13))
    ins.set_xticklabels(list("JFMAMJJASOND"))
    ins.set_xlim(0.4, 12.6)
    ins.set_ylabel("Cyclones month$^{-1}$", fontsize=7, labelpad=1)


def inset_life(ins, c):
    """Duração das trajetórias (%), com a mediana tracejada."""
    x = c["life"]
    ins.hist(x, bins=LIFE_BINS, weights=np.full(x.size, 100.0 / x.size),
             color="red", edgecolor="k", linewidth=0.3)
    ins.axvline(np.median(x), color="k", ls="--", lw=0.8)
    ins.set_xlim(LIFE_BINS[0], LIFE_BINS[-1])
    ins.set_xlabel("Lifetime (days)", fontsize=7, labelpad=1)
    ins.set_ylabel("%", fontsize=7, labelpad=1)


# Mesmo eixo y em todos os gráficos de cada painel, para comparar domínios
ymax_cycle = max([c["cycle"].max() for c in cyclones.values()] + [1])
ymax_life = max([np.histogram(c["life"], LIFE_BINS)[0].max() * 100 / c["life"].size
                 for c in cyclones.values()] + [1])

# Figura
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 10), subplot_kw={"projection": ccrs.PlateCarree()})

plot_panel(ax1, "(a) Annual cycle of cyclogenesis", inset_cycle, ymax_cycle)
plot_panel(ax2, "(b) Cyclone lifetime", inset_life, ymax_life)

os.makedirs(FIG_DIR, exist_ok=True)
fig.savefig(f"{FIG_DIR}/{FIG_NAME}", dpi=400, bbox_inches="tight")
print(f"Saved: {FIG_DIR}/{FIG_NAME}")
