# -*- coding: utf-8 -*-

__author__      = "Leidinice Silva"
__email__       = "leidinicesilva@gmail.com"
__date__        = "Nov 27, 2026"
__description__ = "This script plots study area topography over stock_img and hourly precipitation PDF"

import os
import sys
import netCDF4
import numpy as np
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.ticker import LogLocator

# Specify directories
dirnc = '/leonardo/home/userexternal/mdasilva/leonardo_work/CORDEX5/ERA5/icbc'
domname = 'CSAM-3'

dt = '2000-2009'
var = 'pr'
path = '/leonardo/home/userexternal/mdasilva/leonardo_work/TF-CPRCM/data/Dataset'
path_out = '/leonardo/home/userexternal/mdasilva/leonardo_work/TF-CPRCM/figs'
os.makedirs(path_out, exist_ok=True)

# Box: -60W to -40W, -30S to -20S
lon_min, lon_max = -60.0, -40.0
lat_min, lat_max = -30.0, -20.0

# Hourly PDF bins (mm/h)
step_h, rain_min_h, rain_max_h = 0.1, 0.1, 200.0
bins_h_edges = np.arange(rain_min_h, rain_max_h + step_h, step_h)
bins_h = (bins_h_edges[:-1] + bins_h_edges[1:]) / 2

# Output file to cache/save PDF values for fast future plotting
pdf_cache_file = os.path.join(
    path_out,
    'hourly_pdf_values_{0}_{1}_lon{2}to{3}_lat{4}to{5}.npz'.format(
        var, dt, int(lon_min), int(lon_max), int(lat_min), int(lat_max)
    )
)


def get_latlon(data):
    """Try multiple common lat/lon variable name conventions."""

    lat_names = ['lat', 'latitude', 'rlat', 'xlat']
    lon_names = ['lon', 'longitude', 'rlon', 'xlon']

    lat, lon = None, None

    for name in lat_names:
        if name in data.variables:
            lat = data.variables[name][:]
            break

    for name in lon_names:
        if name in data.variables:
            lon = data.variables[name][:]
            break

    if lat is None or lon is None:
        raise KeyError('Could not find lat/lon variables.')

    return lat, lon


def get_box(lat, lon):
    """Return row/col slices and a 2D mask of the lat/lon box."""

    lat = np.ma.filled(lat, np.nan)
    lon = np.ma.filled(lon, np.nan)
    lon = np.where(lon > 180, lon - 360, lon)

    if lat.ndim == 1 and lon.ndim == 1:
        lon2d, lat2d = np.meshgrid(lon, lat)
    else:
        lat2d, lon2d = lat, lon

    box = (
        (lat2d >= lat_min) & (lat2d <= lat_max) &
        (lon2d >= lon_min) & (lon2d <= lon_max)
    )

    if not box.any():
        raise ValueError('No grid points found inside the selected box.')

    rows = np.where(box.any(axis=1))[0]
    cols = np.where(box.any(axis=0))[0]

    rs = slice(rows.min(), rows.max() + 1)
    cs = slice(cols.min(), cols.max() + 1)

    return rs, cs, box[rs, cs]


def compute_pdf(param, domain, dataset):
    """Read one day at a time inside the box and build hourly PDF."""

    arq = '{0}/{1}_{2}_{3}_mmhr_{4}_mask.nc'.format(
        path, param, domain, dataset, dt
    )

    data = netCDF4.Dataset(arq)

    vals = data.variables[param]
    lat, lon = get_latlon(data)

    rs, cs, box = get_box(lat, lon)

    hist_h = np.zeros(len(bins_h_edges) - 1)

    ndays = vals.shape[0] // 24

    for d in range(ndays):

        chunk = np.ma.filled(
            vals[d*24:(d+1)*24, rs, cs], np.nan
        ).astype('float32')

        chunk[:, ~box] = np.nan

        # Hourly precipitation (mm/h)
        wet_h = chunk[
            np.isfinite(chunk) & (chunk >= rain_min_h)
        ]

        h, _ = np.histogram(wet_h, bins=bins_h_edges)
        hist_h += h

    data.close()

    # Convert histogram to probability density
    total = np.sum(hist_h)

    if total == 0:
        raise ValueError(
            'No precipitation values found for {0} ({1}).'.format(
                dataset, domain
            )
        )

    hist_h = hist_h.astype(float)
    hist_h[hist_h < 1] = np.nan

    pdf_h = hist_h / (total * step_h)

    return pdf_h


# Import model and observational datasets
dict_var = {'pr': ['pr', 'tp']}

imerg_pdf_h = compute_pdf(dict_var[var][0], 'CSAM-3', 'GPM_IMERG')
era5_pdf_h  = compute_pdf(dict_var[var][1], 'CSAM-3', 'ERA5')
sam12_pdf_h = compute_pdf(dict_var[var][0], 'CSAM-3', 'ERA5_evaluation_RCM_RegCM5')
csam3_pdf_h = compute_pdf(dict_var[var][0], 'CSAM-3', 'ERA5_evaluation_CPRCM_RegCM5')

# Save PDF arrays for reuse in future scripts
np.savez_compressed(
    pdf_cache_file,
    bins_h=bins_h,
    bins_h_edges=bins_h_edges,
    era5_pdf_h=era5_pdf_h,
    imerg_pdf_h=imerg_pdf_h,
    sam12_pdf_h=sam12_pdf_h,
    csam3_pdf_h=csam3_pdf_h,
    lon_min=lon_min,
    lon_max=lon_max,
    lat_min=lat_min,
    lat_max=lat_max,
    dt=dt,
    var=var,
)
print('Saved PDF data to:', pdf_cache_file)

# Datasets to plot: (label, color, hourly PDF)
plot_list = [
    ('Reanalysis (25 km)',           '#0072BE', era5_pdf_h),
    ('Satellite estimation (10 km)', 'black',   imerg_pdf_h),
    ('RCM (12 km)',                  '#E69F00', sam12_pdf_h),
    ('CPRCM (3 km)',                 '#CC79A7', csam3_pdf_h),
]

# RegCM file
if len(sys.argv) > 1:
    RCMf = netCDF4.Dataset(sys.argv[1], mode='r')
else:
    RCMf = netCDF4.Dataset(
        os.path.join(dirnc, domname + '_DOMAIN000.nc'),
        mode='r'
    )

lat  = np.ma.filled(RCMf.variables['xlat'][:, :], np.nan)
lon  = np.ma.filled(RCMf.variables['xlon'][:, :], np.nan)
topo = np.ma.filled(RCMf.variables['topo'][:, :], np.nan)
lon  = np.where(lon > 180, lon - 360, lon)

RCMf.close()

# Creating mask of the border (full domain before cropping to box)
border_mask = np.full(topo.shape, np.nan)
border_mask[:29, :] = 1
border_mask[-29:, :] = 1
border_mask[:, :29] = 1
border_mask[:, -29:] = 1

# Crop topography and border mask to the study box (with a small pad for clean edge rendering)
pad = 1.0
box_slice = (
    (lat >= lat_min - pad) & (lat <= lat_max + pad) &
    (lon >= lon_min - pad) & (lon <= lon_max + pad)
)
rows, cols = np.where(box_slice)
r_sl = slice(max(0, rows.min() - 1), min(topo.shape[0], rows.max() + 2))
c_sl = slice(max(0, cols.min() - 1), min(topo.shape[1], cols.max() + 2))

x_mod = lon[r_sl, c_sl]
y_mod = lat[r_sl, c_sl]
topo_box = topo[r_sl, c_sl]
border_box = border_mask[r_sl, c_sl]

# Match aspect ratio so ax1 and ax2 have identical physical dimensions
dlon = lon_max - lon_min
dlat = lat_max - lat_min
mean_lat_rad = np.deg2rad(0.5 * (lat_min + lat_max))
geo_aspect = dlat / (dlon * np.cos(mean_lat_rad))

fig = plt.figure(figsize=(13.5, 6.2), dpi=150)
font_size = 10.5

# GridSpec: [map | colorbar | pdf] with equal-height box-matched axes
gs = fig.add_gridspec(
    1, 3,
    width_ratios=[1.0, 0.032, 1.0],
    wspace=0.14,
    left=0.07,
    right=0.97,
    bottom=0.14,
    top=0.89,
)

# ---------------------------------------------------------
# (a) Study area: stock_img() base + topography on top
# ---------------------------------------------------------
ax1 = fig.add_subplot(gs[0, 0], projection=ccrs.PlateCarree())
ax1.set_box_aspect(geo_aspect)

# Base map via stock_img()
ax1.stock_img()

# Topography plotted on top of stock_img()
im = ax1.contourf(
    x_mod, y_mod, topo_box,
    levels=np.arange(0, 3050, 50),
    cmap=plt.cm.terrain,
    extend='max',
    transform=ccrs.PlateCarree(),
    zorder=2,
)

if np.isfinite(border_box).any():
    ax1.contourf(
        x_mod, y_mod, border_box,
        levels=[0, 1],
        cmap='gray',
        transform=ccrs.PlateCarree(),
        zorder=3,
    )

# Highlight domain box outline
box_lons = [lon_min, lon_max, lon_max, lon_min, lon_min]
box_lats = [lat_min, lat_min, lat_max, lat_max, lat_min]
ax1.plot(
    box_lons, box_lats,
    color='black', linestyle='--', linewidth=1.2,
    transform=ccrs.PlateCarree(),
    zorder=5,
)

# Reference cities inside/near the box with readable text halos
cities = [
    (-47.9000, -16.0000, 'Brasília'),
    (-56.1674, -34.8335, 'Montevideo'),
    (-57.5759, -25.2637, 'Asunción'),
    (-58.4004, -34.6051, 'Buenos Aires'),
    (-43.1729, -22.9068, 'Rio de Janeiro'),
    (-46.6333, -23.5505, 'São Paulo'),
]

halo = [pe.withStroke(linewidth=2.2, foreground='white')]
for clon, clat, cname in cities:
    if (lon_min <= clon <= lon_max) and (lat_min <= clat <= lat_max):
        ax1.plot(
            clon, clat,
            marker='o', markersize=4.5, markeredgewidth=0.8,
            markerfacecolor='white', markeredgecolor='black',
            transform=ccrs.PlateCarree(),
            zorder=6,
        )
        ax1.text(
            clon + 0.35, clat - 0.15, cname,
            fontsize=font_size - 1.5, fontweight='bold', color='#111111',
            path_effects=halo,
            transform=ccrs.PlateCarree(),
            zorder=7,
        )

# North arrow inside upper-right corner of the box
ax1.text(
    lon_max - 1.6, lat_max - 2.2, '▲\nN',
    ha='center', va='center',
    color='black', fontsize=font_size, fontweight='bold',
    path_effects=halo,
    transform=ccrs.PlateCarree(),
    zorder=7,
)

ax1.set_extent([lon_min, lon_max, lat_min, lat_max], crs=ccrs.PlateCarree())
ax1.coastlines(resolution='10m', linewidth=0.9, color='#222222', zorder=4)
ax1.add_feature(cfeature.BORDERS.with_scale('10m'), linestyle=':', linewidth=0.8, color='#333333', zorder=4)

gridlines = ax1.gridlines(
    draw_labels=True,
    xlocs=np.arange(-60, -39, 5),
    ylocs=np.arange(-30, -19, 2.5),
    linewidth=0.5, linestyle='--', color='#444444', alpha=0.45,
    zorder=4,
)
gridlines.right_labels = False
gridlines.bottom_labels = True
gridlines.left_labels = True
gridlines.top_labels = False
gridlines.xlabel_style = {'size': font_size - 0.5, 'color': '#222222'}
gridlines.ylabel_style = {'size': font_size - 0.5, 'color': '#222222'}

ax1.set_title(
    '(a) Topography ({0}°W–{1}°W, {2}°S–{3}°S)'.format(
        abs(int(lon_min)), abs(int(lon_max)), abs(int(lat_min)), abs(int(lat_max))
    ),
    loc='left', fontsize=font_size + 1, fontweight='bold', pad=8,
)

# Colorbar in its own narrow GridSpec column so ax1 stays undistorted
cax = fig.add_subplot(gs[0, 1])
cbar = fig.colorbar(im, cax=cax, orientation='vertical')
cbar.set_label('Topography (m)', fontsize=font_size - 0.5, fontweight='bold')
cbar.ax.tick_params(labelsize=font_size - 1)
cbar.locator = plt.MaxNLocator(nbins=7)
cbar.update_ticks()

# ---------------------------------------------------------
# (b) Hourly precipitation PDF (same box aspect as ax1)
# ---------------------------------------------------------
ax2 = fig.add_subplot(gs[0, 2])
ax2.set_box_aspect(geo_aspect)

for label, color, pdf_h in plot_list:
    ax2.plot(
        bins_h, pdf_h,
        marker='o',
        markersize=3.2,
        markerfacecolor=color,
        markeredgecolor=color,
        markeredgewidth=0.4,
        alpha=0.75,
        linestyle='None',
        label=label,
    )

ax2.set_yscale('log')
ax2.yaxis.set_major_locator(LogLocator(base=10.0, numticks=8))
ax2.tick_params(axis='both', which='major', labelsize=font_size - 0.5, direction='out', length=4)
ax2.tick_params(axis='both', which='minor', direction='out', length=2.5)

ax2.spines['top'].set_visible(False)
ax2.spines['right'].set_visible(False)

ax2.set_ylabel('Frequency (Log)', fontsize=font_size, fontweight='bold')
ax2.set_xlabel('Precipitation (mm h$^{-1}$)', fontsize=font_size, fontweight='bold')

ax2.grid(True, which='major', linestyle='--', linewidth=0.5, alpha=0.45)
ax2.grid(True, which='minor', linestyle=':', linewidth=0.4, alpha=0.25)

leg = ax2.legend(
    loc=9,
    ncol=1,
    fontsize=font_size - 1.5,
    frameon=True,
    facecolor='white',
    framealpha=0.92,
    edgecolor='#CCCCCC',
    markerscale=1.4,
)

ax2.set_title(
    '(b) Hourly Precipitation PDF ({0})'.format(dt),
    loc='left', fontsize=font_size + 1, fontweight='bold', pad=8,
)

name_out = 'pyplt_maps_study_area_hourly_pdf_{0}_{1}.png'.format(var, dt)
plt.savefig(
    os.path.join(path_out, name_out),
    dpi=400,
    bbox_inches='tight',
)
plt.show()
