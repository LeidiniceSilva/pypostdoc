# -*- coding: utf-8 -*-

__author__      = "Leidinice Silva"
__email__       = "leidinicesilva@gmail.com"
__date__        = "Nov 27, 2026"
__description__ = "This script plots study area and hourly precipitation PDF"

import os
import sys
import netCDF4
import numpy as np
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt

# Specify directories
dirnc = '/leonardo/home/userexternal/mdasilva/leonardo_work/CORDEX5/ERA5/icbc'
domname = 'CSAM-3'

dt = '2000-2009'
var = 'pr'
path = '/leonardo/home/userexternal/mdasilva/leonardo_work/TF-CPRCM/data/Dataset'

# Box: -60W to -40W, -30S to -20S
lon_min, lon_max = -60.0, -40.0
lat_min, lat_max = -30.0, -20.0

# Hourly PDF bins (mm/h)
step_h, rain_min_h, rain_max_h = 0.1, 0.1, 200.0
bins_h_edges = np.arange(rain_min_h, rain_max_h + step_h, step_h)
bins_h = (bins_h_edges[:-1] + bins_h_edges[1:]) / 2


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

# Datasets to plot: (label, color, hourly PDF)
plot_list = [
    ('Reanalysis (25 km)',            '#0072BE', era5_pdf_h),
    ('Satellite estimation (10 km)',  'black',   imerg_pdf_h),
    ('RCM (12 km)',                   '#E69F00', sam12_pdf_h),
    ('CPRCM (3 km)',                  '#CC79A7', csam3_pdf_h),
]

# RegCM file
if len(sys.argv) > 1:
    RCMf = netCDF4.Dataset(sys.argv[1], mode='r')
else:
    RCMf = netCDF4.Dataset(
        os.path.join(dirnc, domname + '_DOMAIN000.nc'),
        mode='r'
    )

lat  = RCMf.variables['xlat'][:, :]
lon  = RCMf.variables['xlon'][:, :]
topo = RCMf.variables['topo'][:, :]

lonc = RCMf.longitude_of_projection_origin
latc = RCMf.latitude_of_projection_origin

RCMf.close()

# Creating mask of the border
topo = topo[30:-30, 30:-30]
x_mod = lon[30:-30, 30:-30]
y_mod = lat[30:-30, 30:-30]

border_mask = np.full(topo.shape, np.nan)
border_mask[:29, :] = 1
border_mask[-29:, :] = 1
border_mask[:, :29] = 1
border_mask[:, -29:] = 1

lon_bounds = [-85, -30]
lat_bounds = [-40, -10]

# Plot figure (1 row, 2 columns)
fig, (ax1, ax2) = plt.subplots(
    1, 2,
    figsize=(15, 7),
    subplot_kw={'projection': ccrs.PlateCarree()}
)

font_size = 10

# ---------------------------------------------------------
# (a) Study area
# ---------------------------------------------------------

ax1.stock_img()

im = ax1.contourf(
    x_mod, y_mod, topo,
    np.arange(0, 3050, 50),
    cmap=plt.cm.terrain,
    extend='max',
    transform=ccrs.PlateCarree()
)

ax1.contourf(
    x_mod, y_mod, border_mask,
    levels=[0, 1],
    cmap='gray',
    transform=ccrs.PlateCarree()
)

ax1.text(
    -36, 11, u'\u25B2 \nN',
    color='black',
    fontsize=font_size,
    fontweight='bold',
    transform=ccrs.PlateCarree()
)

ax1.plot(-47.9000, -16.0000, 'o', ms=4,
         markeredgewidth=0.75, color='white', mec='black',
         transform=ccrs.PlateCarree())  # Brasilia

ax1.plot(-56.1674, -34.8335, 'o', ms=4,
         markeredgewidth=0.75, color='white', mec='black',
         transform=ccrs.PlateCarree())  # Montevideo

ax1.plot(-57.5759, -25.2637, 'o', ms=4,
         markeredgewidth=0.75, color='white', mec='black',
         transform=ccrs.PlateCarree())  # Asuncion

ax1.plot(-58.4004, -34.6051, 'o', ms=4,
         markeredgewidth=0.75, color='white', mec='black',
         transform=ccrs.PlateCarree())  # Buenos Aires

ax1.plot(-68.1193, -16.4897, 'o', ms=4,
         markeredgewidth=0.75, color='white', mec='black',
         transform=ccrs.PlateCarree())  # La Paz

ax1.plot(-70.6693, -33.4489, 'o', ms=4,
         markeredgewidth=0.75, color='white', mec='black',
         transform=ccrs.PlateCarree())  # Santiago

# Add features
ax1.set_extent(
    [lon_bounds[0], lon_bounds[1],
     lat_bounds[0], lat_bounds[1]],
    crs=ccrs.PlateCarree()
)

ax1.coastlines()
ax1.add_feature(cfeature.BORDERS, linestyle=':')

# Add gridlines with labels
gridlines = ax1.gridlines(draw_labels=True)
gridlines.right_labels = False
gridlines.bottom_labels = True
gridlines.left_labels = True
gridlines.top_labels = False
gridlines.xlabel_style = {'size': font_size}
gridlines.ylabel_style = {'size': font_size}

# Topography colorbar
cbar = fig.colorbar(
    im,
    ax=ax1,
    orientation='vertical',
    fraction=0.035,
    pad=0.04,
    aspect=25
)

cbar.set_label(
    'Topography (meters)',
    fontsize=font_size,
    fontweight='bold'
)

ax1.set_title('(a)', loc='left', fontsize=font_size+2,
              fontweight='bold')

# ---------------------------------------------------------
# (b) Hourly precipitation PDF
# ---------------------------------------------------------

# Create a regular Cartesian axis for PDF
# Replace the second GeoAxes with a normal Matplotlib axis
pos = ax2.get_position()
fig.delaxes(ax2)

ax2 = fig.add_axes(pos)

for label, color, pdf_h in plot_list:

    ax2.plot(
        bins_h, pdf_h,
        marker='o',
        markersize=3,
        mfc=color,
        mec=color,
        alpha=0.70,
        linestyle='None',
        label=label
    )

ax2.set_yscale('log')

ax2.set_ylabel(
    'Frequency (Log)',
    fontsize=font_size,
    fontweight='bold'
)

ax2.set_xlabel(
    'Precipitation (mm h$^{-1}$)',
    fontsize=font_size,
    fontweight='bold'
)

ax2.grid(linestyle='--')
ax2.legend(
    loc=3,
    ncol=1,
    fontsize=font_size-2,
    shadow=True
)

ax2.set_title('(b)', loc='left', fontsize=font_size+2,
              fontweight='bold')

# Adjust figure
fig.subplots_adjust(
    left=0.06,
    right=0.96,
    bottom=0.12,
    top=0.95,
    wspace=0.25
)

# Path out to save figure
path_out = '/leonardo/home/userexternal/mdasilva/leonardo_work/TF-CPRCM/figs'

name_out = 'pyplt_maps_study_area_hourly_pdf_{0}_{1}.png'.format(
    var, dt
)

plt.savefig(
    os.path.join(path_out, name_out),
    dpi=400,
    bbox_inches='tight'
)

plt.show()
