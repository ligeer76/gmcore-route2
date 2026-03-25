#!/usr/bin/env python3

import sys
sys.path.append('../../tools')
from gmcore_plot import *

f = addfile('mars.5deg.h0.nc')

print('[Notice]: Masking dataset ...')
valid_times = f.time[(f.MY == 2)]
f = f.sel(time=valid_times)

Ls = f.Ls

# Ls 0
mask = (Ls <= 15) | (Ls >= 345)
co2ice_Ls000 = f.co2ice_sfc.where(mask, drop=True).mean('time')
# Ls 90
mask = (Ls >= 75) & (Ls <= 105)
co2ice_Ls090 = f.co2ice_sfc.where(mask, drop=True).mean('time')
# Ls 180
mask = (Ls >= 165) & (Ls <= 195)
co2ice_Ls180 = f.co2ice_sfc.where(mask, drop=True).mean('time')
# Ls 270
mask = (Ls >= 255) & (Ls <= 285)
co2ice_Ls270 = f.co2ice_sfc.where(mask, drop=True).mean('time')

fig = plt.figure(figsize=(10, 8))
proj = ccrs.PlateCarree()

ax = fig.add_subplot(2, 2, 1, projection=proj)
plot_contour_map(ax, co2ice_Ls000)

ax = fig.add_subplot(2, 2, 2, projection=proj)
plot_contour_map(ax, co2ice_Ls090)

ax = fig.add_subplot(2, 2, 3, projection=proj)
plot_contour_map(ax, co2ice_Ls180)

ax = fig.add_subplot(2, 2, 4, projection=proj)
plot_contour_map(ax, co2ice_Ls270)

plt.tight_layout()
plt.show()
