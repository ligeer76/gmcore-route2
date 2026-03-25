#!/usr/bin/env python3

import sys
sys.path.append('../../tools')
from gmcore_plot import *

f = addfile('mars.5deg.h0.nc')

valid_times = f.time[(f.MY == 1)]
print('[Notice]: Masking dataset ...')
f = f.sel(time=valid_times)

Ls = f.Ls
dstflx_wsl = f.dstflx_wsl / 1200 * 88775

print('[Notice]: Plotting ...')
fig = plt.figure(figsize=(10, 5))
proj = ccrs.PlateCarree()

levels = [1e-6, 5e-6, 1e-5, 5e-5, 1e-4, 5e-4, 1e-3, 2e-3, 4e-3]
colors = 'bwr'
norm = BoundaryNorm(boundaries=levels, ncolors=256)

# Ls 0
mask = (Ls <= 15) | (Ls >= 345)
dstflx_wsl_Ls000 = dstflx_wsl.where(mask, drop=True).mean('time')
ax = fig.add_subplot(2, 2, 1, projection=proj)
plot_contour_map(ax, dstflx_wsl_Ls000, cmap=colors, levels=levels, norm=norm, with_contour=False, left_string='Ls 0')

# Ls 90
mask = (Ls >= 75) & (Ls <= 105)
dstflx_wsl_Ls090 = dstflx_wsl.where(mask, drop=True).mean('time')
ax = fig.add_subplot(2, 2, 2, projection=proj)
plot_contour_map(ax, dstflx_wsl_Ls090, cmap=colors, levels=levels, norm=norm, with_contour=False, left_string='Ls 90')

# Ls 180
mask = (Ls >= 165) & (Ls <= 195)
dstflx_wsl_Ls180 = dstflx_wsl.where(mask, drop=True).mean('time')
ax = fig.add_subplot(2, 2, 3, projection=proj)
plot_contour_map(ax, dstflx_wsl_Ls180, cmap=colors, levels=levels, norm=norm, with_contour=False, left_string='Ls 180')

# Ls 270
mask = (Ls >= 255) & (Ls <= 285)
dstflx_wsl_Ls270 = dstflx_wsl.where(mask, drop=True).mean('time')
ax = fig.add_subplot(2, 2, 4, projection=proj)
plot_contour_map(ax, dstflx_wsl_Ls270, cmap=colors, levels=levels, norm=norm, with_contour=False, left_string='Ls 270')

plt.tight_layout()
plt.show()
