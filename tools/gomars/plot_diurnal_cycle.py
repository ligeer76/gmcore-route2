#!/usr/bin/env python3

import sys
sys.path.append('../../tools')
from gmcore_plot import *

f = addfile('mars.5deg.h0.nc')

lon = 327
lat = 19

mask = (f.MY == 1) & (f.Ls >= 179) & (f.Ls <= 181)
f = f.where(mask, drop=True).interp(lon=lon, lat=lat, method='nearest')

fig = plt.figure(figsize=(10, 8))

xticks = f.time[1::6].values
xticklabels = (f'{x:02.0f}' for x in f.local_time.values[1::6])

ax1 = fig.add_subplot(3, 2, 1)
plot_time_series(ax1, f.time, f.dstflx_ddl / 1200, color='black', xticks=xticks, xticklabels=xticklabels)

ax2 = fig.add_subplot(3, 2, 2)
plot_time_series(ax2, f.time, f.tg, color='black', xticks=xticks, xticklabels=xticklabels)

ax = fig.add_subplot(3, 2, 3)
plot_time_series(ax, f.time, f.phs, color='black', xticks=xticks, xticklabels=xticklabels)

ax = fig.add_subplot(3, 2, 4)
plot_time_series(ax, f.time, f.ht_pbl, color='black', xticks=xticks, xticklabels=xticklabels)

ax = fig.add_subplot(3, 2, 5)
plot_time_series(ax, f.time, f.pcon, color='black', xticks=xticks, xticklabels=xticklabels)

plt.tight_layout()
plt.show()
