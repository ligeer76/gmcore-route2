#!/usr/bin/env python3

import sys
sys.path.append('../../tools')
from gmcore_plot import *

f = addfile('mars.5deg.h0.nc')

valid_times = f.time[(f.MY == 4)]
print('[Notice]: Masking dataset ...')
f = f.sel(time=valid_times)

print('[Notice]: Time mean variables ...')
mask = (f.local_time >= 12) & (f.local_time <= 15)
dstflx_ddl = f.dstflx_ddl.where(mask, drop=True).mean('time') / 1200

print('[Notice]: Plotting ...')
fig = plt.figure(figsize=(8, 6))
proj = ccrs.PlateCarree()

ddl_colors = ListedColormap([
	'#2676FA',
	'#26D5FD',
	'#26F1CF',
	'#26D480',
	'#26B747',
	'#78D44C',
	'#CEEF52',
	'#FFEE53',
	'#FFEE53',
	'#FFCA4D',
	'#FFA647',
	'#FF6B40',
	'#FF263B',
	'#E32641',
	'#A12663',
	'#682A8E'
])

ax = fig.add_subplot(1, 1, 1, projection=proj)
plot_contour_map(ax, dstflx_ddl, cmap=ddl_colors, levels=np.linspace(0, 4.8e-9, 17), with_contour=False)

plt.show()
