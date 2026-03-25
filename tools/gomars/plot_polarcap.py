#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *

parser.add_argument('-y', '--my', type=int, required=True)
args = parser.parse_args()

f = addfile(args.input, chunks='auto')
f = f[['MY', 'Ls', 'co2ice_sfc']]

print('[Notice]: Masking dataset ...')
valid_times = f.time[(f.MY.compute() == args.my)]
start_time = valid_times.min().values
end_time = valid_times.max().values
f = f.sel(time=slice(start_time, end_time))
co2ice = f.co2ice_sfc.mean('lon')

fig = plt.figure(figsize=(8, 4))

levels = [0, 0.01, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, 1300]
cmap = ListedColormap([
	'#FFFFFF',
	'#AAFFFF',
	'#55A0FF',
	'#7EE55B',
	'#4ECC43',
	'#2EB239',
	'#1E993D',
	'#FFCC66',
	'#FF884C',
	'#FF1919',
	'#CC3D3D',
	'#ED00ED',
	'#8967CD',
	'#FAF0E6'
])
norm = BoundaryNorm(boundaries=levels, ncolors=cmap.N)

ax = fig.add_subplot(1, 1, 1)
im = ax.contourf(f.time, f.lat, co2ice.T, cmap=cmap, levels=levels, norm=norm)
cax = make_axes_locatable(ax).append_axes('right', size='2%', pad=0.05, axes_class=plt.Axes)
plt.colorbar(im, cax=cax)
set_mars_ls_axis(ax, f.time, f.Ls, [0, 90, 180, 270, 360])
ax.yaxis.set_major_formatter(mticker.FuncFormatter(lat_formatter))

plt.tight_layout()
plt.savefig('polarcap.png', dpi=300)
