#!/usr/bin/env python3

import sys
sys.path.append('../../tools')
from gmcore_plot import *

parser.add_argument('--my', type=int, required=True)
args = parser.parse_args()

f = addfile(args.input)

print('[Notice]: Masking dataset ...')
valid_times = f.time[(f.MY == args.my)]
f = f.sel(time=valid_times)

print('[Notice]: Time mean variables ...')
tg = f.tg.mean('time')
phs = f.phs.mean('time')
co2ice = f.co2ice_sfc.mean('time')

print('[Notice]: Plotting ...')
fig = plt.figure(figsize=(10, 8))
proj = ccrs.PlateCarree()

ax = fig.add_subplot(2, 2, 1, projection=proj)
plot_contour_map(ax, tg, cmap='jet', levels=np.linspace(170, 240, 29), with_contour=False)

ax = fig.add_subplot(2, 2, 2, projection=proj)
plot_contour_map(ax, phs, cmap='jet', levels=np.linspace(300, 1050, 16), with_contour=False)

ax = fig.add_subplot(2, 2, 3, projection=ccrs.Stereographic(central_latitude=-90))
plot_contour_map(ax, co2ice, cmap='jet', levels=np.linspace(0, 600, 21), with_contour=False)

plt.tight_layout()
plt.savefig('annual_mean.png', dpi=300)
