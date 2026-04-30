#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *

parser.add_argument('--my', type=int, required=True)
args = parser.parse_args()

f = addfile(args.input)

valid_times = f.time[(f.MY == args.my)]
print('[Notice]: Masking dataset ...')
f = f.sel(time=valid_times)

mask = (f.Ls >= 226.2) & (f.Ls <= 227.2)
u = f.u.where(mask, drop=True).isel(time=1, lev=-1)
v = f.v.where(mask, drop=True).isel(time=1, lev=-1)
wsp = np.sqrt(u**2 + v**2)

print('[Notice]: Plotting ...')
fig = plt.figure(figsize=(10, 5))
proj = ccrs.PlateCarree()

ax = fig.add_subplot(1, 1, 1, projection=proj)
plot_contour_map(ax, wsp, cmap='Blues', levels=np.linspace(0, 20, 21), with_contour=False, left_string='Ls 227, MUT 18:00')
ax.contour(f.lon, f.lat, f.gzs, transform=proj, colors='white')
ax.quiver(f.lon, f.lat, u, v, transform=proj, color='k')

plt.tight_layout()
plt.savefig('wind.png', dpi=300)
