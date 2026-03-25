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

Ls = f.Ls
tauxy = np.sqrt(f.taux**2 + f.tauy**2)

print('[Notice]: Plotting ...')
fig = plt.figure(figsize=(10, 5))
proj = ccrs.PlateCarree()

# Ls 0
mask = (Ls <= 15) | (Ls >= 345)
tauxy_Ls000 = tauxy.where(mask, drop=True).mean('time')
ax = fig.add_subplot(2, 2, 1, projection=proj)
plot_contour_map(ax, tauxy_Ls000, cmap='jet', levels=np.linspace(4e-3, 2.6e-2, 12), with_contour=False, left_string='Ls 0')

# Ls 90
mask = (Ls >= 75) & (Ls <= 105)
tauxy_Ls090 = tauxy.where(mask, drop=True).mean('time')
ax = fig.add_subplot(2, 2, 2, projection=proj)
plot_contour_map(ax, tauxy_Ls090, cmap='jet', levels=np.linspace(4e-3, 2.6e-2, 12), with_contour=False, left_string='Ls 90')

# Ls 180
mask = (Ls >= 165) & (Ls <= 195)
tauxy_Ls180 = tauxy.where(mask, drop=True).mean('time')
ax = fig.add_subplot(2, 2, 3, projection=proj)
plot_contour_map(ax, tauxy_Ls180, cmap='jet', levels=np.linspace(4e-3, 2.6e-2, 12), with_contour=False, left_string='Ls 180')

# Ls 270
mask = (Ls >= 255) & (Ls <= 285)
tauxy_Ls270 = tauxy.where(mask, drop=True).mean('time')
ax = fig.add_subplot(2, 2, 4, projection=proj)
plot_contour_map(ax, tauxy_Ls270, cmap='jet', levels=np.linspace(4e-3, 2.6e-2, 12), with_contour=False, left_string='Ls 270')

plt.tight_layout()
plt.savefig('tauxy.png', dpi=300)
