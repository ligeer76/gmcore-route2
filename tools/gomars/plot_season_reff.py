#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *

parser.add_argument('--my', type=int, default=1)
args = parser.parse_args()

f = addfile(args.input, chunks='auto')
f = f[['MY', 'Ls', 'reff_dst', 'ph']]

print('[Notice]: Masking dataset ...')
valid_times = f.time[(f.MY == args.my).compute()]
start_time = valid_times.min().values
end_time = valid_times.max().values
f = f.sel(time=slice(start_time, end_time))

p_plot = np.linspace(1, 1000, 51) * units.Pa

lat = f.lat
Ls = f.Ls
p = f.ph
reff_dst = f.reff_dst * 1.0e6

def vinterp(p, t, mask):
	mask = mask.compute()
	return vinterp_p(p.where(mask, drop=True).compute(), t.where(mask, drop=True).compute(), p_plot, axis=1).compute()

# Ls 0
print('[Notice]: Calculating 1 deg Ls average of effective dust radius at Ls 0 ...')
mask = (Ls <= 0.5) | (Ls >= 359.5)
reff_dst_p = vinterp(p, reff_dst, mask)
reff_dst_Ls000 = reff_dst_p.mean(['time', 'lon']).compute()
# Ls 90
print('[Notice]: Calculating 1 deg Ls average of effective dust radius at Ls 90 ...')
mask = (Ls >= 89.5) & (Ls <= 90.5)
reff_dst_p = vinterp(p, reff_dst, mask)
reff_dst_Ls090 = reff_dst_p.mean(['time', 'lon']).compute()
# Ls 180
print('[Notice]: Calculating 1 deg Ls average of effective dust radius at Ls 180 ...')
mask = (Ls >= 179.5) & (Ls <= 180.5)
reff_dst_p = vinterp(p, reff_dst, mask)
reff_dst_Ls180 = reff_dst_p.mean(['time', 'lon']).compute()
# Ls 270
print('[Notice]: Calculating 1 deg Ls average of effective dust radius at Ls 270 ...')
mask = (Ls >= 269.5) & (Ls <= 270.5)
reff_dst_p = vinterp(p, reff_dst, mask)
reff_dst_Ls270 = reff_dst_p.mean(['time', 'lon']).compute()

print('[Notice]: Plotting ...')
fig = plt.figure(figsize=(4, 10))

levels = np.linspace(0.2, 1.9, 18)
cmap = 'jet'

ax = fig.add_subplot(4, 1, 1)
plot_contour_lat(ax, reff_dst_Ls000, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=False)
ax.set_title(f'Ls 0: min={reff_dst_Ls000.min().values:.2f} max={reff_dst_Ls000.max().values:.2f}')
ax = fig.add_subplot(4, 1, 2)
plot_contour_lat(ax, reff_dst_Ls090, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=False)
ax.set_title(f'Ls 90: min={reff_dst_Ls090.min().values:.2f} max={reff_dst_Ls090.max().values:.2f}')
ax = fig.add_subplot(4, 1, 3)
plot_contour_lat(ax, reff_dst_Ls180, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=False)
ax.set_title(f'Ls 180: min={reff_dst_Ls180.min().values:.2f} max={reff_dst_Ls180.max().values:.2f}')
ax = fig.add_subplot(4, 1, 4)
plot_contour_lat(ax, reff_dst_Ls270, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=False)
ax.set_title(f'Ls 270: min={reff_dst_Ls270.min().values:.2f} max={reff_dst_Ls270.max().values:.2f}')

plt.tight_layout()
plt.savefig('season_reff.png')
