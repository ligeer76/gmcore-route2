#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *

parser.add_argument('--my', type=int, default=1)
args = parser.parse_args()

f = addfile(args.input, chunks='auto')
f = f[['MY', 'Ls', 't', 'ph']]

print('[Notice]: Masking dataset ...')
valid_times = f.time[(f.MY == args.my).compute()]
start_time = valid_times.min().values
end_time = valid_times.max().values
f = f.sel(time=slice(start_time, end_time))

p_plot = np.linspace(1, 1000, 51) * units.Pa

lat = f.lat
Ls = f.Ls
p = f.ph
t = f.t

def vinterp(p, t, mask):
	mask = mask.compute()
	return vinterp_p(p.where(mask, drop=True).compute(), t.where(mask, drop=True).compute(), p_plot, axis=1).compute()

# Ls 0
print('[Notice]: Calculating 30 deg Ls average of temperature at Ls 0 ...')
mask = (Ls <= 15) | (Ls >= 345)
tp = vinterp(p, t, mask)
t_Ls000 = tp.mean(['time', 'lon']).compute()
# Ls 90
print('[Notice]: Calculating 30 deg Ls average of temperature at Ls 90 ...')
mask = (Ls >= 75) & (Ls <= 105)
tp = vinterp(p, t, mask)
t_Ls090 = tp.mean(['time', 'lon']).compute()
# Ls 180
print('[Notice]: Calculating 30 deg Ls average of temperature at Ls 180 ...')
mask = (Ls >= 165) & (Ls <= 195)
tp = vinterp(p, t, mask)
t_Ls180 = tp.mean(['time', 'lon']).compute()
# Ls 270
print('[Notice]: Calculating 30 deg Ls average of temperature at Ls 270 ...')
mask = (Ls >= 255) & (Ls <= 285)
tp = vinterp(p, t, mask)
t_Ls270 = tp.mean(['time', 'lon']).compute()

print('[Notice]: Plotting ...')
fig = plt.figure(figsize=(8, 6))

levels = np.linspace(120, 250, 14)
cmap = ListedColormap([
	'#B1E1FC',
	'#88C7EE',
	'#63A7DF',
	'#4496B6',
	'#4AA47E',
	'#4BB843',
	'#95CC5F',
	'#E9E061',
	'#FABE4C',
	'#F68937',
	'#ED5933',
	'#DC3D1E',
	'#C72028'
])

# levels = np.linspace(120, 250, 14)
# cmap = 'jet'

ax = fig.add_subplot(2, 2, 1)
plot_contour_lat(ax, t_Ls000, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=True)
ax = fig.add_subplot(2, 2, 2)
plot_contour_lat(ax, t_Ls090, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=True)
ax = fig.add_subplot(2, 2, 3)
plot_contour_lat(ax, t_Ls180, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=True)
ax = fig.add_subplot(2, 2, 4)
plot_contour_lat(ax, t_Ls270, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=True)

plt.tight_layout()
plt.savefig('season_t.png')
