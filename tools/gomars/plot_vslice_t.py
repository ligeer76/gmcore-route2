#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *

args = parser.parse_args()

f = addfile(args.input, chunks='auto')
f = f[['MY', 'Ls', 'local_time', 't', 'ph', 'tg']]

hours_per_sol = 24

print('[Notice]: Masking dataset ...')
valid_times = f.time[(f.MY.compute() == 1)]
start_time = valid_times.min().values
end_time = valid_times.max().values
local_time = f.local_time.sel(time=slice(start_time, end_time))
mask = (local_time == 14).compute()
f = f.sel(time=slice(start_time, end_time))
t = f.t.where(mask, drop=True).compute()
ph = f.ph.where(mask, drop=True).compute()
tg = f.tg.where(mask, drop=True).mean('lon').T.compute()
time = f.time
Ls = f.Ls

print('[Notice]: Interpolating ...')
t_50Pa = vinterp_p(ph, t, 50 * units.Pa, axis=1).mean('lon').T
t_140Pa = vinterp_p(ph, t, 140 * units.Pa, axis=1).mean('lon').T
t_370Pa = vinterp_p(ph, t, 370 * units.Pa, axis=1).mean('lon').T

print('[Notice]: Plotting ...')
fig = plt.figure(figsize=(8, 6))

cmap = 'jet'

ax = fig.add_subplot(2, 2, 1)
plot_contour_lat(ax, t_50Pa[:,0,:], dims=['time', 'lat'], cmap=cmap, levels=np.linspace(150, 210, 7), with_contour=False, left_string='50 Pa')
set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 270])

ax = fig.add_subplot(2, 2, 2)
plot_contour_lat(ax, t_140Pa[:,0,:], dims=['time', 'lat'], cmap=cmap, levels=np.linspace(150, 230, 9), with_contour=False, left_string='140 Pa')
set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 270])

ax = fig.add_subplot(2, 2, 3)
plot_contour_lat(ax, t_370Pa[:,0,:], dims=['time', 'lat'], cmap=cmap, levels=np.linspace(150, 250, 11), with_contour=False, left_string='370 Pa')
set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 270])

ax = fig.add_subplot(2, 2, 4)
plot_contour_lat(ax, tg, dims=['time', 'lat'], cmap=cmap, levels=np.linspace(150, 300, 16), with_contour=False, left_string='Surface')
set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 270])

plt.tight_layout()
plt.savefig('vslice_t.png', dpi=300)
