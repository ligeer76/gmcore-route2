#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *

args = parser.parse_args()

fig = plt.figure(figsize=(12, 8))
proj = ccrs.PlateCarree(central_longitude=180)

g = 3.72 * units('m / s**2')
zo = np.linspace(0, 80, 101) * units.km

t_levels = np.linspace(110, 210, 21)
u_levels = np.linspace(-100, 200, 21)
div_levels = np.linspace(-1.0e-3, 1.0e-3, 21)

def plot(data_path, fig):
	f = addfile(data_path, decode_times=False)

	zi = f.gz.isel(time=-1) * units('m2 s-2') / g

	i = 0

	i += 1; ax = fig.add_subplot(2, 3, i)
	plot_time_series(ax, f.time, f.tm, color='black', xlabel='Ls', xticks=f.time, xticklabels=(f'{x:.0f}' for x in f.Ls.values))

	i += 1; ax = fig.add_subplot(2, 3, i)
	plot_time_series(ax, f.time, f.tm_co2, color='black', xlabel='Ls', xticks=f.time, xticklabels=(f'{x:.0f}' for x in f.Ls.values))

	i += 1; ax = fig.add_subplot(2, 3, i)
	plot_time_series(ax, f.time, f.t15, color='black', xlabel='Ls', xticks=f.time, xticklabels=(f'{x:.0f}' for x in f.Ls.values))

	i += 1; ax = fig.add_subplot(2, 3, i)
	qm_dst = vinterp_z(zi, f.qm_dst.isel(time=-1), zo).mean(dim='lon')
	plot_contour_lat(ax, qm_dst, cmap='pink_r')

	i += 1; ax = fig.add_subplot(2, 3, i)
	t = vinterp_z(zi, f.t.isel(time=-1), zo).mean(dim='lon')
	plot_contour_lat(ax, t, levels=t_levels, cmap='bwr')

	i += 1; ax = fig.add_subplot(2, 3, i)
	u = vinterp_z(zi, f.u.isel(time=-1), zo).mean(dim='lon')
	plot_contour_lat(ax, u, levels=u_levels, cmap='rainbow')

	f.close()

loop_plot(args.input, fig, plot)
