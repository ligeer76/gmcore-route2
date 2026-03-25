#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *
from lanczos_filter import *

parser.add_argument('-f', '--hours-per-sol', type=int, required=True)
parser.add_argument('-y', '--my', type=int, required=True)
args = parser.parse_args()

hours_per_sol = args.hours_per_sol

f = xr.open_dataset(args.input, decode_times=False)

print('[Notice]: Masking dataset ...')
start_time = f.time[(f.MY >= args.my) & (f.MY <= args.my)].min().values
end_time = f.time[(f.MY >= args.my) & (f.MY <= args.my)].max().values
f = f.sel(time=slice(max(start_time-25*24, f.time[0].values), min(end_time+25*24, f.time[-1].values)))

if args.hours_per_sol == 24:
	print('[Notice]: Resample to 6 hours interval ...')
	f = f.isel(time=slice(0, None, 6))[['gz', 'gzs', 't', 'Ls']]
	hours_per_sol = 4

g = 3.72
fig = plt.figure(figsize=(12, 6))

levels = np.array([0, 0.5, 1, 2, 3, 4, 5, 6, 7, 8, 9])
cmap = ListedColormap([
	'#7FF0BB',
	'#70EB8C',
	'#84E36C',
	'#ABDC63',
	'#D5D55B',
	'#CD994E',
	'#C35F43',
	'#B83240',
	'#A4326B',
	'#6C3779'
])
norm = BoundaryNorm(levels, ncolors=cmap.N)
	
ax1 = fig.add_subplot(1, 2, 1)
ax2 = fig.add_subplot(1, 2, 2)

def plot_wave_h(f, ax):
	print('[Notice]: Plotting horizontal section of wave ...')
	print('[Notice]: Interpolating temperature to 2500m altitude ...')
	zi = (f.gz - f.gzs) / g * units.m
	zo = 2500 * units.m
	t = vinterp_z(zi, f.t, zo, axis=1).squeeze('z').drop_vars(['z'])
	t.to_netcdf('t_2500m.nc')
	
	print('[Notice]: Bandpass filtering temperature between 1.5 and 30 sol ...')
	nwt = 30 * hours_per_sol + 1
	fca = 1 / 30
	fcb = 1 / 1.5
	wgt = filwgts_lanczos(nwt, fca, fcb, fs=hours_per_sol)
	t_prime = lanczos_filter(t, wgt)
	
	print('[Notice]: Calculating RMS of zonal temperature variance ...')
	t_prime_rms = np.sqrt((t_prime**2).mean('lon'))
	
	print('[Notice]: Calculating 20-sol running average of temperature ...')
	t_prime_rms = t_prime_rms.rolling(time=20*hours_per_sol, center=True).mean('time')
	
	t_prime_rms = t_prime_rms.sel(time=slice(start_time, end_time))
	f = f.sel(time=slice(start_time, end_time))
	
	print('[Notice]: Calculating daily mean ...')
	t_prime_rms = t_prime_rms.coarsen(time=hours_per_sol, boundary='trim').mean('time')
	f = f.coarsen(time=hours_per_sol, boundary='trim').mean('time')
	
	plt.colorbar(ax.contourf(f.time, f.lat, t_prime_rms.T, levels=levels, cmap=cmap, norm=norm))
	ax.contour(f.time, f.lat, t_prime_rms.T, levels=levels, colors='k', linewidths=0.5)
	
	ax.yaxis.set_major_formatter(mticker.FuncFormatter(lat_formatter))
	set_mars_ls_axis(ax, f.time, f.Ls, [0, 60, 120, 180, 240, 300, 360])

def plot_wave_v(f, ax):
	print('[Notice]: Plotting vertical section of wave ...')
	print('[Notice]: Bandpass filtering temperature ...')
	nwt = 30 * hours_per_sol + 1
	fca = 1 / 30
	fcb = 1 / 1.5
	wgt = filwgts_lanczos(nwt, fca, fcb, fs=hours_per_sol)
	t_prime = lanczos_filter(f.t, wgt) # (8628, 24, 37, 60)

	t_prime_rms = np.sqrt((t_prime**2).mean('lon')) # (8628, 24, 37)
	t_prime_rms = t_prime_rms.rolling(time=20*hours_per_sol, center=True).mean('time') # (8628, 24, 37)

	zi = ((f.gz - f.gzs) / g * units.m).mean('lon') # (8628, 24, 37)
	zo = np.linspace(0, 80, 21) * 1000 * units.m
	t_prime_rms = vinterp_z(zi, t_prime_rms, zo, axis=1)
	time = f.time.sel(time=slice(start_time, end_time))
	Ls = f.Ls.sel(time=slice(start_time, end_time))

	print('[Notice]: Average between latitude 50 deg and 70 deg ...')
	t_prime_rms = t_prime_rms.sel(time=slice(start_time, end_time), lat=slice(50, 70)).mean('lat')

	plt.colorbar(ax.contourf(time, zo, t_prime_rms.T, levels=levels, cmap=cmap, norm=norm))
	ax.contour(time, zo, t_prime_rms.T, levels=levels, colors='k', linewidths=0.5)
	set_mars_ls_axis(ax, time, Ls, [0, 60, 120, 180, 240, 300, 360])

plot_wave_h(f.copy(), ax1)
plot_wave_v(f.copy(), ax2)

plt.tight_layout()
plt.savefig('wave.png', dpi=300)
