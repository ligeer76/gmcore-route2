#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *

parser.add_argument('--my', type=int, default=1)
args = parser.parse_args()

f = addfile(args.input, decode_times=False)
f = f[['MY', 'Ls', 'u', 'ph']]

print('[Notice]: Masking dataset ...')
valid_times = f.time[(f.MY.compute() == args.my)]
start_time = valid_times.min().values
end_time = valid_times.max().values
f = f.sel(time=slice(start_time, end_time))

p_plot = np.linspace(10, 1000, 51) * units.Pa

lat = f.lat
Ls = f.Ls.compute()
p = f.ph
u = f.u

# Ls 0
print('[Notice]: Calculating 30 deg Ls average of U wind component at Ls 0 ...')
mask = (Ls <= 15) | (Ls >= 345)
up = vinterp_p(p.where(mask, drop=True), u.where(mask, drop=True), p_plot, axis=1).compute()
u_Ls000 = up.mean(['time', 'lon'], skipna=True).compute()
# Ls 90
print('[Notice]: Calculating 30 deg Ls average of U wind component at Ls 90 ...')
mask = (Ls >= 75) & (Ls <= 105)
up = vinterp_p(p.where(mask, drop=True), u.where(mask, drop=True), p_plot, axis=1).compute()
u_Ls090 = up.mean(['time', 'lon'], skipna=True).compute()
# Ls 180
print('[Notice]: Calculating 30 deg Ls average of U wind component at Ls 180 ...')
mask = (Ls >= 165) & (Ls <= 195)
up = vinterp_p(p.where(mask, drop=True), u.where(mask, drop=True), p_plot, axis=1).compute()
u_Ls180 = up.mean(['time', 'lon'], skipna=True).compute()
# Ls 270
print('[Notice]: Calculating 30 deg Ls average of U wind component at Ls 270 ...')
mask = (Ls >= 255) & (Ls <= 285)
up = vinterp_p(p.where(mask, drop=True), u.where(mask, drop=True), p_plot, axis=1).compute()
u_Ls270 = up.mean(['time', 'lon'], skipna=True).compute()

fig = plt.figure(figsize=(10, 10))

levels = np.linspace(-100, 200, 61)
cmap = ListedColormap([
	'#EC94FF',
	'#E276F9',
	'#D954FE',
	'#CD34F7',
	'#B714FA',
	'#A600F8',
	'#9601F3',
	'#8600EE',
	'#7A00EC',
	'#6F07E9',
	'#6711E5',
	'#5F28E8',
	'#5B3BE7',
	'#5A50ED',
	'#5665F0',
	'#547CF6',
	'#5296FA',
	'#51B3FD',
	'#52C8FF',
	'#4ADCF4',
	'#46EBF0',
	'#3CF5E0',
	'#32FDD0',
	'#28FEBB',
	'#19FC9B',
	'#13F985',
	'#0DF06A',
	'#07E750',
	'#04DE39',
	'#09D621',
	'#0AD010',
	'#17D606',
	'#24DD03',
	'#3AE500',
	'#50EF00',
	'#69FA00',
	'#81FE03',
	'#A0FE01',
	'#BFFD01',
	'#D0FF02',
	'#E1FE03',
	'#EEF601',
	'#F7EB01',
	'#FDDC04',
	'#FDC801',
	'#FEAE01',
	'#FF9701',
	'#FB8104',
	'#F86D00',
	'#F25903',
	'#EF4702',
	'#E63501',
	'#E12B04',
	'#D72510',
	'#D72616',
	'#D22B22',
	'#D73834',
	'#DA4948',
	'#E26560',
	'#EC7F6E',
	'#F6987C',
	'#F7B584'
])

# levels = np.linspace(-200, 200, 21)
# cmap = 'jet'

ax = fig.add_subplot(2, 2, 1)
plot_contour_lat(ax, u_Ls000, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=True)
ax = fig.add_subplot(2, 2, 2)
plot_contour_lat(ax, u_Ls090, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=True)
ax = fig.add_subplot(2, 2, 3)
plot_contour_lat(ax, u_Ls180, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=True)
ax = fig.add_subplot(2, 2, 4)
plot_contour_lat(ax, u_Ls270, levels=levels, cmap=cmap, log_yaxis=True, invert_yaxis=True, with_contour=True)

plt.tight_layout()
plt.savefig('season_u.png', dpi=300)
