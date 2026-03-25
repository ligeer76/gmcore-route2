#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *

parser.add_argument('-f', '--hours-per-sol', type=int, required=True)
parser.add_argument('--my', type=int, required=True)
args = parser.parse_args()

f = addfile(args.input)
f = f[['phs', 'tausurf', 'MY', 'Ls']]

print('[Notice]: Masking dataset ...')
valid_times = f.time[(f.MY == args.my)]
f = f.sel(time=valid_times)

lat = f.lat
f = f.coarsen(time=args.hours_per_sol, boundary='trim').mean('time')
phs = f.phs
tausurf = f.tausurf
Ls = f.Ls
time = f.time

cdod610 = tausurf * 610 / phs / 3.67
cdod610 = cdod610.mean('lon').transpose()

print('[Notice]: Plotting ...')
levels = np.array([
	0.0,
	0.075,
	0.15,
	0.225,
	0.3,
	0.375,
	0.45,
	0.525,
	0.6,
	0.675,
	0.75,
	0.825,
	0.9,
	0.975,
	1.0
])
levels = np.linspace(0, 0.25, 15)
colors = ListedColormap([
	'#EF74E7',
	'#8A09C8',
	'#440776',
	'#121DF9',
	'#0F8AF6',
	'#00BCF7',
	'#00FFFD',
	'#BEFE7A',
	'#FEFD38',
	'#FDBE2E',
	'#FDBE2E',
	'#FC6E21',
	'#FF0017',
	'#AA1423'
])

fig = plt.figure(figsize=(8, 3))
ax = fig.add_subplot(1, 1, 1)
plt.colorbar(ax.contourf(time, lat, cdod610, levels=levels, cmap=colors, extend='both'), pad=0.01)
set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 270, 360])
ax.set_xlabel('Ls (deg)')
ax.set_ylabel('Latitude')

plt.tight_layout()
plt.savefig('cdod610.png', dpi=300)
