#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *

parser.add_argument('-f', '--hours-per-sol', type=int, required=True)
parser.add_argument('--my', type=int, required=True)
parser.add_argument('-l', '--loop', action='store_true', help='Loop the plot')
args = parser.parse_args()

fig = plt.figure(figsize=(20, 10))

def plot(data_path, fig):
	f = addfile(args.input)
	f = f[['phs', 'tausurf', 'rhod', 'gz_lev', 'reff_dst', 'taux', 'tauy', 'ht_pbl', 'dstflx_ddl', 'dstflx_wsl', 'MY', 'Ls']]

	if args.my == -1:
		args.my = f.MY[-1]

	if not args.loop:
		print('[Notice]: Masking dataset ...')
	valid_times = f.time[(f.MY == args.my)]
	f = f.sel(time=valid_times)

	lat = f.lat
	f = f.coarsen(time=args.hours_per_sol, boundary='trim').mean('time')
	phs = f.phs
	tausurf = f.tausurf
	rhod = f.rhod
	gz_lev = f.gz_lev
	reff_dst = f.reff_dst
	taux = f.taux
	tauy = f.tauy
	ht_pbl = f.ht_pbl
	dstflx_ddl = f.dstflx_ddl
	dstflx_wsl = f.dstflx_wsl
	Ls = f.Ls
	time = f.time

	cdod610 = tausurf * 610 / phs / 3.67
	cdod610 = cdod610.mean('lon').transpose()
	dz = rhod
	dz[:] = (gz_lev.diff('ilev') / 3.72).values
	wgt = rhod * dz
	reff = (reff_dst * wgt).sum('lev') / wgt.sum('lev')
	reff = reff.mean('lon').transpose()
	stress = np.sqrt(taux**2 + tauy**2).mean('lon').transpose()
	ht_pbl = ht_pbl.mean('lon').transpose()
	dstflx_ddl = dstflx_ddl.mean('lon').transpose()
	dstflx_wsl = dstflx_wsl.mean('lon').transpose()

	if not args.loop:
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

	levels = np.linspace(0, 0.51, 18)
	colors = ListedColormap([
		'#C2E9F9',
		'#96D8F4',
		'#72B9E1',
		'#5197CC',
		'#3D8BAA',
		'#3C9B75',
		'#3DAB4B',
		'#80C04E',
		'#CFD759',
		'#F9CB57',
		'#F89242',
		'#F66032',
		'#E73B2C',
		'#D91D29',
		'#C20025',
		'#A70020',
		'#89041B'
	])

	ax = fig.add_subplot(3, 2, 1)
	plt.colorbar(ax.contourf(time, lat, cdod610, levels=levels, cmap=colors, extend='both'), pad=0.01)
	set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 225, 270, 315, 360])
	ax.set_xlabel('Ls (deg)')
	ax.set_ylabel('Latitude')
	ax.set_title('CDOD@610Pa')

	ax = fig.add_subplot(3, 2, 2)
	plt.colorbar(ax.contourf(time, lat, reff, levels=np.linspace(0, 2.0e-6, 11), cmap='jet', extend='both'), pad=0.01)
	set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 225, 270, 315, 360])
	ax.set_xlabel('Ls (deg)')
	ax.set_ylabel('Latitude')
	ax.set_title('Effective Radius (m)')

	ax = fig.add_subplot(3, 2, 3)
	plt.colorbar(ax.contourf(time, lat, dstflx_ddl, levels=np.linspace(0, 1.0e-9, 11), cmap='pink_r', extend='both'), pad=0.01)
	set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 225, 270, 315, 360])
	ax.set_xlabel('Ls (deg)')
	ax.set_ylabel('Latitude')
	ax.set_title('Dust Devil Lifting (kg m-2 s-1)')

	ax = fig.add_subplot(3, 2, 4)
	plt.colorbar(ax.contourf(time, lat, dstflx_wsl, levels=np.linspace(0, 1.0e-8, 11), cmap='pink_r', extend='both'), pad=0.01)
	set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 225, 270, 315, 360])
	ax.set_xlabel('Ls (deg)')
	ax.set_ylabel('Latitude')
	ax.set_title('Wind Stress Dust Lifting (kg m-2 s-1)')

	ax = fig.add_subplot(3, 2, 5)
	plt.colorbar(ax.contourf(time, lat, ht_pbl, levels=np.linspace(-2.5, 10, 11), cmap='Reds', extend='both'), pad=0.01)
	set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 225, 270, 315, 360])
	ax.set_xlabel('Ls (deg)')
	ax.set_ylabel('Latitude')
	ax.set_title('PBL Heat ()')

	ax = fig.add_subplot(3, 2, 6)
	plt.colorbar(ax.contourf(time, lat, stress, levels=np.linspace(0, 0.03, 11), cmap='Blues', extend='both'), pad=0.01)
	set_mars_ls_axis(ax, time, Ls, [0, 90, 180, 225, 270, 315, 360])
	ax.set_xlabel('Ls (deg)')
	ax.set_ylabel('Latitude')
	ax.set_title('Surface Wind Stress (Pa)')

	f.close()

if args.loop:
	loop_plot(args.input, fig, plot)
else:
	plot(args.input, fig)
	plt.tight_layout()
	plt.savefig('cdod610.png', dpi=300)
