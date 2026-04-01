import argparse
from datetime import datetime, timezone
import xarray as xr
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.colors import BoundaryNorm, ListedColormap
from mpl_toolkits.axes_grid1 import make_axes_locatable
import matplotlib.colors as mcolors
import matplotlib.ticker as mticker
import matplotlib.dates as mdates
import matplotlib.path as mpath
import cartopy.crs as ccrs
import cartopy.util as cutil
from cartopy.io.shapereader import Reader as ShapeReader
from cartopy.feature import ShapelyFeature, COASTLINE
from metpy.interpolate import interpolate_1d
from metpy.units import units
import metpy.calc as calc
import pint
import os
import warnings
warnings.filterwarnings('ignore', message='Interpolation point out of data bounds encountered')

parser = argparse.ArgumentParser()
parser.add_argument('-i', '--input', help='Input model data', required=True)

g = 9.80616 * units.m / units.s ** 2
rd = 287.0 * units.J / units.kg / units.K
rv = 461.5 * units.J / units.kg / units.K
cp = 1004.5 * units.J / units.kg / units.K

def addfile(path, **kwargs):
	try:
		f = xr.open_dataset(path, **kwargs)
	except Exception as e:
		if 'unable to decode time unit' in str(e):
			f = xr.open_dataset(path, decode_times=False, **kwargs)
		else:
			raise
	return f

def parse_datetime(x):
	res = datetime.fromtimestamp(x.values.tolist() / 1e9, timezone.utc)
	return res

def wgt_mean(wgt, x):
	return x.weighted(wgt).mean(dim=('lat', 'lon'))

def vinterp_z(zi, var, zo, axis=0):
	res = interpolate_1d(zo, zi, var, axis=axis)
	dims = tuple('z' if x == 'lev' or x == 'ilev' else x for x in var.dims)
	coords = {d: var.coords[d] for d in dims if d != 'z'}
	tmp = zo if isinstance(zo, list) or (isinstance(zo, pint.Quantity) and zo.ndim > 0) else [zo]
	coords['z'] = xr.DataArray([z.to('m').magnitude for z in tmp], dims=['z'], attrs={'long_name': 'Height', 'units': 'm'})
	res = xr.DataArray(res, coords=coords, dims=dims)
	res.attrs = var.attrs
	if 'lev' in res.dims:
		res['lev'] = zo
		res['lev'].attrs = {'units': zo.units, 'long_name': 'Height'}
	elif 'ilev' in res.dims:
		res['ilev'] = zo
		res['ilev'].attrs = {'units': zo.units, 'long_name': 'Height'}
	return res

def vinterp_p(pi, var, po, axis=0):
	res = interpolate_1d(po, pi, var, axis=axis)
	dims = tuple('p' if x == 'lev' or x == 'ilev' else x for x in var.dims)
	coords = {d: var.coords[d] for d in dims if d != 'p'}
	tmp = po if isinstance(po, list) or (isinstance(po, pint.Quantity) and po.ndim > 0) else [po]
	coords['p'] = xr.DataArray([p.to('Pa').magnitude for p in tmp], dims=['p'], attrs={'long_name': 'Pressure', 'units': 'Pa'})
	res = xr.DataArray(res, coords=coords, dims=dims)
	res.attrs = var.attrs
	return res

def plot_contour_lon(ax, var,
	cmap=None,
	norm=None,
	levels=None,
	contour_levels=None,
	ticks=None,
	left_string=None,
	right_string=None,
	invert_yaxis=False,
	with_grid=True,
	font_size=8,
	use_scientific=False,
	with_contour=False,
	with_contour_label=False,
	with_fill=True,
	linewidth=0.5,
	cbar_orient='vertical'):
	if left_string is not None:
		ax.set_title(left_string)
	elif 'long_name' in var.attrs:
		ax.set_title(var.long_name)
	else:
		ax.set_title('')
	ax.title.set_fontsize(font_size)
	if 'lon' in var.dims:
		lon = var.lon.copy()
	elif 'ilon' in var.dims:
		lon = var.ilon.copy()
	else:
		print(f'[Error]: Variable {var.name} has no lon or ilon dimension!')
		exit(1)
	if 'lev' in var.dims:
		lev = var.lev.copy()
	elif 'ilev' in var.dims:
		lev = var.ilev.copy()
	elif 'z' in var.dims:
		lev = var.z.copy()
	elif 'p' in var.dims:
		lev = var.p.copy()
	else:
		print(f'[Error]: Variable {var.name} has no lev dimension!')
		exit(1)
	if 'long_name' in lev and 'units' in lev:
		ax.set_ylabel(f'{lev.long_name} ({lev.units})', fontsize=font_size)
	if levels is not None and norm is None:
		if with_fill:
			im = ax.contourf(lon, lev, var, cmap=cmap, levels=levels, extend='both')
		if with_contour or with_contour_label:
			if contour_levels is not None:
				im2 = ax.contour(lon, lev, var, levels=contour_levels, linewidths=linewidth, colors='k')
			else:
				im2 = ax.contour(lon, lev, var, levels=levels, linewidths=linewidth, colors='k')
			if with_contour_label:
				if contour_levels is not None:
					ax.clabel(im2, contour_levels)
				else:
					ax.clabel(im2, levels)
	elif levels is None and norm is not None:
		if with_fill:
			im = ax.contourf(lon, lev, var, cmap=cmap, norm=norm, levels=norm.boundaries, extend='both')
		if with_contour or with_contour_label:
			if contour_levels is not None:
				im2 = ax.contour(lon, lev, var, norm=norm, levels=contour_levels, linewidths=linewidth, colors='k')
			else:
				im2 = ax.contour(lon, lev, var, norm=norm, levels=norm.boundaries, linewidths=linewidth, colors='k')
			if with_contour_label:
				if contour_levels is not None:
					ax.clabel(im2, levels=contour_levels)
				else:
					ax.clabel(im2, levels=norm.boundaries)
	else:
		if with_fill:
			im = ax.contourf(lon, lev, var, cmap=cmap, extend='both')
		if with_contour or with_contour_label:
			im2 = ax.contour(lon, lev, var, levels=levels, linewidths=linewidth, colors='k')
			if with_contour_label:
				ax.clabel(im2, levels)
	if invert_yaxis: ax.invert_yaxis()
	if with_grid:
		ax.grid(True)
	if cbar_orient == 'vertical':
		cax = make_axes_locatable(ax).append_axes('right', size='2%', pad=0.05, axes_class=plt.Axes)
	else:
		cax = make_axes_locatable(ax).append_axes('bottom', size='5%', pad=0.3, axes_class=plt.Axes)
	if levels is not None and norm is None:
		if ticks is not None:
			cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient, boundaries=levels, ticks=ticks)
		else:
			cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient, boundaries=levels)
	elif levels is None and norm is not None:
		if ticks is not None:
			cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient, boundaries=norm.boundaries[1::2], ticks=ticks)
		else:
			cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient, boundaries=norm.boundaries[1::2], ticks=norm.boundaries[1::2])
	else:
		cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient)
	formatter = mticker.ScalarFormatter(useMathText=True)
	if use_scientific:
		formatter.set_scientific(True)
		formatter.set_powerlimits((0, 0))
	cbar.formatter = formatter
	cbar.ax.tick_params(labelsize=font_size)
	cbar.update_ticks()

def plot_contour_lat(ax, var,
	dims=['lat', 'lev'],
	cmap=None,
	norm=None,
	levels=None,
	ticks=None,
	left_string=None,
	right_string=None,
	invert_yaxis=False,
	log_yaxis=False,
	with_grid=True,
	font_size=8,
	use_scientific=False,
	with_contour=False,
	with_contour_label=False,
	linewidth=0.5,
	cbar_orient='vertical'):
	if left_string is not None:
		ax.set_title(left_string)
	elif 'long_name' in var.attrs:
		ax.set_title(var.long_name)
	else:
		ax.set_title('')
	ax.title.set_fontsize(font_size)

	if dims[0] == 'lat':
		if 'lat' in var.dims:
			x = var.lat.copy()
		elif 'ilat' in var.dims:
			x = var.ilat.copy()
		else:
			print(f'[Error]: Variable {var.name} has no lat or ilat dimension!')
			exit(1)
	elif dims[0] in var.dims:
		x = var[dims[0]].copy()
	else:
		print(f'[Error]: Variable {var.name} has no {dims[0]} dimension!')
		exit(1)
	if dims[1] == 'lev':
		if 'lev' in var.dims:
			y = var.lev.copy()
		elif 'ilev' in var.dims:
			y = var.ilev.copy()
		elif 'z' in var.dims:
			y = var.z.copy()
		elif 'p' in var.dims:
			y = var.p.copy()
		else:
			print(f'[Error]: Variable {var.name} has no lev, ilev, z or p dimension!')
			exit(1)
	elif dims[1] in var.dims:
		y = var[dims[1]].copy()
	else:
		print(f'[Error]: Variable {var.name} has no {dims[1]} dimension!')
		exit(1)
	if levels is not None and norm is None:
		im = ax.contourf(x, y, var, cmap=cmap, levels=levels, extend='both')
		if with_contour or with_contour_label:
			im2 = ax.contour(x, y, var, levels=levels, linewidths=linewidth, colors='k')
			if with_contour_label: ax.clabel(im2, levels)
	elif levels is None and norm is not None:
		im = ax.contourf(x, y, var, cmap=cmap, norm=norm, levels=norm.boundaries, extend='both')
		if with_contour or with_contour_label:
			im2 = ax.contour(x, y, var, norm=norm, levels=norm.boundaries, linewidths=linewidth, colors='k')
			if with_contour_label: ax.clabel(im2, norm.boundaries)
	else:
		im = ax.contourf(x, y, var, cmap=cmap, extend='both')
		if with_contour or with_contour_label:
			im2 = ax.contour(x, y, var, levels=levels, linewidths=linewidth, colors='k')
			if with_contour_label: ax.clabel(im2, levels)
	if invert_yaxis: ax.invert_yaxis()
	if log_yaxis: ax.set_yscale('log')
	if with_grid:
		ax.grid(True)
	if cbar_orient == 'vertical':
		cax = make_axes_locatable(ax).append_axes('right', size='2%', pad=0.05, axes_class=plt.Axes)
	else:
		cax = make_axes_locatable(ax).append_axes('bottom', size='5%', pad=0.3, axes_class=plt.Axes)
	if levels is not None and norm is None:
		if ticks is not None:
			cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient, boundaries=levels, ticks=ticks)
		else:
			cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient, boundaries=levels)
	elif levels is None and norm is not None:
		if ticks is not None:
			cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient, boundaries=norm.boundaries[1::2], ticks=ticks)
		else:
			cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient, boundaries=norm.boundaries[1::2], ticks=norm.boundaries[1::2])
	else:
		cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient)
	if dims[0] in ('lat', 'ilat'):
		ax.xaxis.set_major_formatter(mticker.FuncFormatter(lat_formatter))
	elif dims[1] in ('lat', 'ilat'):
		ax.yaxis.set_major_formatter(mticker.FuncFormatter(lat_formatter))
	formatter = mticker.ScalarFormatter(useMathText=True)
	if use_scientific:
		formatter.set_scientific(True)
		formatter.set_powerlimits((0, 0))
	cbar.formatter = formatter
	cbar.ax.tick_params(labelsize=font_size)
	cbar.update_ticks()

def plot_contour_map(ax, var,
	lon=None,
	lat=None,
	cmap=None,
	levels=None,
	norm=None,
	left_string=None,
	right_string=None,
	with_grid=True,
	font_size=8,
	add_cyclic_point=True,
	use_scientific=False,
	show_lat_labels=True,
	with_fill=True,
	with_contour=False,
	with_contour_label=False,
	contour_levels=None,
	ticks=None,
	linewidth=0.5,
	transform_first=True,
	with_cbar=True,
	cbar_orient='vertical'):

	if not with_fill: with_contour = True
	if left_string is not None:
		ax.set_title(left_string)
	elif 'long_name' in var.attrs:
		ax.set_title(var.long_name)
	else:
		ax.set_title('')
	ax.title.set_fontsize(font_size)
	if lon is None:
		if 'lon' in var.dims:
			lon = var.lon.copy()
		elif 'ilon' in var.dims:
			lon = var.ilon.copy()
		else:
			print(f'[Error]: Variable {var.name} has no lon or ilon dimension!')
			exit(1)
	if lat is None:
		if 'lat' in var.dims:
			lat = var.lat.copy()
		elif 'ilat' in var.dims:
			lat = var.ilat.copy()
		else:
			print(f'[Error]: Variable {var.name} has no lat or ilat dimension!')
			exit(1)
	if add_cyclic_point: var, lon = cutil.add_cyclic_point(var, coord=lon)
	# Use transform_first as in https://scitools.org.uk/cartopy/docs/latest/gallery/scalar_data/contour_transforms.html to avoid failure in contouring.
	if isinstance(ax.projection, ccrs.NorthPolarStereo) or isinstance(ax.projection, ccrs.SouthPolarStereo):
		transform_first = False
	lon2d, lat2d = np.meshgrid(lon, lat) # Needs 2D coordinates for transform_first=True.
	if with_fill:
		im = ax.contourf(lon2d, lat2d, var, transform=ccrs.PlateCarree(), cmap=cmap, levels=levels, norm=norm, extend='both', transform_first=transform_first)
	if with_contour or with_contour_label:
		if contour_levels is None:
			im2 = ax.contour(lon2d, lat2d, var, transform=ccrs.PlateCarree(), levels=levels, linewidths=linewidth, colors='k', transform_first=transform_first)
		else:
			im2 = ax.contour(lon2d, lat2d, var, transform=ccrs.PlateCarree(), levels=contour_levels, linewidths=linewidth, colors='k', transform_first=transform_first)
		if with_contour_label:
			if contour_levels is None:
				ax.clabel(im2, levels)
			else:
				ax.clabel(im2, contour_levels)
	if with_grid:
		gl = ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, color='gray', alpha=0.5, linestyle='--')
		gl.top_labels = False
		gl.right_labels = False
		gl.xformatter = ccrs.cartopy.mpl.gridliner.LONGITUDE_FORMATTER
		gl.yformatter = ccrs.cartopy.mpl.gridliner.LATITUDE_FORMATTER
		gl.xlabel_style = {'size': font_size}
		gl.ylabel_style = {'size': font_size if show_lat_labels else 0}
	if with_fill and with_cbar:
		cax = make_axes_locatable(ax).append_axes('right', size='2%', pad=0.05, axes_class=plt.Axes)
		if ticks is not None:
			cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient, ticks=ticks)
		else:
			cbar = plt.colorbar(im, cax=cax, orientation=cbar_orient)
		formatter = mticker.ScalarFormatter(useMathText=True)
		if use_scientific:
			formatter.set_scientific(True)
			formatter.set_powerlimits((0, 0))
		cbar.formatter = formatter
		cbar.ax.tick_params(labelsize=font_size)
		cbar.ax.yaxis.get_offset_text().set_fontsize(6)
		cbar.update_ticks()

	if isinstance(ax.projection, ccrs.NorthPolarStereo):
		theta = np.linspace(0, 2 * np.pi, 100)
		center, radius = [0.5, 0.5], 0.5
		verts = np.vstack([np.sin(theta), np.cos(theta)]).T
		circle = mpath.Path(verts * radius + center)
		ax.set_boundary(circle, transform=ax.transAxes)

def plot_time_series(ax, time, var, ylim=None, label=None, color=None, font_size=8, xlabel=None, xticks=None, xticklabels=None):
	ax.plot(time, var, '-', color=color, label=label)
	ax.tick_params(axis='both', labelsize=font_size)
	if xticks is not None and xticklabels is not None:
		ax.set_xticks(list(xticks))
		ax.set_xticklabels(list(xticklabels))
	if ylim is not None: ax.set_ylim(ylim)
	if 'long_name' in var.attrs:
		ax.set_title(var.long_name)
	ax.title.set_fontsize(font_size)
	if time.dtype == '<M8[ns]':
		# locator = mdates.AutoDateLocator(maxticks=4, interval_multiples=True)
		locator = mdates.DayLocator(interval=60)
		formatter = mdates.AutoDateFormatter(locator)
		ax.xaxis.set_major_locator(locator)
		ax.xaxis.set_major_formatter(formatter)
		ax.set_xlabel('Time')
	else:
		ax.set_xlabel('Hours')
	if xlabel is not None:
		ax.set_xlabel(xlabel)
		ax.xaxis.set_major_locator(plt.MaxNLocator(nbins=10))

def window_closed(event):
	plt.close()
	exit(0)

last_update_time = None
def update_plot(data_path, fig, plot_func, output=None):
	global last_update_time
	modified_time = os.path.getmtime(data_path)
	if last_update_time != None:
		if last_update_time < modified_time:
			last_update_time = modified_time
			need_update = True
		else:
			need_update = False
	else:
		last_update_time = modified_time
		need_update = True

	if not need_update: return

	fig.clf()

	plot_func(data_path, fig)

	plt.tight_layout()
	if output is not None:
		plt.savefig(output, dpi=300)
	else:
		plt.draw()

def loop_plot(data_path, fig, plot_func, update_seconds=10, output=None):
	fig.canvas.mpl_connect('close_event', window_closed)
	while True:
		try:
			update_plot(data_path, fig, plot_func, output)
		except Exception as e:
			# print(e)
			pass
		plt.pause(update_seconds)

def set_mars_ls_axis(ax, time_array, ls_array, target_ls=None):
	ls_cont = np.unwrap(ls_array, period=360)

	if target_ls is None:
		target_ls = [0, 90, 180, 270, 360]

	target_ls_points = []
	base_ls = np.floor(ls_cont[0] / 360) * 360
	for t in target_ls:
		actual_t = t + base_ls
		if actual_t < ls_cont[0] - 1e-5:
			actual_t += 360
		if actual_t <= ls_cont[-1] + 1e-5:
			target_ls_points.append(actual_t)

	xticks = np.interp(target_ls_points, ls_cont, time_array)

	labels = []
	for val in target_ls_points:
		orig_val = int(round(val))
		display_val = orig_val % 360

		if display_val == 0 and orig_val > 0:
			labels.append("360°")
		else:
			labels.append(str(display_val) + '°')

	ax.set_xticks(xticks)
	ax.set_xticklabels(labels)
	ax.set_xlim(time_array.min(), time_array.max())
	ax.set_xlabel('Solar Longitude ($L_s$)')

def lat_formatter(x, pos):
	if x > 0:
		return f'{int(x)}°N'
	elif x < 0:
		return f'{int(abs(x))}°S'
	else:
		return '0°'

