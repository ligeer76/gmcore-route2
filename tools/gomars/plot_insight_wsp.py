#!/usr/bin/env python3

import xarray as xr
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties as PltFontProperties
import matplotlib.ticker as ticker
from matplotlib.ticker import MultipleLocator, FormatStrFormatter ,FixedLocator

f_obs = xr.open_dataset('../../data/mars/insight_vmean.nc')
f_model = xr.open_dataset('mars.5deg.h0.nc', decode_times=False)

lon_obs = 135.623447
lat_obs = 4.502384

valid_times = f_model.time[(f_model.MY == 1)]
f_model = f_model.sel(time=valid_times)

u_model = f_model.u.isel(lev=-1).interp(lon=lon_obs, lat=lat_obs, method='linear')
v_model = f_model.v.isel(lev=-1).interp(lon=lon_obs, lat=lat_obs, method='linear')
wsp_model = np.sqrt(u_model**2 + v_model**2).coarsen(time=24, boundary='trim').mean()[:-1]

fig = plt.figure(figsize=(8, 5))
ax = fig.add_subplot(1, 1, 1)

ax.scatter(f_obs.ls[97:657], f_obs.v_mean[97:657], s=5, color='black', marker='o', label='InSight')
ax.plot(f_model.Ls[::24][:-1], wsp_model, color='red', label='GoMars 5deg')
ax.set_xlabel("Ls (deg)", fontsize=13)
ax.set_ylabel("Diurnal mean wind velocity (m s$^{-1}$)", fontsize=13)
ax.legend()

xmajorLocator = MultipleLocator(30)
xminorLocator = MultipleLocator(10)
ax.xaxis.set_major_locator(xmajorLocator)
ax.xaxis.set_minor_locator(xminorLocator)

ymajorLocator = MultipleLocator(2)
yminorLocator = MultipleLocator(1)
ax.yaxis.set_major_locator(ymajorLocator)
ax.yaxis.set_minor_locator(yminorLocator)

ax.tick_params(axis='x', direction='in')
ax.tick_params(axis='y', direction='in')
ax.tick_params(which='minor', direction='in')
ax.tick_params(axis='x', top=True, direction='in')
ax.tick_params(axis='y', right=True, direction='in')
ax.tick_params(axis='x', top=True, which='minor', direction='in')
ax.tick_params(axis='y', right=True, which='minor', direction='in')
ax.tick_params(which='major', length=8, width=1)
ax.tick_params(which='minor', length=4, width=1)

ax.set_xlim(0, 360)
ax.set_ylim(0, 13)

ax.tick_params(axis='both', which='major', labelsize=13)

plt.show()
