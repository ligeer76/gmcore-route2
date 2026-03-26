import numpy as np
import xarray as xr
from scipy.signal import firwin, convolve

def filwgts_lanczos(nwt, fca, fcb, fs=None):
	wgt = firwin(nwt, [fca, fcb], pass_zero='bandpass', window='lanczos', fs=fs)
	wgt = wgt - np.mean(wgt)
	return wgt

def lanczos_filter(data, weights, dim='time'):
	def filter_func(x):
		return convolve(x, weights, mode='same', method='direct')

	res = xr.apply_ufunc(
		filter_func, data,
		input_core_dims=[[dim]],
		output_core_dims=[[dim]],
		vectorize=True,
		dask='parallelized' if data.chunks else 'forbidden',
		output_dtypes=[data.dtype]
	).transpose(*data.dims)
	return res
