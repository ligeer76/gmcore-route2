#!/usr/bin/env python3

import os
import sys
sys.path.append(os.path.dirname(__file__) + '/..')
from gmcore_plot import *

parser.add_argument('--my', type=int, default=1)
args = parser.parse_args()

f = addfile(args.input)
ds = pd.read_csv('../../data/mars/climate_t15.csv')

valid_times = f.time[(f.MY == args.my)]
print('[Notice]: Masking dataset ...')
f = f.sel(time=valid_times)

print('[Notice]: Plotting ...')
fig = plt.figure(figsize=(8, 5))

ax = fig.add_subplot(1, 1, 1)
ax.set_ylim(150, 225)
plot_time_series(ax, f.Ls[:-24], f.t15[:-24], color='red', label='GoMars', xlabel='Ls')
plot_time_series(ax, ds['Ls'], ds['T15'], color='black', label='Climate', xlabel='Ls')
ax.legend()

plt.tight_layout()
plt.savefig('t15.png')
