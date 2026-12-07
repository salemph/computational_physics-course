import os
_LEC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # lecture_codes/ (portable, no absolute paths)
"""Shared matplotlib style for all lecture figures (validated palette, light mode)."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17']
MK = ['o', 's', '^', 'D', 'v', 'P']
INK, INK2, GRID = '#1f1f1f', '#5c5c5c', '#e3e3e3'

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.titlesize': 10,
    'axes.labelsize': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': True,
    'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.spines.top': False,
    'axes.spines.right': False, 'lines.linewidth': 2.0, 'lines.markersize': 5,
    'legend.frameon': False, 'legend.fontsize': 8, 'figure.dpi': 150,
    'savefig.bbox': 'tight', 'axes.prop_cycle': matplotlib.cycler(color=C),
})
FIG = os.path.join(_LEC, 'figs/')
os.makedirs(FIG, exist_ok=True)
os.makedirs(os.path.join(_LEC, 'out'), exist_ok=True)


def save(fig, name):
    fig.savefig(FIG + name + '.png', dpi=200)
    plt.close(fig)
