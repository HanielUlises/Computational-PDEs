"""Figure style shared by the examples.

CMU Serif text with Computer Modern mathematics, inward ticks on all four
sides, (a)/(b) panel labels, and the sequential and diverging palettes used
throughout the repository.
"""

import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap

BLUES = ['#eef2f7', '#a9bdd3', '#5f82a8', '#2b4f7a', '#0b1f3a']
HEAT = ['#fff7ec', '#fdd49e', '#fc8d59', '#d7301f', '#7f0000']
DIVERGING = ['#08306b', '#4f8fc0', '#f7f7f7', '#e3735a', '#67000d']

blues = LinearSegmentedColormap.from_list('paper_blues', BLUES)
heat = LinearSegmentedColormap.from_list('paper_heat', HEAT)
diverging = LinearSegmentedColormap.from_list('paper_diverging', DIVERGING)

INK = '#303030'
RED = '#c0392b'
BLUE = '#2b6cb0'


def use():
    mpl.rcParams.update({
        'font.family': 'serif',
        'font.serif': ['CMU Serif', 'DejaVu Serif'],
        'mathtext.fontset': 'cm',
        'font.size': 11,
        'axes.titlesize': 11,
        'axes.labelsize': 11,
        'axes.linewidth': 0.8,
        'axes.unicode_minus': True,
        'xtick.direction': 'in',
        'ytick.direction': 'in',
        'xtick.top': True,
        'ytick.right': True,
        'xtick.minor.visible': True,
        'ytick.minor.visible': True,
        'legend.frameon': False,
        'legend.fontsize': 10,
        'lines.linewidth': 1.2,
        'savefig.dpi': 150,
        'savefig.bbox': 'tight',
        'image.origin': 'lower',
    })


def panel(ax, label, x=-0.02, y=1.03):
    """Writes '(label)' just above the top-left corner of the axes."""
    ax.text(x, y, f'({label})', transform=ax.transAxes, ha='right', va='bottom', fontsize=12)
