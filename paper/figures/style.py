"""Common style of all figures of the paper (one place for font, size, colour, panel labels)."""
import pathlib, sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]; DATA = ROOT / 'data'; CACHE = ROOT / 'cache'
mpl.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.titlesize": 8, "axes.linewidth": 0.6, "lines.linewidth": 1.0, "lines.markersize": 4, "mathtext.fontset": "stix", "font.family": "STIXGeneral",
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.major.width": 0.6, "ytick.major.width": 0.6, "legend.frameon": False, "savefig.dpi": 600, "errorbar.capsize": 1.5})
COLW, TEXTW = 3.375, 7.0
A_LAT = 4 * np.pi / np.sqrt(3)
# one colour and marker per object, the same in every figure (Okabe-Ito)
FULL, RING, KAPPA, MODEL, INK = '#0072B2', '#D55E00', '#7A7A7A', '#009E73', '#222222'
E_COL = {0.1: '#E69F00', 0.2: '#0072B2', 0.4: '#882255'}; E_MK = {0.1: '^', 0.2: 'o', 0.4: 's'}


def label(ax, s, dx=-0.19, dy=1.03):
    ax.text(dx, dy, f'({s})', transform=ax.transAxes, fontsize=8, va='bottom', ha='left')


def wilson(k, n, z=1.0):
    """1 sigma Wilson interval of a fraction, as error-bar lengths below and above k / n"""
    k, n = np.asarray(k, float), np.asarray(n, float); p = k / n; d = 1 + z * z / n; c = (p + z * z / 2 / n) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / d
    return np.maximum(p - (c - h), 0), np.maximum((c + h) - p, 0)


def save(fig, name):
    fig.savefig(HERE / f'{name}.pdf'); (CACHE / 'paper_png').mkdir(exist_ok=True); fig.savefig(CACHE / 'paper_png' / f'{name}.png', dpi=300); plt.close(fig)
