"""Misorientation across the grain boundaries that survive when the off-ring waves are damped (notes 5.52).

e = 0.2, g2 = 1, discs well above threshold: Swift-Hohenberg as it is at x = 4.5, band0.35-0.5 damped at x = 8, undamped ring 0.4 at x = 6 and 0.33 at x = 12
(x = R sqrt(eps0) / a), 24 spots, fields kept for 6.  The orientation psi6 / |psi6| is compared at points 2.5 a apart, wherever both ends are ordered (|z| > 0.7);
pairs differing by more than 5 deg are the boundaries (a condition on |z| between them would miss angles below 20 deg).  Histogram of the difference, 0-30 deg.
Usage: python 58_misorientation.py run | (no argument: table, data/misorientation.csv, fig49)
"""
from _common import *
import numpy as np, sys, csv, importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from frt import sh
import scipy.fft as sfft
from scipy.ndimage import gaussian_filter

sp = importlib.util.spec_from_file_location('s57', Path(__file__).with_name('57_offring_waves.py')); s57 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s57); s48 = s57.s48; A = s48.A_LAT
SETS = [('win9', 4.5), ('band0.35-0.5', 8.0), ('win0.4', 6.0), ('win0.33', 12.0)]                  # win9: nothing damped
NS, G = 24, 1.0; BINS = np.arange(0, 31, 5.0)
name = lambda v, x, s: CACHE / f'misori_{v}_x{x:g}_s{s}.npy'


def field(u):
    """psi6-like orientation field z / env of the pattern and its local amplitude."""
    N = len(u); DX = s48.DX; k = 2 * np.pi * np.fft.fftfreq(N, DX); KX, KY = np.meshgrid(k, k, indexing='ij'); q = np.hypot(KX, KY)
    P = np.exp(6j * np.arctan2(KY, KX)) * (np.abs(q - 1) < 0.3); sm = lambda a: gaussian_filter(a.real, 0.6 * A / DX) + 1j * gaussian_filter(a.imag, 0.6 * A / DX)
    ub = np.real(sfft.ifft2(sfft.fft2(u) * (np.abs(q - 1) < 0.3))); e = gaussian_filter(ub * ub, 0.6 * A / DX); return sm(ub * sfft.ifft2(P * sfft.fft2(ub))) / np.maximum(e, 1e-6), e


def pairs(u, R):
    z, e = field(u.astype(float)); N = len(u); d = int(round(1.25 * A / s48.DX)); m = np.abs(z); xs = np.arange(N) * s48.DX - N * s48.DX / 2; disc = np.hypot(xs[:, None], xs[None]) < R * A
    out = []
    for ax in (0, 1):
        a, b = np.roll(z, d, ax), np.roll(z, -d, ax); ok = disc & (np.abs(a) > 0.7) & (np.abs(b) > 0.7) & (e > 0.2 * np.median(e[disc]))
        out.append(np.abs(np.degrees(np.angle(a * np.conj(b)))[ok]) / 6)
    return np.histogram(np.concatenate(out), BINS)[0]


def job(c):
    v, x, s = c
    if not name(*c).exists():
        e0 = s48.E * G * G; R = x / np.sqrt(e0); N = next(n for n in (256, 512, 768, 1024) if n * s48.DX / 2 > 1.4 * R * A)
        s48.N = s48.s45.N = s48.s47.N = N; s48.s45._G.clear(); s48.s47.ops = s57.ops(v); u = s48.run(e0, G, R, s)[0]; np.save(name(*c), np.concatenate([pairs(u, R), [s48.s45.order(u)[0]]]))
        if s < 6:
            np.save(str(name(*c)).replace('.npy', '_u.npy'), u.astype(np.float16))
    return c


if __name__ == '__main__':
    if sys.argv[1:] == ['run']:
        with ProcessPoolExecutor(2) as ex:
            for c in ex.map(job, [(v, x, s) for v, x in SETS for s in range(NS)]):
                print(c, flush=True)
    else:
        rows = []
        for v, x in SETS:
            R = x / np.sqrt(s48.E * G * G); H = []
            for q in range(6):
                u = np.load(str(name(v, x, q)).replace('.npy', '_u.npy')).astype(np.float32); s48.N = len(u); H.append(pairs(u, R))
            H = np.array(H)[:, 1:]; t = H.sum(0) / H.sum(); each = H[:, 3:].sum(1) / H.sum(1)
            rows.append([v, x, 6, *t.round(3), round(float(t[3:].sum()), 3)]); print(rows[-1], 'above 20 deg in each run', each.round(2))
        with open(DATA / 'misorientation.csv', 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['undamped set (win9: nothing damped)', 'R_sqrt_eps0_over_a', 'n_fields', '5-10', '10-15', '15-20', '20-25', '25-30', 'above 20 deg']); w.writerows(rows)
