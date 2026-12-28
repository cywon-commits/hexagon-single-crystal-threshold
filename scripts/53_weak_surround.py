"""Does a weak surround keep a single crystal in the full Swift-Hohenberg equation, harmonics included?  (notes 5.50)

Disc of script 52 with a shelf: eps0 for r sqrt(eps0) / a < 0.9, q eps0 out to R, -0.2 beyond.  eps0 = 0.2, g2 = 1, weak
isotropic spot, no noise, 48 seeds.  Same runs with the non-resonant harmonics damped: script 52 (shelf).  q = 1 is a flat disc.
Usage: python 53_weak_surround.py run | (no argument: table)
"""
from _common import *
import numpy as np, csv, sys, importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

sp = importlib.util.spec_from_file_location('s52', Path(__file__).with_name('52_front_lag.py')); s52 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s52)
E0, X1, N, NS, A_LAT = 0.2, 0.9, 256, 48, s52.A_LAT
XS = (1.4, 1.9, 2.4, 3.0, 3.8); QS = (1.0, 0.5, 0.25, 0.1)
JOBS = [(1.0, X1)] + [(q, x) for x in XS for q in QS if not (q == 1.0 and x > 2.5)]
name = lambda q, x: CACHE / f'weaksur_q{q:g}_x{x:g}.npy'


def field(q, x):
    r = s52.s44.grids(N)['R']; st = lambda y: 1 / (1 + np.exp(np.clip((r - y / np.sqrt(E0) * A_LAT) / 0.5, -50, 50))); return -0.2 + (q * E0 + 0.2) * st(x) + (1 - q) * E0 * st(X1)


def job(c):
    q, x = c
    if not name(*c).exists():
        np.save(name(*c), np.array([s52.s44.order(s52.grow(E0, field(q, x), s, N, T=43.4 / (q * E0) + 3 * x / np.sqrt(E0) * A_LAT, damp=False), s52.s44.grids(N)) for s in range(NS)]))
    return c


if __name__ == '__main__':
    if sys.argv[1:] == ['run']:
        with ProcessPoolExecutor(2) as ex:
            for c in ex.map(job, JOBS):
                print(c, flush=True)
    if not sys.argv[1:]:
        single = lambda a: int((a[:, 0] > 0.95).sum()); rows = []
        print('single crystals of 48; q: strength of the surround; R sqrt(eps0) / a (0.9: no surround)')
        for q in QS:
            full = {x: single(np.load(name(q, x))) for x in (X1,) + XS if name(q, x).exists()}; damp = {x: single(np.load(s52.sname(q, x))) for x in XS if s52.sname(q, x).exists()}
            print(f' q {q}: harmonics present {full}; harmonics damped {damp}'); rows += [['present', q, x, n] for x, n in full.items()] + [['damped', q, x, n] for x, n in damp.items()]
        o = lambda q, x: np.load(name(q, x))[:, 0] > 0.95
        for q in (0.25, 0.1):
            a, b, c = o(q, 1.4), o(q, 3.8), o(1.0, X1); print(f' q {q}, paired: narrow (1.4) against wide (3.8): only narrow {int((a & ~b).sum())}, only wide {int((~a & b).sum())}; no surround against wide: only without {int((c & ~b).sum())}, only wide {int((~c & b).sum())}')
        with open(DATA / 'weak_surround.csv', 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['harmonics', 'surround_strength_q', 'R_sqrt_eps0_over_a', 'n_single of 48']); w.writerows(rows)
