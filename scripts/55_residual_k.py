"""Is the g2 dependence left after damping the harmonics (script 51, corrected) an artefact of the damping?  (notes 5.51)

At e = eps0 / g2^2 = 0.2, g2 = 0.7 and 1.4, the same 48 spots: damping 300 instead of 30, and undamped windows
| |k| - 1 | < 0.65, 0.4, 0.33 instead of 0.5 (the harmonics sit at 0.73 and 1).
Correction (notes 5.52): with damping 300 the smooth edge (0.03) of the 0.4 and 0.33 windows also damps the ring; these two rows are not used.
Usage: python 55_residual_k.py run | (no argument: table, data/residual_k.csv)
"""
from _common import *
import numpy as np, sys, csv, importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from frt import sh

sp = importlib.util.spec_from_file_location('s51', Path(__file__).with_name('51_harmonics_off.py')); s51 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s51); s48 = s51.s48
VAR = {'D300': (300.0, 0.5), 'wide': (30.0, 0.65), 'narrow': (300.0, 0.4), 'narrower': (300.0, 0.33)}
JOBS = [(v, g, x) for v in VAR for g in (0.7, 1.4) for x in ((2.6, 3.2) if g > 1 else (3.2,))]
name = lambda v, g, x: CACHE / f'residk_{v}_g{g:g}_x{x:g}.npy'


def ops(D, w):
    def f_(dt):
        N, DX = s48.N, s48.DX; KX, KY = sh.wavenumbers(N, DX); K2 = KX ** 2 + KY ** 2; q = np.abs(np.sqrt(K2) - 1); f = 1 / (1 + np.exp(-(q - w) / 0.03))
        L = -((1 - K2) ** 2 * (1 - f) + np.maximum((1 - K2) ** 2, D) * f); xs = np.arange(N) * DX - N * DX / 2; z = np.abs(L) > 1e-10
        return K2, np.exp(L * dt).astype(np.float32), np.where(z, np.expm1(L * dt) / np.where(z, L, 1), dt).astype(np.float32), np.hypot(xs[:, None], xs[None]).astype(np.float32)
    return f_


def job(c):
    v, g, x = c
    if not name(*c).exists():
        s48.s47.ops = ops(*VAR[v]); e0 = s48.E * g * g; R = x / np.sqrt(e0); s48.box(R, e0, g); np.save(name(*c), np.array([s48.s45.order(s48.run(e0, g, R, s)[0]) for s in range(48)]))
    return c


if __name__ == '__main__':
    if sys.argv[1:] == ['run']:
        with ProcessPoolExecutor(2) as ex:
            for c in ex.map(job, JOBS):
                print(c, flush=True)
    else:
        n = lambda f: int((np.load(f)[:, 0] > 0.95).sum()); rows = [[g, x, n(s51.name(g, x)), *[n(name(v, g, x)) for v in VAR]] for _, g, x in JOBS[:len(JOBS) // 2]]
        print('g2, R sqrt(eps0) / a, single of 48 at (damping, window) (30, 0.5),', list(VAR.values())); [print(r) for r in rows]
        with open(DATA / 'residual_k.csv', 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['g2', 'R_sqrt_eps0_over_a', 'n_single of 48, damping 30, window 0.5', *[f'damping {D:g}, window {q:g}' for D, q in VAR.values()]]); w.writerows(rows)
