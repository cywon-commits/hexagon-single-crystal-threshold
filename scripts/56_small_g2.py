"""Does R_half sqrt(eps0) stop at a k-free value when g2 -> 0 at constant e = eps0 / g2^2?  (notes 5.51)

Swift-Hohenberg as it is (nothing damped), e = 0.2, g2 = 0.5 (512^2) and 0.35 (768^2), 48 spots; continues the scan of script 48 (g2 = 0.7-1.4).
A law R ~ k / eps0 predicts a half value of about 4.8 a, the correction 1 - 0.2 g2^2 of note 5.48 about 3.6 a.
CORRECTION (notes 5.54): the order was measured where the rms amplitude exceeds 0.15 whatever g2; at g2 = 0.35 this is only the middle of
the disc.  With the limit 0.15 g2 (script 60) 16 of 48 are single at 4.6 a, not 45, and the half value is 4.4 a.  Use script 60.
Usage: python 56_small_g2.py run | (no argument: table, data/small_g2.csv)
"""
from _common import *
import numpy as np, sys, csv, importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

sp = importlib.util.spec_from_file_location('s48', Path(__file__).with_name('48_threshold_law.py')); s48 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s48)
XS, BOX, NS = {0.5: (4.0, 3.2, 4.4), 0.35: (4.0, 4.6)}, {0.5: 512, 0.35: 768}, 48
name = lambda g, x, s: CACHE / f'smallg2_g{g:g}_x{x:g}_s{s}.npy'


def job(c):
    g, x, s = c; e0 = s48.E * g * g
    if not name(*c).exists():
        s48.N = s48.s45.N = s48.s47.N = BOX[g]; np.save(name(*c), np.array(s48.s45.order(s48.run(e0, g, x / np.sqrt(e0), s)[0])))
    return c


if __name__ == '__main__':
    if sys.argv[1:] == ['run']:
        with ProcessPoolExecutor(2) as ex:
            for c in ex.map(job, [(g, x, s) for g in XS for x in XS[g] for s in range(NS)]):
                print(c, flush=True)
    else:
        rows = []
        for g, x in [(g, x) for g in XS for x in sorted(XS[g])]:
            v = [np.load(name(g, x, s))[0] > 0.95 for s in range(NS) if name(g, x, s).exists()]; rows.append([g, round(s48.E * g * g, 4), x, len(v), int(sum(v))]); print(rows[-1])
        with open(DATA / 'small_g2.csv', 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['g2', 'eps0', 'R_sqrt_eps0_over_a', 'n_runs', 'n_single_crystal']); w.writerows(rows)
