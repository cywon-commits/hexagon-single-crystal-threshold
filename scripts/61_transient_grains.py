"""Foreign grains form in every disc and shrink in small ones (notes 5.55): order against time in the Swift-Hohenberg equation.

e = 0.2; order measured as in script 60 (limit 0.15 g2) every 2 / eps0, for the 48 spots of that script; 'dipped' = order below 0.95 at some
time after the pattern has reached 0.5 R (area radius), 'healed' = dipped but above 0.95 at the end.
Usage: python 61_transient_grains.py run | (no argument: table, data/transient_grains.csv)
"""
from _common import *
import numpy as np, sys, csv, importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import scipy.fft as sfft

sp = importlib.util.spec_from_file_location('s60', Path(__file__).with_name('60_second_e_and_checks.py')); s60 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s60)
CASES = [(1.0, 1.3), (1.0, 1.7), (1.0, 2.1), (0.5, 1.7), (0.5, 2.6), (0.5, 3.2), (0.5, 4.0)]; NS, DT = 48, 0.5
name = lambda g, x: CACHE / f'transient_g{g:g}_x{x:g}.npy'


def job(c):
    g, x = c
    if not name(*c).exists():
        e0 = 0.2 * g * g; dx = s60.DX0; R = x / np.sqrt(e0) * s60.A_LAT; N = next(n for n in (256, 320, 384, 512, 640) if n * dx / 2 > R * (1 + 1 / 3) + 1.5 * s60.A_LAT)
        KX, KY = np.meshgrid(2 * np.pi * np.fft.fftfreq(N, dx), 2 * np.pi * np.fft.rfftfreq(N, dx), indexing='ij'); K2 = KX ** 2 + KY ** 2; L = -(1 - K2) ** 2; z = np.abs(L) > 1e-10; q = np.abs(np.sqrt(K2) - 1)
        Ex = np.exp(L * DT).astype(np.float32); Phi = np.where(z, np.expm1(L * DT) / np.where(z, L, 1), DT).astype(np.float32); xs = np.arange(N) * dx - N * dx / 2; r = np.hypot(xs[:, None], xs[None]); eps = np.clip(e0 * (1 - r / R), -0.2 * g * g, None).astype(np.float32)
        n = int(2 / e0 / DT); M = int((44.5 / e0 + 3 * R) / DT) // n; out = np.zeros((NS, M, 2))
        for s in range(NS):
            w = np.pad(np.random.default_rng(9000 + s).standard_normal((256, 256)), (N - 256) // 2); iso = sfft.irfft2(sfft.rfft2(w) * (q < 0.15), s=(N, N)); iso /= iso.std() * (N / 256); u = np.ascontiguousarray((1e-6 * g * np.exp(-r ** 2 / 18) * iso).astype(np.float32))
            for m in range(M):
                s60.C.sh_run(N, u, Ex, Phi, eps, g, n)
                if np.abs(u).max() > 0.1 * g:
                    o = s60.order(u, g, dx); out[s, m] = o[0], o[1] / (x / np.sqrt(e0))
        np.save(name(*c), out)
    return c


if __name__ == '__main__':
    if sys.argv[1:] == ['run']:
        with ProcessPoolExecutor(2) as ex:
            for c in ex.map(job, CASES):
                print(c, flush=True)
    else:
        rows = []
        for g, x in CASES:
            if name(g, x).exists():
                o = np.load(name(g, x)); m = np.where(o[..., 1] > 0.5, np.nan_to_num(o[..., 0], nan=1.0), 1.0); low = m.min(1); end = o[:, -1, 0] > 0.95; rows.append([g, x, NS, int((low < 0.95).sum()), int(((low < 0.95) & end).sum()), int(end.sum()), round(float(np.median(low)), 3)]); print(rows[-1])
        with open(DATA / 'transient_grains.csv', 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['g2', 'R_sqrt_eps0_over_a', 'n_runs', 'dipped', 'healed', 'single_at_end', 'median lowest order']); w.writerows(rows)
