"""Box size check for script 60: the same spots in a box about 1.5 times wider (the pattern edge can come close to its periodic image).
Usage: python 67_box_check.py   (data/box_check.csv)"""
from _common import *
import numpy as np, csv, importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import scipy.fft as sfft
sp = importlib.util.spec_from_file_location('s60', Path(__file__).with_name('60_second_e_and_checks.py')); s60 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s60)
CASES = [(1.0, 2.1), (1.0, 2.6), (0.5, 2.6), (0.5, 4.0), (0.35, 4.6)]; DT, dx, A = 0.5, s60.DX0, s60.A_LAT


def job(c):
    g, x = c; f = CACHE / f'box_g{g:g}_x{x:g}.npy'; e0 = 0.2 * g * g; R = x / np.sqrt(e0) * A; half = R * (4 / 3) + 1.5 * A; Ns = (256, 320, 384, 512, 640, 768, 1024, 1536); N0 = next(n for n in Ns if n * dx / 2 > half); N = next(n for n in Ns if n >= 1.45 * N0)
    if not f.exists():
        KX, KY = np.meshgrid(2 * np.pi * np.fft.fftfreq(N, dx), 2 * np.pi * np.fft.rfftfreq(N, dx), indexing='ij'); K2 = KX ** 2 + KY ** 2; L = -(1 - K2) ** 2; z = np.abs(L) > 1e-10
        Ex = np.exp(L * DT).astype(np.float32); Phi = np.where(z, np.expm1(L * DT) / np.where(z, L, 1), DT).astype(np.float32); xs = np.arange(N) * dx - N * dx / 2; r = np.hypot(xs[:, None], xs[None]); eps = np.clip(e0 * (1 - r / R), -0.2 * g * g, None).astype(np.float32); out = []
        kx, ky = np.meshgrid(2 * np.pi * np.fft.fftfreq(N0, dx), 2 * np.pi * np.fft.rfftfreq(N0, dx), indexing='ij'); m = np.abs(np.hypot(kx, ky) - 1) < 0.15; x0 = np.arange(N0) * dx - N0 * dx / 2; r0 = np.hypot(x0[:, None], x0[None])
        for s in range(48):                                                       # the very spot of the smaller box, placed in the wider one
            w = np.pad(np.random.default_rng(9000 + s).standard_normal((256, 256)), (N0 - 256) // 2); iso = sfft.irfft2(sfft.rfft2(w) * m, s=(N0, N0)); iso /= iso.std() * (N0 / 256); u = np.pad(1e-6 * g * np.exp(-r0 ** 2 / 18) * iso, (N - N0) // 2)
            u = np.ascontiguousarray(u.astype(np.float32)); s60.C.sh_run(N, u, Ex, Phi, eps, g, int((44.5 / e0 + 3 * R) / DT)); out.append(s60.order(u, g, dx))
        np.save(f, np.array(out))
    return g, x, N0, N, np.load(f)


if __name__ == '__main__':
    rows = []
    with ProcessPoolExecutor(2) as ex:
        for g, x, N0, N, v in ex.map(job, CASES):
            o = np.load(s60.name((0.2, 'sh', g, 0.0, x, 0.5, dx))); a, b = o[:, 0] > 0.95, v[:, 0] > 0.95; rows.append([0.2, g, x, N0, N, int(a.sum()), int(b.sum()), int((a != b).sum())]); print(rows[-1], flush=True)
    with open(DATA / 'box_check.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['e', 'g2', 'R_sqrt_eps0_over_a', 'N', 'N wider', 'n_single', 'n_single wider box', 'runs whose verdict differs']); w.writerows(rows)
