"""Why off-ring waves weaken the suppression of a foreign grain (paper Sec. IV C, App. A).

(1) Cubic coupling by projection: Gamma(theta) of two waves, from the scaled equations to third order, against the closed form.
(2) Growth rate sigma of one weak critical wave (30 deg off the lattice) on a perfect, relaxed hexagon lattice of the Swift-Hohenberg equation
    (uniform eps = e g2^2), by diagonalising the linearised equation in the lattice harmonics (Bloch form; no box, no time stepping).
    Closed form to third order: sigma/g2^2 = e - (18 - 36 kappa) A^2 with A from e + 2 A - (15 - 128/9 kappa) A^2 = 0, kappa = g2^2.
Usage: python 63_foreign_wave.py    (data/foreign_wave.csv)
"""
from _common import *
import numpy as np, csv

S3 = np.sqrt(3); G1, G2 = np.array([1.0, 0.0]), np.array([-0.5, S3 / 2])


def lattice(M):
    ij = [(i, j) for i in range(-M, M + 1) for j in range(-M, M + 1) if abs(i - j) <= M]          # hexagonal set of harmonics
    return ij, np.array([i * G1 + j * G2 for i, j in ij])


def hexagon(eps, g, M=6, n=32):
    """Fourier coefficients of the up-hexagon on the lattice |G1| = 1 (Newton on the amplitudes, D6 symmetric start)."""
    ij, K = lattice(M); I = np.array(ij) % n; L = eps - (1 - (K ** 2).sum(1)) ** 2
    ring = np.isclose((K ** 2).sum(1), 1); c = np.where(ring, (g + np.sqrt(g * g + 15 * eps)) / 15, 0.0)

    def grid(c):
        F = np.zeros((n, n), complex); F[I[:, 0], I[:, 1]] = c; return np.fft.ifft2(F).real * n * n
    proj = lambda f: (np.fft.fft2(f) / n / n)[I[:, 0], I[:, 1]].real
    for _ in range(60):
        u = grid(c); res = L * c + proj(g * u ** 2 - u ** 3); V = np.fft.fft2(2 * g * u - 3 * u ** 2) / n / n
        J = np.diag(L) + V[(I[:, None, 0] - I[None, :, 0]) % n, (I[:, None, 1] - I[None, :, 1]) % n].real
        d = np.linalg.lstsq(J, -res, rcond=1e-10)[0]; c = c + d
        if np.abs(d).max() < 1e-12:
            break
    return c, grid(c), ij, K, I, V


def sigma(eps, g, deg=30.0, M=6, n=32):
    """growth rate of the eigenmode with the largest weight on the wave exp(i k.x), |k| = 1 at angle deg from G1"""
    c, u, ij, K, I, V = hexagon(eps, g, M, n); q = np.array([np.cos(np.radians(deg)), np.sin(np.radians(deg))])
    H = np.diag(eps - (1 - ((K + q) ** 2).sum(1)) ** 2) + V[(I[:, None, 0] - I[None, :, 0]) % n, (I[:, None, 1] - I[None, :, 1]) % n]
    H = (H + H.conj().T) / 2; w, v = np.linalg.eigh(H); o = ij.index((0, 0)); k = np.argmax(np.abs(v[o]) ** 2); return w[k], np.abs(v[o, k]) ** 2, c[ij.index((1, 0))], w.max()


if __name__ == '__main__':
    n = 96; t = 2 * np.pi * np.arange(n) / n; X, Y = np.meshgrid(t, t, indexing='ij')                # phases of the two waves; (m1, m2) <-> m1 k1 + m2 k2
    m = np.fft.fftfreq(n, 1 / n); M1, M2 = np.meshgrid(m, m, indexing='ij')
    for th in np.radians([20.0, 30.0, 45.0, 75.0, 90.0]):
        k2 = M1 ** 2 + M2 ** 2 + 2 * M1 * M2 * np.cos(th); A, B = 1e-2, 1e-4; U = 2 * A * np.cos(X) + 2 * B * np.cos(Y)
        f = np.fft.fft2(U * U) / n / n; W = np.where(np.isclose(k2, 1), 0, f / np.where(np.isclose(k2, 1), 1, (1 - k2) ** 2)); q = np.fft.ifft2(W * n * n).real
        c3, ck = (np.fft.fft2(-U ** 3) / n / n)[0, 1].real / (A * A * B), (np.fft.fft2(2 * U * q) / n / n)[0, 1].real / (A * A * B); C = np.cos(th) ** 2
        print('theta %.0f: cubic %.4f (-6), kappa part %.4f, closed form %.4f' % (np.degrees(th), c3, ck, 4 * (1 + 2 * (1 + 4 * C) / (1 - 4 * C) ** 2)))
    rows = []
    for e in (0.1, 0.2, 0.4):
        for g in (0.1, 0.2, 0.35, 0.5, 0.7, 0.85, 1.0, 1.2, 1.4):
            s, wt, A1, top = sigma(e * g * g, g); s2 = sigma(e * g * g, g, M=8, n=48)[0]; k = g * g; b = 15 - 128 / 9 * k; A3 = (1 + np.sqrt(1 + b * e)) / b if b > 0 else np.nan
            rows.append([e, g, round(k, 4), round(s / k, 4), round(wt, 3), round(A1 / g, 4), round(e - (18 - 36 * k) * A3 ** 2, 4) if k < 0.3 else '', round((s2 - s) / k, 6)]); print(rows[-1], 'largest of the block %.3f' % (top / k))
        A0 = (1 + np.sqrt(1 + 15 * e)) / 15; print(' kappa -> 0:', round(e - 18 * A0 ** 2, 4))
    with open(DATA / 'foreign_wave.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['e', 'g2', 'kappa', 'sigma_over_g2sq', 'weight_on_the_wave', 'lattice_amplitude_over_g2', 'third_order_form', 'change with more harmonics']); w.writerows(rows)
