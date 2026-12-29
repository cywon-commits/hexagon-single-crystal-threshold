"""Two lattices of different orientation in the k-free amplitude equations: foreign grains form in every disc and die in small ones (notes 5.55).

Scaled units u = g2 U, X = g2 x, T = g2^2 t.  Six envelopes, waves at 0, 120, 240 deg (lattice, A) and at d + 0, 120, 240 deg (foreign, B):
dA_j/dT = e(r) A_j - (2 k_j.q + g q^2)^2 A_j + 2 conj(A_k A_l) - 3 (2 S - |A_j|^2) A_j,  S = sum of all six |A|^2 (g -> 0: no k left).
Start: Gaussian spot of 1e-6 at the centre, foreign / lattice strength rho.  Disc e(r) = e0 f(r / R), x = R sqrt(eps0) / a.
Measured: area of one of the six foreign arms (B > A) against time, in xi^2, xi = 2 / sqrt(eps0).  Grid 1.5; a coarser grid (2) gives wrong
thresholds.  Single and double precision agree.  ~4 min.
Usage: python 62_two_orientations.py [--rerun]   (data/two_orientations.csv, data/foreign_area_tracks.csv, fig52; needs 60, 61)
"""
from _common import *
import numpy as np, sys, csv, pickle
import scipy.fft as sf
from concurrent.futures import ThreadPoolExecutor

A_LAT = 4 * np.pi / np.sqrt(3)


def track(e0, x, rho, g=0.35, delta=30.0, q=1.5, shape=lambda s: 1 - s, W=3.0):
    """rows (e T, area per arm / xi^2, median r / R of the foreign cells, pattern radius / R)"""
    R = x / np.sqrt(e0) * A_LAT; N = sf.next_fast_len(int(2 * (R * (1 + 1 / (15 * e0)) + 12) / q)); xs = (np.arange(N) - N // 2) * q; r = np.hypot(xs[:, None], xs[None]); E = np.clip(e0 * shape(r / R), -0.2, None).astype(np.float32); dt = 0.15 / max(e0, 0.2)
    kk = 2 * np.pi * np.fft.fftfreq(N, q); QX, QY = np.meshgrid(kk, kk, indexing='ij'); th = np.radians([0, 120, 240, delta, delta + 120, delta + 240]); L = np.stack([-(2 * (np.cos(t) * QX + np.sin(t) * QY) + g * (QX ** 2 + QY ** 2)) ** 2 for t in th])
    Ex = np.exp(L * dt).astype(np.float32); z = np.abs(L) > 1e-9; P = np.where(z, np.expm1(L * dt) / np.where(z, L, 1), dt).astype(np.float32); w = max(W * g, 0.75 * q)
    U = (1e-6 * (W * g / w) ** 2 * np.exp(-r ** 2 / 2 / w ** 2)[None] * np.array([1, 1, 1, rho, rho, rho])[:, None, None]).astype(np.complex64); Uk = sf.fft2(U); out = []
    for t in range(int((44.5 / e0 + 2.2 * R) / dt)):
        I = U.real ** 2 + U.imag ** 2; S = I.sum(0); M = np.empty_like(U)
        for b in (0, 3):
            for j in range(3):
                M[b + j] = (E - 6 * S + 3 * I[b + j]) * U[b + j] + 2 * np.conj(U[b + (j + 1) % 3] * U[b + (j + 2) % 3])
        Uk = Ex * Uk + P * sf.fft2(M); U = sf.ifft2(Uk)
        if t % int(1 / e0 / dt) == 0:
            I = np.abs(U) ** 2; a, b_ = I[:3].sum(0), I[3:].sum(0); ok = (a + b_) > 0.01; m = ok & (b_ > a); out.append((t * dt * e0, m.sum() * q * q / 6 / (4 / e0), np.median(r[m]) / R if m.any() else 0, np.sqrt(ok.sum() * q * q / np.pi) / R))
    return np.array(out)


CASES = [('e = 0.2', 0.2, 0.9, {}), ('e = 0.4', 0.4, 0.9, {}), ('e = 0.1', 0.1, 0.9, {}), ('strength ratio 0.6', 0.2, 0.6, {}), ('angle 16 deg', 0.2, 0.9, dict(delta=16.0)), ('g2 = 0.2', 0.2, 0.9, dict(g=0.2)),
         ('disc 1 - s^2', 0.2, 0.9, dict(shape=lambda s: 1 - s ** 2)), ('disc 1 - s^4', 0.2, 0.9, dict(shape=lambda s: 1 - s ** 4))]
XS = (3.5, 4.5, 5.5, 6.5, 8.0)


def crit(c):
    n_, e, rho, k = c; lo, hi, dead = 1.5, 9.0, None
    for _ in range(6):
        m = np.sqrt(lo * hi); o = track(e, m, rho, **k)
        if o[-1, 1] < 1.0:
            lo, dead = m, o
        else:
            hi = m
    return n_, e, rho, lo, hi, float(dead[:, 1].max())


if __name__ == '__main__':
    f = CACHE / 'two_orientations.pkl'
    if not f.exists() or '--rerun' in sys.argv:
        with ThreadPoolExecutor(2) as ex:
            T, K = list(ex.map(lambda x: track(0.2, x, 0.9), XS)), list(ex.map(crit, CASES))
        pickle.dump((T, K), open(f, 'wb'))
    T, K = pickle.load(open(f, 'rb'))
    with open(DATA / 'two_orientations.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['case', 'e', 'foreign_over_lattice', 'largest x where foreign grains die', 'smallest x where they survive', 'peak area per arm / xi^2 at the former']); w.writerows([[n_, e, r, round(a, 2), round(b, 2), round(p, 1)] for n_, e, r, a, b, p in K])
    with open(DATA / 'foreign_area_tracks.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['R_sqrt_eps0_over_a', 'eps0_t', 'area_per_arm_over_xi2', 'median_r_over_R', 'pattern_radius_over_R']); w.writerows([[x, *np.round(v, 3)] for x, o in zip(XS, T) for v in o])
    for k in K:
        print(k[0], 'threshold %.2f a = %.1f xi' % (np.sqrt(k[3] * k[4]), np.sqrt(k[3] * k[4]) * A_LAT / 2), 'peak area %.1f' % k[5])
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.7)); COL = ('#fdae6b', '#f16913', '#d94801', '#a63603', '#4a1486')
    for x, o, c in zip(XS, T, COL):
        ax[0].plot(o[:, 0], o[:, 1], lw=1.2, color=c)
        tx, ty = {3.5: (27, 3), 4.5: (41, 10), 5.5: (62, 58), 6.5: (57, 130), 8.0: (38, 132)}[x]; ax[0].text(tx, ty, f'{x:g}$a$', fontsize=7, color='#a35a00' if x == 3.5 else c, ha='center')
    ax[0].set_xlim(12, 80); ax[0].set_ylim(0, 180); ax[0].set_xlabel(r'$\varepsilon_0t$'); ax[0].set_ylabel(r'area of a foreign grain / $\xi^2$'); ax[0].set_title('amplitude equations', fontsize=8, loc='left')
    tr = np.genfromtxt(DATA / 'transient_grains.csv', delimiter=',', skip_header=1)
    for g, c, mk in ((0.5, '#2171b5', 'o'), (1.0, '#7f2704', 's')):
        m = tr[:, 0] == g; ax[1].plot(tr[m, 1], tr[m, 3] / 48, '--' + mk, ms=4, lw=1, color=c, mfc='w', label=rf'other grains at some time, $g_2={g:g}$'); ax[1].plot(tr[m, 1], 1 - tr[m, 5] / 48, '-' + mk, ms=4, lw=1, color=c, label=rf'at the end, $g_2={g:g}$')
    ax[1].set_ylim(-0.03, 1.05); ax[1].set_xlabel(r'$R\sqrt{\varepsilon_0}/a$'); ax[1].set_ylabel('fraction of polycrystals'); ax[1].legend(fontsize=6, frameon=False, loc='lower left', bbox_to_anchor=(-0.05, 1.02), ncol=1, labelspacing=0.2)
    e_ = np.array([0.1, 0.2, 0.4]); d = {k[1]: np.sqrt(k[3] * k[4]) for k in K[:3]}; ax[2].plot(e_, [d[e] for e in e_], '-o', ms=4, lw=1, color='#d94801', label='two orientations'); ax[2].plot([0.2, 0.4], [4.59, 3.59], 's', ms=4, color='#2171b5', label=r'full equation, $g_2\to0$'); ax[2].plot([0.2, 0.4], [4.44, 3.73], 'D', ms=4, mfc='w', color='0.4', label=r'ring only, $g_2\to0$')
    ax[2].set_ylim(0, 6); ax[2].set_xlim(0.05, 0.45); ax[2].set_xlabel(r'$\varepsilon_0/g_2^2$'); ax[2].set_ylabel(r'threshold $R\sqrt{\varepsilon_0}/a$'); ax[2].legend(fontsize=6.5, frameon=False, loc='lower left')
    for k, a_ in enumerate(ax):
        a_.xaxis.label.set_size(8); a_.yaxis.label.set_size(8); a_.tick_params(labelsize=7); a_.text(-0.26, 1.06, 'abc'[k], transform=a_.transAxes, fontweight='bold', fontsize=10)
    fig.tight_layout(); fig.savefig(FIG / 'fig52_transient_grains.png', dpi=400); plt.close(fig)
