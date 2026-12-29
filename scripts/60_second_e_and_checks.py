"""One-parameter theory at other e = eps0 / g2^2, and checks of time step, grid, mask and order measure  (notes 5.54)

Scripts 45-59 measured the orientation order where the smoothed rms amplitude exceeds 0.15, whatever g2.  The amplitude scales with g2, so at
small g2 only the middle of the disc was judged.  Here the limit is 0.15 g2 (same as before at g2 = 1).  Masks are sharp.
A case: (e, kind, g0, kappa, x, dt, dx) with x = R sqrt(eps0) / a; kind 'sh' = nothing damped, 'ring' = | |k| - 1 | < w only, 'th' = decay outside
the ring times g0^2 / kappa.  48 spots each (script 47).
Usage: python 60_second_e_and_checks.py run A|B|C ... | (no argument: tables, data/second_e.csv, fig51)
"""
from _common import *
import numpy as np, sys, csv, ctypes, glob, os, subprocess
from concurrent.futures import ProcessPoolExecutor
import scipy.fft as sfft
from scipy.ndimage import gaussian_filter

A_LAT, NS, DX0 = 4 * np.pi / np.sqrt(3), 48, np.pi / 4
SO = CACHE / 'sh_etd.so'; SRC = CACHE.parent / 'src' / 'c' / 'sh_etd.c'
import pyfftw


def load(dbl):
    so = SO.with_name('sh_etd_d.so') if dbl else SO
    if not so.exists() or so.stat().st_mtime < SRC.stat().st_mtime:
        subprocess.run(['gcc', '-O3', '-march=native', '-ffast-math', '-shared', '-fPIC', *(['-DDBL'] if dbl else []), str(SRC), '-o', str(so), '-ldl'], check=True)
    L = ctypes.CDLL(str(so)); fp = np.ctypeslib.ndpointer(np.float64 if dbl else np.float32, flags='C')
    L.sh_run.argtypes = [ctypes.c_int, fp, fp, fp, fp, ctypes.c_double if dbl else ctypes.c_float, ctypes.c_long]
    assert L.sh_init(glob.glob(os.path.join(os.path.dirname(pyfftw.__file__), '..', 'pyfftw.libs', 'libfftw3-*' if dbl else 'libfftw3f-*'))[0].encode()) == 0
    return L


C, CD = load(False), load(True)


def cases(e, kind, gk, dt=0.5, dx=DX0):
    return [(e, kind, g, k, x, dt, dx) for (g, k), X in gk.items() for x in X]


_ = 0.0
A = (cases(0.2, 'sh', {(1.0, _): (1.7, 2.1, 2.6)}) + cases(0.2, 'sh', {(1.0, _): (1.7, 2.1, 2.6)}, dt=0.25) + cases(0.2, 'sh', {(1.0, _): (1.7, 2.1, 2.6)}, dt=0.125) + cases(0.2, 'sh', {(1.0, _): (1.7, 2.1, 2.6)}, dx=np.pi / 6)
     + cases(0.2, 'th', {(0.7, 1.0): (1.7, 2.1, 2.6)}) + cases(0.2, 'th', {(0.7, 1.0): (1.7, 2.1, 2.6)}, dt=0.125) + cases(0.2, 'ring', {(1.0, _): (2.6, 3.2, 4.0)}) + cases(0.2, 'ring', {(1.0, _): (2.6, 3.2, 4.0)}, dt=0.125))
B = (cases(0.2, 'sh', {(0.7, _): (2.6, 3.2, 4.0), (0.5, _): (2.6, 3.2, 4.0, 4.6), (1.4, _): (0.9, 1.3, 1.7, 2.1)}) + cases(0.2, 'ring', {(0.7, _): (2.6, 3.2, 4.0), (0.5, _): (2.6, 3.2, 4.0, 4.6)})
     + cases(0.2, 'th', {(1.0, 0.25): (2.6, 3.2, 4.0), (1.0, 0.49): (2.1, 2.6, 3.2, 4.0), (0.7, 0.25): (2.6, 3.2, 4.0), (0.5, 0.49): (2.6, 3.2, 4.0), (0.5, 1.0): (1.7, 2.1, 2.6)})
     + cases(0.2, 'sh', {(0.35, _): (2.6, 3.2, 4.0, 4.6)}) + cases(0.2, 'ring', {(0.35, _): (3.2, 4.0, 4.6)}))
W = {0.1: 0.33, 0.2: 0.33, 0.4: 0.4}
E4 = (cases(0.4, 'sh', {(1.0, _): (1.3, 1.7, 2.1, 2.6), (0.7, _): (2.1, 2.6, 3.2, 4.0), (0.5, _): (2.6, 3.2, 4.0)}) + cases(0.4, 'ring', {(1.0, _): (2.1, 2.6, 3.2, 4.0), (0.7, _): (2.6, 3.2, 4.0), (0.5, _): (2.6, 3.2, 4.0)})
      + cases(0.4, 'th', {(0.7, 1.0): (1.3, 1.7, 2.1, 2.6), (0.5, 1.0): (1.3, 1.7, 2.1, 2.6), (1.0, 0.49): (2.1, 2.6, 3.2, 4.0), (0.5, 0.49): (2.1, 2.6, 3.2, 4.0), (0.7, 0.25): (2.6, 3.2, 4.0)}))
E1 = (cases(0.1, 'sh', {(1.4, _): (1.3, 1.7, 2.1, 2.6, 3.2), (1.0, _): (2.6, 3.2, 4.0, 5.0)}) + cases(0.1, 'th', {(1.4, 1.0): (2.6, 3.2, 4.0, 5.0), (1.0, 1.96): (1.3, 1.7, 2.1, 2.6, 3.2), (1.0, 0.49): (3.2, 4.0, 5.0, 6.0), (1.4, 0.49): (3.2, 4.0, 5.0, 6.0)})
      + cases(0.1, 'ring', {(1.4, _): (3.2, 4.0, 5.0, 6.0), (1.0, _): (3.2, 4.0, 5.0, 6.0)}) + cases(0.1, 'sh', {(0.7, _): (3.2, 4.0, 5.0, 6.0)}))
D = [(0.2, 'sh', 1.0, _, x, 0.5, np.pi / 6, 'same') for x in (1.7, 2.1, 2.6)] + [(e, k, 1.0, _, x, 0.5, DX0, 'new') for e, k, x in ((0.2, 'sh', 1.7), (0.2, 'sh', 2.1), (0.2, 'sh', 2.6), (0.2, 'ring', 3.2), (0.2, 'ring', 4.0))]     # same spots on the finer grid; 48 new spots
F = [(0.2, k, g, _, x, 0.5, DX0, 'dbl') for k, g, xs in (('sh', 1.0, (2.1, 2.6)), ('ring', 1.0, (3.2, 4.0)), ('sh', 0.5, (3.2, 4.0, 4.6)), ('ring', 0.5, (4.0, 4.6)), ('sh', 0.35, (4.0, 4.6))) for x in xs]     # double precision: does rounding noise seed grains?
GROUPS = {'F': F, 'D': D, 'A': A, 'B': B, 'C': E4 + E1}


def name(c):
    e, kind, g, k, x, dt, dx = c[:7]; return CACHE / f"e2_{kind}_e{e:g}_g{g:g}_k{k:g}_x{x:g}_dt{dt:g}_dx{dx:.3f}{'_' + c[7] if len(c) > 7 else ''}.npy"


def order(u, g, dx):
    N = len(u); q = 2 * np.pi * np.fft.fftfreq(N, dx); KX, KY = np.meshgrid(q, q, indexing='ij'); PH = np.exp(6j * np.arctan2(KY, KX)) * (np.hypot(KX, KY) > 0)
    u = u.astype(np.float64); sm = lambda a: gaussian_filter(a, 0.75 * A_LAT / dx, mode='wrap'); z = sm(u * sfft.ifft2(PH * sfft.fft2(u))); rms = np.sqrt(sm(u * u)); out = []
    for lim in (0.15 * g, 0.15):
        ok = rms > lim; out += [float(np.abs((z[ok] / np.abs(z[ok])).mean())), float(np.sqrt(ok.sum() * dx * dx / np.pi) / A_LAT)] if ok.sum() > 50 else [np.nan, 0.0]
    return out


def job(c):
    e, kind, g, k, x, dt, dx = c[:7]; var = c[7] if len(c) > 7 else ''
    if name(c).exists():
        return c
    ft = np.float64 if var == 'dbl' else np.float32
    e0 = e * g * g; R = x / np.sqrt(e0); half = R * A_LAT * (1 + 1 / (15 * e)) + 1.5 * A_LAT; N = next(n for n in (256, 320, 384, 512, 640, 768, 1024) if n * dx / 2 > half)
    KX, KY = np.meshgrid(2 * np.pi * np.fft.fftfreq(N, dx), 2 * np.pi * np.fft.rfftfreq(N, dx), indexing='ij'); K2 = KX ** 2 + KY ** 2; L0 = (1 - K2) ** 2; q = np.abs(np.sqrt(K2) - 1); off = q > W[e]
    L = -(L0 if kind == 'sh' else np.where(off, np.maximum(L0, 300.0), L0) if kind == 'ring' else np.where(off, L0 * g * g / k, L0)); z = np.abs(L) > 1e-10
    Ex = np.exp(L * dt).astype(ft); Phi = np.where(z, np.expm1(L * dt) / np.where(z, L, 1), dt).astype(ft)
    xs = np.arange(N) * dx - N * dx / 2; r = np.hypot(xs[:, None], xs[None]); eps = np.clip(e0 * (1 - r / (R * A_LAT)), -0.2 * g * g, None).astype(ft); steps = int((44.5 / e0 + 3 * R * A_LAT) / dt); out = []
    for s in range(NS):                                                            # the spot of script 47 (white noise 256^2, padded)
        w = np.random.default_rng(9000 + s + (1000 if var == 'new' else 0)).standard_normal((256, 256)); w = np.pad(w, (N - 256) // 2); iso = sfft.irfft2(sfft.rfft2(w) * (q < 0.15), s=(N, N)); iso /= iso.std() * (N / 256)
        if var == 'same':                                                          # spot made on the 256^2 grid (same box, 64 pi), Fourier interpolated
            q0 = 2 * np.pi * np.fft.fftfreq(256, DX0); q1 = 2 * np.pi * np.fft.rfftfreq(256, DX0); m = np.abs(np.hypot(q0[:, None], q1[None]) - 1) < 0.15; F = sfft.rfft2(np.random.default_rng(9000 + s).standard_normal((256, 256))) * m
            G_ = np.zeros((N, N // 2 + 1), complex); ii = np.r_[0:128, N - 128:N]; G_[ii, :129] = F; iso = sfft.irfft2(G_, s=(N, N)); iso /= iso.std()
        u = np.ascontiguousarray((1e-6 * g * np.exp(-r ** 2 / 18) * iso).astype(ft)); (CD if var == 'dbl' else C).sh_run(N, u, Ex, Phi, eps, g, steps); out.append(order(u, g, dx))
    np.save(name(c), np.array(out)); return c


if __name__ == '__main__':
    if sys.argv[1:2] == ['run']:
        with ProcessPoolExecutor(2) as ex:
            for c in ex.map(job, [c for a in sys.argv[2:] for c in GROUPS[a]]):
                v = np.load(name(c)); print(c, int((v[:, 0] > 0.95).sum()), int((v[:, 2] > 0.95).sum()), flush=True)
    else:
        from scipy.optimize import minimize

        def fit(gr):                                                              # logistic in ln x with a ceiling
            x = np.log(np.concatenate([[a] * len(v) for a, v in gr])); y = np.concatenate([v for _, v in gr]).astype(float)
            def f(p):
                P = np.clip(1 / (1 + np.exp(-p[2])) / (1 + np.exp(-np.clip(p[1] * (p[0] - x), -50, 50))), 1e-9, 1 - 1e-9); return -np.sum(y * np.log(P) + (1 - y) * np.log(1 - P)) + 1e-3 * p[1] ** 2 + 0.5 * max(0, p[2] - 3.5) ** 2
            r = min((minimize(f, [h, 6, 3], method='Nelder-Mead', options=dict(maxiter=5000)) for h in (0.3, 0.8, 1.4)), key=lambda r: r.fun); return float(np.exp(r.x[0])), r.fun, 1 / (1 + np.exp(-r.x[2]))
        rows, D = [], {}
        for c in dict.fromkeys(D_ for G_ in GROUPS.values() for D_ in G_):
            if name(c).exists():
                v = np.load(name(c)); rows.append([*c[:5], c[5], round(c[6], 4), c[7] if len(c) > 7 else '', len(v), int((v[:, 0] > 0.95).sum()), int((v[:, 2] > 0.95).sum())])
                if len(c) == 7 and c[5] == 0.5 and c[6] == DX0:
                    D.setdefault(c[:4], []).append((c[4], v[:, 0] > 0.95))
        with open(DATA / 'second_e.csv', 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['e', 'kind', 'g0', 'kappa', 'R_sqrt_eps0_over_a', 'dt', 'dx', 'spots', 'n_runs', 'n_single_crystal', 'same with fixed limit 0.15']); w.writerows(rows)
        rng = np.random.default_rng(0); H = {}
        for k in sorted(D):
            b = [fit([(x, v[i]) for x, v in D[k]])[0] for i in (rng.integers(0, NS, NS) for _ in range(120))]; f = fit(D[k]); H[k] = (f[0], *np.percentile(b, [2.5, 97.5])); print(k, [(x, int(v.sum())) for x, v in sorted(D[k])], 'half %.2f (%.2f-%.2f)' % H[k], 'ceiling %.2f' % f[2])
        for e in (0.1, 0.2, 0.4):
            for kind in ('sh', 'ring'):
                g = np.array(sorted(k[2] for k in D if k[0] == e and k[1] == kind)); h = np.array([H[e, kind, q, _][0] for q in g]); m = g <= 1.01; print(e, kind, 'power of g2 (g2 <= 1): %.2f' % (np.polyfit(np.log(g[m]), np.log(h[m]), 1)[0] if m.sum() > 1 else np.nan), 'linear in g2^2, g2 -> 0:', (np.polyfit(g[m] ** 2, h[m], 1).round(2) if m.sum() > 2 else ''))
        fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.8), sharey=True); COL = {0.5: '#e377c2', 0.7: '#41ab5d', 1.0: '#2171b5', 1.4: '#807dba'}; MK = {0.5: 'P', 0.7: '^', 1.0: 's', 1.4: 'v'}
        for a_, e in zip(ax, (0.1, 0.2, 0.4)):
            for kind, col, mk, ls, t in (('sh', '#7f2704', 'o', '-', 'Swift-Hohenberg'), ('ring', '0.55', 'D', '--', 'ring waves only')):
                g = sorted(k[2] for k in D if k[0] == e and k[1] == kind); q = np.array([H[e, kind, x, _] for x in g]); a_.errorbar(g, q[:, 0], yerr=[np.maximum(q[:, 0] - q[:, 1], 0), np.maximum(q[:, 2] - q[:, 0], 0)], fmt=ls + mk, ms=4, lw=1, color=col, label=t)
            for g0 in COL:
                ks = sorted(k[3] for k in D if k[:3] == (e, 'th', g0)); q = np.array([H[e, 'th', g0, x] for x in ks]).reshape(-1, 3)
                a_.errorbar(np.sqrt(ks) + {0.5: 0.03, 0.7: -0.02, 1.0: 0.02, 1.4: 0.03}[g0], q[:, 0], yerr=[np.maximum(q[:, 0] - q[:, 1], 0), np.maximum(q[:, 2] - q[:, 0], 0)], fmt=MK[g0], ms=4, lw=1, color=COL[g0], label=rf'theory, ring at $g_2={g0:g}$')
            a_.set_title(rf'$\varepsilon_0/g_2^2={e:g}$', fontsize=8, loc='left'); a_.set_xlim(0.25, 1.5); a_.set_ylim(0, 5.6); a_.set_xlabel(r'$g_2=\sqrt{\kappa}$', fontsize=8); a_.tick_params(labelsize=7)
        ax[0].set_ylabel(r'half value of $R\sqrt{\varepsilon_0}/a$', fontsize=8); h, l = [], []
        for a_ in ax:
            for x, y in zip(*a_.get_legend_handles_labels()):
                if y not in l and len(x[0].get_xdata()):
                    h.append(x); l.append(y)
        fig.legend(h, l, fontsize=6.5, frameon=False, ncol=6, loc='lower center', columnspacing=1.0, handletextpad=0.3); fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(FIG / 'fig51_second_e.png', dpi=400); plt.close(fig)
