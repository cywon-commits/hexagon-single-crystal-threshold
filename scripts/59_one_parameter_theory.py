"""Rotation-invariant amplitude equation with the off-ring waves kept as one parameter kappa = g2^2 / k^4  (notes 5.53)

Write u = g2 (U + kappa W) with U the ring waves and W the waves with | |k| - 1 | > w, t = T / g2^2.  The ring part is the k-free
amplitude equation; W appears only multiplied by kappa, except in its own decay (1 - k^2)^2 W.  So the Swift-Hohenberg equation at g2 has to
have the same verdicts, in R sqrt(eps0), as the equation at a base value g0 with the off-ring decay multiplied by g0^2 / kappa, at the
same e = eps0 / g2^2.  No parameter is fitted, but the ring part keeps a weak dependence on g0 of its own
(script 57, sharp ring).  Tested at e = 0.2 with the 48 spots of script 48.  The smooth edge of the ring (0.03) is harmless only while
g0^2 / kappa is a few; runs at kappa = 0.01-0.12 were discarded for that reason.
Usage: python 59_one_parameter_theory.py run | (no argument: table, data/one_parameter_theory.csv, fig50; needs 48, 56, 57)
"""
from _common import *
import numpy as np, sys, csv, importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from frt import sh

sp = importlib.util.spec_from_file_location('s48', Path(__file__).with_name('48_threshold_law.py')); s48 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s48)
NS = 48
SETS = {(1.0, 0.33): {0.25: (3.2, 4.0, 4.4), 0.49: (2.1, 2.6, 3.2, 4.0), 0.7225: (1.7, 2.1, 2.6, 3.2), 1.96: (0.9, 1.3, 1.7, 2.1)},
        (0.7, 0.33): {0.25: (3.2, 4.0, 4.4), 1.0: (1.3, 1.7, 2.1, 2.6, 3.2)}, (1.4, 0.4): {1.0: (1.3, 1.7, 2.1, 2.6)}}
name = lambda g, w, k, x, s: CACHE / f'onepar_g{g:g}_w{w:g}_k{k:g}_x{x:g}_s{s}.npy'


def ops(g, w, kap):
    def f_(dt):
        N, DX = s48.N, s48.DX; KX, KY = sh.wavenumbers(N, DX); K2 = KX ** 2 + KY ** 2; q = np.abs(np.sqrt(K2) - 1); f = 1 / (1 + np.exp(-(q - w) / 0.03))
        L = -(1 - K2) ** 2 * (1 - f + f * g * g / kap); xs = np.arange(N) * DX - N * DX / 2; z = np.abs(L) > 1e-10
        return K2, np.exp(L * dt).astype(np.float32), np.where(z, np.expm1(L * dt) / np.where(z, L, 1), dt).astype(np.float32), np.hypot(xs[:, None], xs[None]).astype(np.float32)
    return f_


def job(c):
    g, w, k, x, s = c
    if not name(*c).exists():
        e0 = s48.E * g * g; R = x / np.sqrt(e0); N = next(n for n in (256, 512, 768, 1024) if n * s48.DX / 2 > 1.4 * R * s48.A_LAT)
        s48.N = s48.s45.N = s48.s47.N = N; s48.s45._G.clear(); s48.s47.ops = ops(g, w, k); np.save(name(*c), np.array(s48.s45.order(s48.run(e0, g, R, s)[0])))
    return c


JOBS = [(g, w, k, x, s) for (g, w), d in SETS.items() for k, xs in d.items() for x in xs for s in range(NS)]
if __name__ == '__main__':
    if sys.argv[1:] == ['run']:
        with ProcessPoolExecutor(2) as ex:
            for c in ex.map(job, JOBS):
                print(c, flush=True)
    else:
        rows = []
        for (g, w), d in SETS.items():
            for k in sorted(d):
                n = [(x, [np.load(name(g, w, k, x, s))[0] > 0.95 for s in range(NS) if name(g, w, k, x, s).exists()]) for x in d[k]]
                rows += [[g, w, k, x, len(v), int(sum(v))] for x, v in n if v]; print(f'base g2={g:g} w={w:g} kappa={k:g} (g2={np.sqrt(k):.2f}):', '  '.join(f'{x:g}: {int(sum(v))}/{len(v)}' for x, v in n if v))
        with open(DATA / 'one_parameter_theory.csv', 'w', newline='') as fh:
            w_ = csv.writer(fh); w_.writerow(['base_g2', 'w', 'kappa', 'R_sqrt_eps0_over_a', 'n_runs', 'n_single_crystal']); w_.writerows(rows)
        L = lambda f: np.load(CACHE / f)[:, 0] > 0.95; from scipy.optimize import minimize

        def fit(gr):
            x = np.log(np.concatenate([[a] * len(v) for a, v in gr])); y = np.concatenate([v for _, v in gr]).astype(float)
            def f(p):
                P = np.clip(1 / (1 + np.exp(-p[2])) / (1 + np.exp(-np.clip(p[1] * (p[0] - x), -50, 50))), 1e-9, 1 - 1e-9); return -np.sum(y * np.log(P) + (1 - y) * np.log(1 - P)) + 1e-3 * p[1] ** 2 + 0.5 * max(0, p[2] - 3.5) ** 2
            return float(np.exp(min((minimize(f, [h, 6, 3], method='Nelder-Mead', options=dict(maxiter=5000)) for h in (0.3, 0.8, 1.4)), key=lambda r: r.fun).x[0]))
        rng = np.random.default_rng(0); ld1 = lambda f: np.array([np.load(CACHE / f.format(s=s))[0] > 0.95 for s in range(NS)])
        D = {('SH', g): [(x, L(f'law_const_{0.2 * g * g:g}_{g:g}_{x / np.sqrt(0.2 * g * g):g}.npy')) for x in s48.XS] for g in s48.G2C}
        D['SH', 0.5] = [(x, ld1(f'smallg2_g0.5_x{x:g}_s{{s}}.npy')) for x in (3.2, 4.0, 4.4)]
        for g in (0.5, 0.7, 1.0):
            D['ring', g] = [(x, ld1(f'offsharp_win0.33_g{g:g}_x{x:g}_s{{s}}.npy')) for x in ((3.2, 4.0, 4.6) if g == 0.5 else (2.6, 3.2, 4.0, 5.0))]
        for (g, w), d in SETS.items():
            for k in d:
                D[f'base{g:g}', round(float(np.sqrt(k)), 3)] = [(x, ld1(f'onepar_g{g:g}_w{w:g}_k{k:g}_x{x:g}_s{{s}}.npy')) for x in d[k]]
        H = {}
        for k in D:
            b = [fit([(x, v[i]) for x, v in D[k]]) for i in (rng.integers(0, NS, NS) for _ in range(120))]; H[k] = (fit(D[k]), *np.percentile(b, [2.5, 97.5])); print(k, 'half %.2f (%.2f-%.2f)' % H[k])
        fig, a_ = plt.subplots(figsize=(3.6, 2.9))
        for lab, col, mk, ls, t, dx in (('SH', '#7f2704', 'o', '-', 'Swift-Hohenberg', 0), ('ring', '0.55', 'D', '--', 'ring waves only', 0), ('base1', '#2171b5', 's', '', r'theory, ring at $g_2=1$', 0.012), ('base0.7', '#41ab5d', '^', '', r'theory, ring at $g_2=0.7$', -0.012), ('base1.4', '#807dba', 'v', '', r'theory, ring at $g_2=1.4$', 0.024)):
            G_ = sorted(g for l, g in H if l == lab); q = np.array([H[lab, g] for g in G_]); a_.errorbar(np.array(G_) + dx, q[:, 0], yerr=[np.maximum(q[:, 0] - q[:, 1], 0), np.maximum(q[:, 2] - q[:, 0], 0)], fmt=ls + mk if ls else mk, ms=4, lw=1, color=col, label=t)
        a_.set_ylim(0, 5); a_.set_xlim(0.4, 1.5); a_.set_xlabel(r'$g_2=\sqrt{\kappa}$  ($\varepsilon_0/g_2^2=0.2$)', fontsize=8); a_.set_ylabel(r'half value of $R\sqrt{\varepsilon_0}/a$', fontsize=8); a_.tick_params(labelsize=7); a_.legend(fontsize=6.5, frameon=False, loc='lower left')
        fig.tight_layout(); fig.savefig(FIG / 'fig50_one_parameter_theory.png', dpi=400); plt.close(fig)
