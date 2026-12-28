"""How the harmonic correction of the threshold radius depends on eps0 (notes 5.51): cone eps0 (1 - r / R), g2 = 1.

The same 48 spots with and without damping of the non-resonant harmonics.  256^2 box, 512^2 for eps0 = 0.1.
Usage: python 54_harmonic_correction.py run | (no argument: table and figure)
"""
from _common import *
import numpy as np, csv, sys, importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

sp = importlib.util.spec_from_file_location('s52', Path(__file__).with_name('52_front_lag.py')); s52 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s52)
NS, A_LAT = 48, s52.A_LAT
GRID = {0.4: (0.9, 1.3, 1.7, 2.1, 2.6, 3.2, 4.0), 0.3: (0.9, 1.3, 1.7, 2.1, 2.6, 3.2, 4.0), 0.2: (1.3, 1.7, 2.1, 2.6, 3.2, 4.0), 0.1: (2.1, 2.6, 3.2, 4.0, 5.0)}
JOBS = [(e0, x, d) for e0 in GRID for x in GRID[e0] for d in (False, True)]
name = lambda e0, x, d: CACHE / f'harmcorr_e{e0:g}_x{x:g}_{"damped" if d else "full"}.npy'


def job(c):
    e0, x, d = c
    if not name(*c).exists():
        N = 512 if e0 < 0.15 else 256; R = x / np.sqrt(e0)
        np.save(name(*c), np.array([s52.s44.order(s52.grow(e0, s52.eps_field(e0, 1, x, N), s, N, T=43.4 / e0 + 3 * R * A_LAT, damp=d), s52.s44.grids(N)) for s in range(NS)]))
    return c


if __name__ == '__main__':
    if sys.argv[1:] == ['run']:
        with ProcessPoolExecutor(2) as ex:
            for c in ex.map(job, JOBS):
                print(c, flush=True)
    if not sys.argv[1:]:
        from scipy.optimize import minimize
        O = {(e0, d): np.array([np.load(name(e0, x, d))[:, 0] for x in GRID[e0]]) for e0 in GRID for d in (False, True)}

        def half(x, V):
            """Logistic in ln x under a free ceiling; V[i, seed] in {0, 1}.  Returns (x at half of the ceiling, ceiling)."""
            x = np.log(np.asarray(x)); y = V.mean(1)
            def f(v):
                P = np.clip(1 / (1 + np.exp(-v[2])) / (1 + np.exp(-np.clip(v[1] * (v[0] - x), -50, 50))), 1e-9, 1 - 1e-9); return -np.sum(y * np.log(P) + (1 - y) * np.log(1 - P)) + 1e-4 * v[1] ** 2
            r = min((minimize(f, [v0, 5, 2], method='Nelder-Mead', options=dict(maxiter=4000)) for v0 in (0.5, 1.0, 1.4)), key=lambda r: r.fun); return float(np.exp(r.x[0])), float(1 / (1 + np.exp(-r.x[2])))
        rng = np.random.default_rng(0); rows = []; S = {}
        print('cone, g2 = 1; single crystals of 48, half value of R sqrt(eps0) / a (95 % over seeds), ceiling')
        for e0 in sorted(GRID):
            idx = [rng.integers(0, NS, NS) for _ in range(200)]; B = {}
            for d in (True, False):
                V = (O[e0, d] > 0.95).astype(float); h, c = half(GRID[e0], V); B[d] = np.array([half(GRID[e0], V[:, i])[0] for i in idx]); lo, hi = np.percentile(B[d], [2.5, 97.5]); S[e0, d] = (h, lo, hi, c)
                print(f' eps0 {e0} {"damped " if d else "present"}:', dict(zip(GRID[e0], V.sum(1).astype(int).tolist())), f'half {h:.2f} ({lo:.2f}-{hi:.2f}), ceiling {c:.2f}'); rows += [[e0, 'damped' if d else 'present', x, int(n)] for x, n in zip(GRID[e0], V.sum(1))]
            q = np.percentile(B[False] / B[True], [2.5, 97.5]); S[e0, 'ratio'] = (S[e0, False][0] / S[e0, True][0], *q); print(f'   ratio present / damped = {S[e0, "ratio"][0]:.2f} ({q[0]:.2f}-{q[1]:.2f}); formula 1 - 0.2 g2^2 = 0.80')
        with open(DATA / 'harmonic_correction.csv', 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['eps0', 'harmonics', 'R_sqrt_eps0_over_a', 'n_single of 48']); w.writerows(rows)
        E = np.array(sorted(GRID)); lx = np.log(E); print('exponent of R sqrt(eps0) in eps0: damped %.2f, present %.2f; so R ~ eps0^ %.2f and %.2f' % (*[np.polyfit(lx, np.log([S[e, d][0] for e in E]), 1)[0] for d in (True, False)], *[np.polyfit(lx, np.log([S[e, d][0] for e in E]), 1)[0] - 0.5 for d in (True, False)]))

        fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.6)); fr = lambda f: (np.load(f)[:, 0] > 0.95).mean(); cq = {1.0: '#c0392b', 0.5: '#E08A1E', 0.25: '#2171b5', 0.1: '#08306b'}; mk = {1.0: 'D', 0.5: 'v', 0.25: 'o', 0.1: 's'}
        sp = importlib.util.spec_from_file_location('s53', Path(__file__).with_name('53_weak_surround.py')); s53 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s53)
        for q in s53.QS:
            X = [x for x in s53.XS if s53.name(q, x).exists()]; ax[0].plot([s53.X1] + X, [fr(s53.name(1.0, s53.X1))] + [fr(s53.name(q, x)) for x in X], '-', marker=mk[q], ms=3.5, lw=1, color=cq[q], label=rf'${q:g}\,\varepsilon_0$')
        ax[0].set_xlabel(r'outer radius of the surround $R\sqrt{\varepsilon_0}/a$'); ax[0].legend(fontsize=6.5, frameon=False, loc='upper center', bbox_to_anchor=(0.5, 1.24), ncol=4, columnspacing=0.7, handlelength=1.2, handletextpad=0.4)
        ce = dict(zip(sorted(GRID), ('#9ecae1', '#4292c6', '#2171b5', '#08306b')))
        for e0 in sorted(GRID):
            ax[1].plot(GRID[e0], (O[e0, False] > 0.95).mean(1), '-o', ms=3, lw=1, color=ce[e0], label=rf'${e0:g}$'); ax[1].plot(GRID[e0], (O[e0, True] > 0.95).mean(1), '--o', ms=3, lw=0.8, color=ce[e0], mfc='none')
        ax[1].set_xlabel(r'cone radius $R\sqrt{\varepsilon_0}/a$'); ax[1].set_xscale('log'); ax[1].set_xticks([1, 2, 3, 5]); ax[1].set_xticklabels(['1', '2', '3', '5']); ax[1].minorticks_off(); ax[1].legend(fontsize=6.5, frameon=False, loc='upper center', bbox_to_anchor=(0.5, 1.24), ncol=4, columnspacing=0.7, handlelength=1.2, handletextpad=0.4)
        r = np.array([S[e, 'ratio'] for e in E]); ax[2].errorbar(E, r[:, 0], yerr=[r[:, 0] - r[:, 1], r[:, 2] - r[:, 0]], fmt='o', ms=4, lw=1, color='#2171b5'); ax[2].axhline(0.8, color='0.5', lw=0.8, ls='--'); ax[2].set_ylim(0, 1.2); ax[2].set_xticks(E); ax[2].set_xlabel(r'$\varepsilon_0$'); ax[2].set_ylabel('radius, present / damped')
        for k, a_ in enumerate(ax):
            if k < 2:
                a_.set_ylim(-0.03, 1.03); a_.set_ylabel('single-crystal fraction')
            a_.xaxis.label.set_size(8); a_.yaxis.label.set_size(8); a_.tick_params(labelsize=7); a_.text(-0.26, 1.05, 'abc'[k], transform=a_.transAxes, fontweight='bold', fontsize=10)
        fig.tight_layout(); fig.savefig(FIG / 'fig47_surround_and_correction.png', dpi=400); plt.close(fig)
