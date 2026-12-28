"""Does a threshold remain when the waves off the critical ring are removed, and which of them make the polycrystal?  (notes 5.52)

e = eps0 / g2^2 = 0.2, spots of script 48.  'big': only | |k| - 1 | < w left undamped (damping 300), larger discs.
'mask': damping 300 on one set only: side = 0.35 < | |k| - 1 | < 0.65 (the harmonics of a lattice at 0, sqrt 3, 2 stay),
harm = | |k| - 1 | > 0.65 (the side waves stay); bandA-B = A < | |k| - 1 | < B; up, down = the outer, inner half of band0.35-0.5.
Two grains misoriented by d <= 30 deg mix into |k| = 2 cos(60 deg -+ d / 2), i.e. at most 0.41 above and 0.48 below the ring.
Usage: python 57_offring_waves.py run | (no argument: table, data/offring_waves.csv, fig49; needs 48, 51, 55)
"""
from _common import *
import numpy as np, sys, csv, importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from frt import sh

sp = importlib.util.spec_from_file_location('s48', Path(__file__).with_name('48_threshold_law.py')); s48 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s48)
D = 300.0
BIG = [('win0.33', 1.0, x) for x in (3.2, 4.5, 6.0, 8.0)] + [('win0.33', 0.7, x) for x in (4.5, 6.0, 8.0)] + [('win0.4', 1.0, x) for x in (3.2, 4.5, 6.0)] + [('win0.4', 0.7, x) for x in (4.5, 6.0)] + [('win0.33', 1.0, x) for x in (10.0, 12.0)] + [('win0.33', 0.7, 10.0), ('win0.27', 0.7, 8.0), ('win0.33', 0.5, 8.0), ('win0.27', 0.7, 10.0), ('win0.33', 0.7, 12.0)]
MASK = [(m, g, x) for g in (1.0, 1.4) for x in (2.6, 3.2) for m in ('side', 'harm')] + [(m, 1.0, x) for x in (2.6, 3.2) for m in ('band0.35-0.5', 'band0.5-0.65', 'up', 'down')]
name = lambda v, g, x, s: CACHE / f'offring_{v}_g{g:g}_x{x:g}_s{s}.npy'
step = lambda q, w: 1 / (1 + np.exp(-(q - w) / 0.03))


def ops(v):
    def f_(dt):
        N, DX = s48.N, s48.DX; KX, KY = sh.wavenumbers(N, DX); K2 = KX ** 2 + KY ** 2; q = np.abs(np.sqrt(K2) - 1)
        f = step(q, float(v[3:])) if v[:3] == 'win' else step(q, 0.65) if v == 'harm' else step(q, float(v[4:].split('-')[0])) * (1 - step(q, float(v.split('-')[1]))) if v[:4] == 'band' else step(q, 0.35) * (1 - step(q, 0.5)) * ((K2 > 1) if v == 'up' else (K2 < 1)) if v in ('up', 'down') else step(q, 0.35) * (1 - step(q, 0.65))
        L0 = (1 - K2) ** 2; L = -(L0 * (1 - f) + np.maximum(L0, D) * f); xs = np.arange(N) * DX - N * DX / 2; z = np.abs(L) > 1e-10
        return K2, np.exp(L * dt).astype(np.float32), np.where(z, np.expm1(L * dt) / np.where(z, L, 1), dt).astype(np.float32), np.hypot(xs[:, None], xs[None]).astype(np.float32)
    return f_


def nseed(v):
    return 24 if v[:3] == 'win' else 48


def job(c):
    v, g, x, s = c
    if not name(*c).exists():
        e0 = s48.E * g * g; R = x / np.sqrt(e0); r = 1.4 * R * s48.A_LAT; N = next(n for n in (256, 512, 768, 1024) if n * s48.DX / 2 > r)
        s48.N = s48.s45.N = s48.s47.N = N; s48.s45._G.clear(); s48.s47.ops = ops(v); u = s48.run(e0, g, R, s)[0]; np.save(name(*c), np.array(s48.s45.order(u)))
        if s < 2:
            np.save(str(name(*c)).replace('.npy', '_u.npy'), u.astype(np.float16))
    return c


if __name__ == '__main__':
    if sys.argv[1:] == ['run']:
        J = [(*c, s) for c in MASK + BIG for s in range(nseed(c[0]))]
        with ProcessPoolExecutor(2) as ex:
            for c in ex.map(job, J):
                print(c, flush=True)
    else:
        rows = []
        for v, g, x in MASK + BIG:
            o = np.array([np.load(name(v, g, x, s)) for s in range(nseed(v)) if name(v, g, x, s).exists()])
            if len(o):
                rows.append([v, g, x, len(o), int((o[:, 0] > 0.95).sum()), round(float(np.median(o[:, 0])), 3)]); print(rows[-1])
        with open(DATA / 'offring_waves.csv', 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['undamped ring or damped set', 'g2', 'R_sqrt_eps0_over_a', 'n_runs', 'n_single_crystal', 'median_order']); w.writerows(rows)

        from scipy.optimize import minimize
        L = lambda f: np.load(CACHE / f)[:, 0] > 0.95; V = {}
        for v, g, x in MASK + BIG:
            V.setdefault((v, g), []).append((x, np.array([np.load(name(v, g, x, s))[0] > 0.95 for s in range(nseed(v))])))
        V['win0.33', 0.7].append((3.2, L('residk_narrower_g0.7_x3.2.npy'))); V['win0.4', 0.7].append((3.2, L('residk_narrow_g0.7_x3.2.npy')))
        for g in (0.7, 1.0):
            V['SH', g] = [(x, L(f'law_const_{0.2 * g * g:g}_{g:g}_{x / np.sqrt(0.2 * g * g):g}.npy')) for x in s48.XS]; V['win0.5', g] = [(x, L(f'harmoff_g{g:g}_x{x:g}.npy')) for x in (1.3, 1.7, 2.1, 2.6, 3.2, 4.0)]

        def fit(gr):                                                              # logistic in ln x with a ceiling, weak priors (steepness, ceiling)
            x = np.log(np.concatenate([[a] * len(v) for a, v in gr])); y = np.concatenate([v for _, v in gr]).astype(float)
            def f(p):
                P = np.clip(1 / (1 + np.exp(-p[2])) / (1 + np.exp(-np.clip(p[1] * (p[0] - x), -50, 50))), 1e-9, 1 - 1e-9); return -np.sum(y * np.log(P) + (1 - y) * np.log(1 - P)) + 1e-3 * p[1] ** 2 + 0.5 * max(0, p[2] - 3.5) ** 2
            r = min((minimize(f, [h, 6, 3], method='Nelder-Mead', options=dict(maxiter=5000)) for h in (0.8, 1.4, 2.1)), key=lambda r: r.fun); return float(np.exp(r.x[0])), r.fun
        rng = np.random.default_rng(0); H = {}
        for k in [(w_, g) for w_ in ('SH', 'win0.5', 'win0.4', 'win0.33') for g in (0.7, 1.0)]:
            b = [fit([(x, v[rng.integers(0, len(v), len(v))]) for x, v in V[k]])[0] for _ in range(150)]; H[k] = (fit(V[k])[0], *np.percentile(b, [2.5, 97.5])); print(k, 'half %.2f (%.2f-%.2f)' % H[k])
        for w_ in ('SH', 'win0.5', 'win0.4', 'win0.33'):
            print(w_, 'g2 = 0.7 and 1: one curve %.1f, separate %.1f' % (fit(V[w_, 0.7] + V[w_, 1.0])[1], fit(V[w_, 0.7])[1] + fit(V[w_, 1.0])[1]))
        fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.7), gridspec_kw=dict(width_ratios=(1.25, 1, 0.9)))
        for w_, col, lab in (('SH', '0.55', 'none'), ('win0.4', '#2171b5', '0.4'), ('win0.33', '#7f2704', '0.33')):
            for g, mk, ls in ((0.5, '^', ':'), (0.7, 's', '--'), (1.0, 'o', '-')):
                if (w_, g) in V:
                    q = sorted(V[w_, g], key=lambda t: t[0]); ax[0].plot([a for a, _ in q], [v.mean() for _, v in q], ls, marker=mk, ms=4, lw=1, color=col, mfc=col if g == 1 else 'w')
        for x, y, t, c in ((1.25, 0.3, 'nothing\ndamped', '0.4'), (4.2, 0.72, '$w=0.4$', '#2171b5'), (6.6, 0.97, '$w=0.33$', '#7f2704')):
            ax[0].text(x, y, t, fontsize=7, color=c)
        for g, mk in ((0.5, '^'), (0.7, 's'), (1.0, 'o')):
            ax[0].plot([], [], 'k', ls='', marker=mk, ms=4, mfc='k' if g == 1 else 'w', label=rf'$g_2={g:g}$')
        ax[0].set_xscale('log'); ax[0].set_xticks([1, 2, 4, 8, 12]); ax[0].set_xticklabels(['1', '2', '4', '8', '12']); ax[0].minorticks_off(); ax[0].set_ylim(-0.03, 1.05); ax[0].set_xlabel(r'$R\sqrt{\varepsilon_0}/a$'); ax[0].set_ylabel('single-crystal fraction'); ax[0].legend(fontsize=6.5, frameon=False, loc='upper center', bbox_to_anchor=(0.5, 1.2), ncol=3, handletextpad=0.1, columnspacing=0.8)
        B = [('nothing', None), ('> 0.65', 'harm'), ('0.5-0.65', 'band0.5-0.65'), ('0.35-0.5', 'band0.35-0.5'), ('0.35-0.65', 'side')]
        for i, (lab, v) in enumerate(B):
            for x, col, mk in ((2.6, '#fdae6b', 'o'), (3.2, '#7f2704', 's')):
                f = dict(V['SH' if v is None else v, 1.0])[x].mean(); ax[1].plot([0, f], [i + (0.14 if x > 3 else -0.14)] * 2, lw=1, color=col); ax[1].plot(f, i + (0.14 if x > 3 else -0.14), mk, ms=4.5, color=col, label=rf'$R\sqrt{{\varepsilon_0}}={x:g}\,a$' if i == 0 else None)
        ax[1].set_yticks(range(len(B))); ax[1].set_yticklabels([b[0] for b in B]); ax[1].invert_yaxis(); ax[1].set_xlim(0, 1.05); ax[1].set_xlabel('single-crystal fraction'); ax[1].set_ylabel(r'damped set of $||\mathbf{k}|-1|$'); ax[1].legend(fontsize=6.5, frameon=False, loc='upper center', bbox_to_anchor=(0.45, 1.2), ncol=2, handletextpad=0.1, columnspacing=0.8)
        for g, mk, col in ((0.7, 's', '#fd8d3c'), (1.0, 'o', '#7f2704')):
            q = np.array([H['win' + w_, g] for w_ in ('0.33', '0.4', '0.5')]); ax[2].errorbar([0.33, 0.4, 0.5], q[:, 0], yerr=[q[:, 0] - q[:, 1], q[:, 2] - q[:, 0]], fmt='-' + mk, ms=4, lw=1, color=col, label=rf'$g_2={g:g}$')
        ax[2].plot(0.27, 10, 's', ms=4, color='#fd8d3c', mfc='w'); ax[2].annotate('', xy=(0.27, 11.8), xytext=(0.27, 10.2), arrowprops=dict(arrowstyle='->', color='#fd8d3c', lw=1))
        ax[2].set_ylim(0, 12.5); ax[2].set_xlim(0.24, 0.53); ax[2].set_xlabel('half width $w$ of the ring kept'); ax[2].set_ylabel(r'half value of $R\sqrt{\varepsilon_0}/a$'); ax[2].legend(fontsize=6.5, frameon=False, loc='upper right')
        for k, a_ in enumerate(ax):
            a_.xaxis.label.set_size(8); a_.yaxis.label.set_size(8); a_.tick_params(labelsize=7); a_.text(-0.24 if k != 1 else -0.42, 1.08, 'abc'[k], transform=a_.transAxes, fontweight='bold', fontsize=10)
        fig.tight_layout(); fig.savefig(FIG / 'fig49_offring_waves.png', dpi=400); plt.close(fig)
