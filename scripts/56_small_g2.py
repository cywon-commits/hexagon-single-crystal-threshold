"""Does R_half sqrt(eps0) stop at a k-free value when g2 -> 0 at constant e = eps0 / g2^2?  (notes 5.51)

Swift-Hohenberg as it is (nothing damped), e = 0.2, g2 = 0.5 (512^2) and 0.35 (768^2), 48 spots; continues the scan of script 48 (g2 = 0.7-1.4).
Result: no k-free limit is reached; R sqrt(eps0) = 2.23 a / g2 describes g2 = 0.35-1.4, i.e. R ~ k / eps0 at constant e.
A law R ~ k / eps0 predicts a half value of about 4.8 a, the correction 1 - 0.2 g2^2 of note 5.48 about 3.6 a.
Usage: python 56_small_g2.py run | (no argument: table, data/small_g2.csv, fig48; needs 51 and 55)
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

        # half value against g2, and the dependence on the damping window
        from scipy.optimize import minimize
        ld = lambda f: np.load(f)[:, 0] > 0.95; pt = lambda n_: CACHE / n_

        def half(gr):
            x = np.log(np.concatenate([[a] * len(v) for a, v in gr])); y = np.concatenate([v for _, v in gr]).astype(float)
            def f(v):
                P = np.clip(1 / (1 + np.exp(-v[2])) / (1 + np.exp(-np.clip(v[1] * (v[0] - x), -50, 50))), 1e-9, 1 - 1e-9); return -np.sum(y * np.log(P) + (1 - y) * np.log(1 - P)) + 1e-4 * v[1] ** 2 + 0.5 * (max(0, v[2] - 3.5)) ** 2
            return float(np.exp(min((minimize(f, [v0, 5, 3], method='Nelder-Mead', options=dict(maxiter=5000)) for v0 in (0.7, 1.2, 1.5)), key=lambda r: r.fun).x[0]))
        SH = {g: [(x, ld(pt(f'law_const_{0.2 * g * g:g}_{g:g}_{x / np.sqrt(0.2 * g * g):g}.npy'))) for x in s48.XS] for g in s48.G2C}
        for g in XS:
            SH[g] = [(x, np.array([np.load(name(g, x, s))[0] > 0.95 for s in range(NS)])) for x in sorted(XS[g]) if name(g, x, NS - 1).exists()]
        OFF = {g: [(x, ld(pt(f'harmoff_g{g:g}_x{x:g}.npy'))) for x in (1.3, 1.7, 2.1, 2.6, 3.2, 4.0)] for g in (0.7, 1.0, 1.4)}
        rng = np.random.default_rng(0); H = {}
        for lab, D in (('nothing damped', SH), ('harmonics damped (30, 0.5)', OFF)):
            for g in sorted(D):
                if D[g][-1][1].mean() > 0.6:
                    print(lab, g, 'half value above', D[g][-1][0]); LOW = (g, D[g][-1][0]); continue
                b = [half([(x, v[i]) for x, v in D[g]]) for i in (rng.integers(0, NS, NS) for _ in range(200))]; H[lab, g] = (half(D[g]), *np.percentile(b, [2.5, 97.5])); print(lab, g, 'half R sqrt(eps0) / a = %.2f (%.2f-%.2f)' % H[lab, g])
        fig, ax = plt.subplots(1, 2, figsize=(6.0, 2.6))
        for lab, col, mk in (('nothing damped', '#7f2704', 'o'), ('harmonics damped (30, 0.5)', '#2171b5', 's')):
            G = [g for l, g in H if l == lab]; q = np.array([H[lab, g] for g in G]); ax[0].errorbar(G, q[:, 0], yerr=[q[:, 0] - q[:, 1], q[:, 2] - q[:, 0]], fmt='-' + mk, ms=4, lw=1, color=col, label='Swift–Hohenberg' if lab[0] == 'n' else 'harmonics damped')
        ax[0].annotate('', xy=(LOW[0], LOW[1] + 0.9), xytext=(LOW[0], LOW[1]), arrowprops=dict(arrowstyle='->', color='#7f2704', lw=1)); ax[0].plot(*LOW, 'o', ms=4, color='#7f2704', mfc='w'); gg = np.linspace(0.36, 1.5, 60); ax[0].plot(gg, 2.23 / gg, ':', lw=1, color='0.4', label=r'$2.23/g_2$')
        ax[0].set_xlim(0, 1.5); ax[0].set_ylim(0, 6.4); ax[0].set_xlabel(r'$g_2$  ($\varepsilon_0/g_2^2=0.2$)'); ax[0].set_ylabel(r'half value of $R\sqrt{\varepsilon_0}/a$'); ax[0].legend(fontsize=7, frameon=False, loc='lower left')
        for (g, x), col, mk in (((0.7, 3.2), '#fdae6b', 'o'), ((1.4, 2.6), '#d94801', '^'), ((1.4, 3.2), '#7f2704', 'v')):
            r = lambda v: ld(pt(f'residk_{v}_g{g:g}_x{x:g}.npy')).mean(); ax[1].plot((0.33, 0.4, 0.5), [r(v) for v in ('narrower', 'narrow', 'D300')], '-', marker=mk, ms=4, lw=1, color=col, label=rf'$g_2={g:g}$, $R\sqrt{{\varepsilon_0}}={x:g}\,a$')
            ax[1].plot((0.5, 0.65), [ld(pt(f'harmoff_g{g:g}_x{x:g}.npy')).mean(), r('wide')], '--', marker=mk, ms=4, lw=1, color=col, mfc='none')
        ax[1].set_ylim(-0.03, 1.05); ax[1].set_xlabel(r'half width of the undamped ring, $||\mathbf{k}|-1|<w$'); ax[1].set_ylabel('single-crystal fraction'); ax[1].legend(fontsize=6.5, frameon=False, loc='lower left')
        for k, a_ in enumerate(ax):
            a_.xaxis.label.set_size(8); a_.yaxis.label.set_size(8); a_.tick_params(labelsize=7); a_.text(-0.2, 1.05, 'ab'[k], transform=a_.transAxes, fontweight='bold', fontsize=10)
        fig.tight_layout(); fig.savefig(FIG / 'fig48_scaling_limit.png', dpi=400); plt.close(fig)
