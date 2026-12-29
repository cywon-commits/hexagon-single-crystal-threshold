"""All figures of the paper from data/ (and cache/snapshots.npz for Fig. 1).  Usage: python make_figures.py [1 2 ...]"""
from style import *
import csv
from scipy.ndimage import gaussian_filter
rd = lambda n: list(csv.reader(open(DATA / n)))[1:]


def cyc(phase):
    """perceptually even cyclic colours (CIELAB circle at constant lightness); phase in [0, 1)"""
    h = 2 * np.pi * phase + 0.7; L, a, b = 74.0, 42 * np.cos(h), 42 * np.sin(h); fy = (L + 16) / 116; f = np.stack([fy + a / 500, np.full_like(a, fy), fy - b / 200], -1)
    X = np.where(f > 6 / 29, f ** 3, 3 * (6 / 29) ** 2 * (f - 4 / 29)) * np.array([0.9505, 1.0, 1.089]); M = np.array([[3.2406, -1.5372, -0.4986], [-0.9689, 1.8758, 0.0415], [0.0557, -0.2040, 1.0570]])
    c = np.clip(X @ M.T, 0, 1); return np.where(c > 0.0031308, 1.055 * c ** (1 / 2.4) - 0.055, 12.92 * c)


def fig1():
    Z = np.load(CACHE / 'snapshots.npz'); XS = (2.6, 4.6); I = (6, 8, 10, 12, -1); dx = np.pi / 4
    W, H = TEXTW, 2.62; fig = plt.figure(figsize=(W, H)); s = 1.085; x0, gap = 1.42, 0.03; B = 1.5; ref = None
    for j, x in enumerate(XS):
        T = Z[f'T_{x}']; R = x / np.sqrt(0.05) * A_LAT
        for i, k in enumerate(I):
            k = len(T) - 1 if k < 0 else k; u, a, ok = Z[f'u_{x}_{k}'], Z[f'a_{x}_{k}'], Z[f'ok_{x}_{k}']; N = len(u); xs = (np.arange(N) - N // 2) * dx
            if ref is None or i == 0:
                af = Z[f'a_{x}_{len(T) - 1}'][Z[f'ok_{x}_{len(T) - 1}']] if j == 0 else None
                if j == 0:
                    ref = np.angle(np.exp(1j * af).mean())
            col = cyc(((a - ref) / (2 * np.pi) + 0.5) % 1.0); v = np.clip((u / 0.5 + 0.35) / 1.5, 0, 1)[..., None]; img = np.where(ok[..., None], col * (0.30 + 0.70 * v), 1.0); m = np.abs(xs) < B * R; img = img[np.ix_(m, m)]
            ax = fig.add_axes([(x0 + i * (s + gap)) / W, (H - 0.22 - (j + 1) * s - j * 0.10) / H, s / W, s / H]); L = B * R; ax.imshow(np.swapaxes(img, 0, 1), origin='lower', extent=(-L, L, -L, L), interpolation='nearest')
            th = np.linspace(0, 2 * np.pi, 200); ax.plot(R * np.cos(th), R * np.sin(th), '-', lw=1.6, color='w'); ax.plot(R * np.cos(th), R * np.sin(th), '--', lw=0.8, color='k'); ax.set_xticks([]); ax.set_yticks([]); [sp.set_linewidth(0.4) for sp in ax.spines.values()]
            t = r'$\varepsilon_0t=%.0f$' % T[k]
            if j == 0:
                ax.set_title(t if i < 4 else t + ' (end)', fontsize=8, pad=3)
            elif i == 4:
                ax.text(0.97, 0.02, t, transform=ax.transAxes, ha='right', va='bottom', fontsize=7, bbox=dict(fc='w', ec='none', pad=0.6))
            if i == 0:
                ax.plot([-0.93 * L, -0.93 * L + 10 * A_LAT], [-0.92 * L] * 2, 'k-', lw=1.5); ax.text(-0.93 * L, -0.89 * L, r'$10a$', fontsize=7, va='bottom'); ax.text(0.03, 0.97, '(b)' if j == 0 else '(c)', transform=ax.transAxes, va='top', fontsize=8)
    ax = fig.add_axes([0.36 / W, (H - 0.22 - s) / H, 0.92 / W, s / H]); r = np.linspace(0, 1.75, 200); ax.plot(r, np.maximum(1 - r, -1.0 + 0 * r), color=FULL); ax.axhline(0, color='0.6', lw=0.5); e = 0.2; ax.plot([1 + 1 / 15 / e] * 2, [-0.65, -1 / 15 / e], ':', color=INK, lw=0.8)
    ax.axvspan(0, 1, color=FULL, alpha=0.10, lw=0); ax.set_xlim(0, 1.75); ax.set_ylim(-0.65, 1.1); ax.set_xticks([0, 1]); ax.set_yticks([0, 1]); ax.set_xlabel(r'$r/R$', labelpad=1); ax.set_ylabel(r'$\varepsilon(r)/\varepsilon_0$', labelpad=1); ax.text(0.03, 1.04, '(a)', transform=ax.transAxes, fontsize=8)
    ax.text(0.5, -0.40, r'$\varepsilon>0$', fontsize=8, ha='center'); ax.text(1.38, 0.10, 'edge of\nhexagons', fontsize=7, ha='center', va='bottom')
    ax = fig.add_axes([0.36 / W, 0.40 / H, 0.92 / W, 0.12 / H]); ax.imshow(cyc((np.linspace(-30, 30, 241) / 60 + 0.5) % 1.0)[None], extent=(-30, 30, 0, 1), aspect='auto'); ax.set_yticks([]); ax.set_xticks([-30, 0, 30]); ax.set_xlabel('lattice orientation (deg)', labelpad=1)
    save(fig, 'fig1_two_discs')


def fig2():
    fig, ax = plt.subplots(1, 2, figsize=(COLW, 1.75)); d = rd('threshold_law.csv'); sw = {(float(r[3]), float(r[4])): int(r[5]) for r in d if r[0] == 'swap'}
    for R0, c, mk, off in ((4.0, FULL, 'o', -0.09), (8.0, RING, 's', 0.09)):
        k = [sw[R0, 4.0], sw[R0, 8.0]]; ax[0].errorbar(np.array([0, 1]) + off, np.array(k) / 48, yerr=wilson(k, 48), fmt=mk, color=c, mfc=c if mk == 'o' else 'w', label=r'$R=%g\,a$ before' % R0)
    ax[0].set_xticks([0, 1]); ax[0].set_xticklabels([r'$4a$', r'$8a$']); ax[0].set_xlim(-0.45, 1.45); ax[0].set_xlabel(r'$R$ after nucleation'); ax[0].set_ylabel('single-crystal fraction'); ax[0].legend(loc='upper right', handletextpad=0.1, borderaxespad=0.1)
    cu = {}
    for r in d:
        if r[0] == 'cut':
            cu.setdefault(float(r[3]), []).append((float(r[4]), int(r[5])))
    for (R, v), c, mk in zip(sorted(cu.items()), ('#56B4E9', FULL, INK), ('^', 'o', 's')):
        v = sorted(v); x = [min(q[0], 6.3) for q in v]; k = np.array([q[1] for q in v]); ax[1].errorbar(x, k / 48, yerr=wilson(k, 48), fmt='-' + mk, color=c, mfc=c, lw=0.8, ms=3.5); ax[1].text(3.6, {5.0: 0.60, 6.5: 0.155, 8.0: -0.115}[R], r'$R=%g\,a$' % R, fontsize=7, color=c, va='bottom', ha='center')
    ax[1].set_xticks([1.5, 2.5, 3.5, 5.0, 6.3]); ax[1].set_xticklabels(['1.5', '2.5', '3.5', '5', 'all']); ax[1].set_xlabel(r'radius of the kept field$/a$'); ax[1].set_xlim(1.0, 6.8)
    for a_, s in zip(ax, 'ab'):
        a_.set_ylim(-0.13, 1.0); label(a_, s, -0.12)
    ax[1].set_yticklabels([]); fig.subplots_adjust(left=0.135, right=0.99, bottom=0.215, top=0.905, wspace=0.13); save(fig, 'fig2_after_nucleation')


def fig4():
    H = {}
    for r in rd('criterion.csv'):
        H.setdefault((float(r[0]), r[1]), []).append((float(r[2]) ** 2 if r[1] != 'th' else float(r[3]), float(r[5]), float(r[9]), float(r[10]), float(r[2])))
    lim = {(float(r[0]), r[1]): (float(r[2]), float(r[5])) for r in rd('extrapolation.csv')}; two = {float(r[1]): np.sqrt(float(r[3]) * float(r[4])) for r in rd('two_orientations.csv')[:3]}
    fig, ax = plt.subplots(1, 3, figsize=(TEXTW, 2.35), sharey=True)
    for a_, e, s in zip(ax, (0.1, 0.2, 0.4), 'abc'):
        for kind, c, mk, mfc, t in (('sh', FULL, 'o', FULL, 'Swift-Hohenberg equation'), ('ring', RING, 's', 'w', 'waves on the critical ring only'), ('th', KAPPA, 'D', 'w', r'off-ring decay rescaled to $\kappa$')):
            v = np.array(sorted(H[e, kind])); x = v[:, 0] + ({0.5: 0.025, 0.7: -0.025, 1.0: 0.0, 1.4: 0.03} and np.array([{0.5: 0.05, 0.7: 0.10, 1.0: -0.05, 1.4: 0.05}[g] for g in v[:, 4]]) if kind == 'th' else 0)
            a_.errorbar(x, v[:, 1], yerr=np.maximum([v[:, 1] - v[:, 2], v[:, 3] - v[:, 1]], 0), fmt=mk, color=c, mfc=mfc, ms=3.2 if kind == 'th' else 4, lw=0.8, label=t, zorder=1 if kind == 'th' else 3)
            if (e, kind) in lim:
                f0, sl = lim[e, kind]; q = np.array([0, 1.0]); a_.plot(q, f0 + sl * q, '-' if kind == 'sh' else '--', color=c, lw=0.8, zorder=0)
        a_.plot([0], [two[e]], '*', color=MODEL, ms=7, clip_on=False, zorder=5, label='two-lattice amplitude equations'); a_.set_title(r'$\varepsilon_0/g_2^2=%g$' % e, pad=4); a_.set_xlim(0, 2.1); a_.set_ylim(0, 5.7); a_.set_xlabel(r'$\kappa=g_2^2/k^4$'); label(a_, s, 0.0 if s != 'a' else 0.0)
    ax[0].set_ylabel(r'$R_{1/2}\sqrt{\varepsilon_0}/a$'); b = ax[2].secondary_yaxis('right', functions=(lambda y: y * A_LAT / 2, lambda y: y * 2 / A_LAT)); b.set_ylabel(r'$R_{1/2}/\xi$'); b.set_yticks([0, 5, 10, 15, 20])
    h, l = ax[1].get_legend_handles_labels(); o = [l.index(q) for q in sorted(l, key=lambda q: ('Swi', 'wav', 'off', 'two').index(q[:3]))]; fig.legend([h[i] for i in o], [l[i] for i in o], loc='upper center', ncol=4, columnspacing=1.4, handletextpad=0.3, bbox_to_anchor=(0.5, 1.01))
    fig.subplots_adjust(left=0.062, right=0.935, bottom=0.165, top=0.825, wspace=0.07); save(fig, 'fig4_scaling_limit')


def fig5():
    fig, ax = plt.subplots(2, 1, figsize=(COLW, 4.25)); d = np.array([[float(v) if v else np.nan for v in r] for r in rd('foreign_wave.csv')])
    for e in (0.1, 0.2, 0.4):
        m = d[:, 0] == e; k = np.linspace(0, 0.32, 60); b = 15 - 128 / 9 * k; A = (1 + np.sqrt(1 + b * e)) / b; ax[0].plot(k, -(e - (18 - 36 * k) * A ** 2), ':', color=E_COL[e], lw=1.1)
        ax[0].plot(d[m, 2], -d[m, 3], '-' + E_MK[e], color=E_COL[e], ms=3.2, lw=0.9, label=r'$\varepsilon_0/g_2^2=%g$' % e)
    ax[0].set_xlim(0, 2.05); ax[0].set_ylim(0, 0.7); ax[0].set_xlabel(r'$\kappa=g_2^2/k^4$', labelpad=1); ax[0].set_ylabel(r'damping $|\sigma|/g_2^2$'); ax[0].legend(loc='upper right')
    r = rd('boundary_length.csv'); C = np.median([float(q[7]) / float(q[8]) for q in r]); x = np.array([0.4, 1.7]); ax[1].plot(x, C * x, '-', color=INK, lw=0.8, zorder=0)
    for q in r:
        e, g, y, lo, hi, s2 = map(float, q[1:7]); X = np.sqrt(s2 / e); big = q[0].startswith('48'); c = (E_COL[e] if big else '#7A7A7A'); mk = E_MK[e] if big else 'D'
        ax[1].errorbar(X, y, yerr=[[max(y - lo, 0)], [max(hi - y, 0)]], fmt=mk, color=c, mfc=c if g < 1.01 else 'w', ms=4 if big else 3.2, lw=0.8, zorder=3 if big else 2)
    H = [plt.Line2D([], [], ls='', marker=E_MK[e], color=E_COL[e], ms=4, label=r'$\varepsilon_0/g_2^2=%g$' % e) for e in (0.1, 0.2, 0.4)] + [plt.Line2D([], [], ls='', marker='D', color='#7A7A7A', ms=3.2, label='separate runs'), plt.Line2D([], [], ls='', marker='o', color=INK, mfc='w', ms=4, label=r'open: $\kappa>1$')]
    ax[1].legend(handles=H, loc='upper left', labelspacing=0.25, handletextpad=0.2); ax[1].set_xlim(0.4, 1.7); ax[1].set_ylim(0, 6.6); ax[1].set_xlabel(r'$(|\sigma|/\varepsilon_0)^{1/2}=\xi/\ell$', labelpad=1); ax[1].set_ylabel(r'$R_{1/2}\sqrt{\varepsilon_0}/a$')
    for a_, s in zip(ax, 'ab'):
        label(a_, s, -0.13, 1.01)
    fig.subplots_adjust(left=0.125, right=0.985, bottom=0.08, top=0.955, hspace=0.27); save(fig, 'fig5_foreign_wave')


def fig3():
    fig, ax = plt.subplots(2, 1, figsize=(COLW, 4.0)); d = np.array([[float(v) for v in r] for r in rd('foreign_area_tracks.csv')]); XS = (3.5, 4.5, 5.5, 6.5, 8.0); col = plt.get_cmap('viridis')(np.linspace(0.0, 0.82, 5))
    pos = {3.5: (33.4, 12), 4.5: (38, 23), 5.5: (59, 50), 6.5: (46, 94), 8.0: (32.5, 124)}
    for x, c in zip(XS, col):
        m = d[:, 0] == x; ax[0].plot(d[m, 1], d[m, 2], color=c, lw=1.2, ls='-' if x > 5 else '--'); ax[0].text(*pos[x], '%g' % x, color=c, fontsize=7, ha='center')
    ax[0].text(17.5, 146, r'$R\sqrt{\varepsilon_0}/a$', fontsize=7); ax[0].annotate('', xy=(31, 130), xytext=(25.5, 144), arrowprops=dict(arrowstyle='-', lw=0.5, color='0.5'))
    ax[0].set_xlim(12, 72); ax[0].set_ylim(0, 170); ax[0].set_xlabel(r'$\varepsilon_0t$', labelpad=1); ax[0].set_ylabel(r'area of a foreign grain$/\xi^2$')
    t = np.array([[float(v) for v in r] for r in rd('transient_grains.csv')])
    for g, c, mk in ((0.5, FULL, 'o'), (1.0, INK, 's')):
        m = t[:, 0] == g; n = t[m, 2]
        for k, ls, mfc, w in ((t[m, 3], '--', 'w', 'at some time'), (n - t[m, 5], '-', c, 'at the end')):
            ax[1].errorbar(t[m, 1], k / n, yerr=wilson(k, n), fmt=ls + mk, color=c, mfc=mfc, lw=0.9, label=r'$\kappa=%g$, %s' % (g * g, w))
    ax[1].set_ylim(-0.03, 1.05); ax[1].set_xlim(1.1, 4.2); ax[1].set_xlabel(r'$R\sqrt{\varepsilon_0}/a$', labelpad=1); ax[1].set_ylabel('fraction of polycrystals'); h, l = ax[1].get_legend_handles_labels()
    ax[1].legend(h, l, loc='upper left', bbox_to_anchor=(0.42, 0.55), labelspacing=0.25, handlelength=2.2, handletextpad=0.4) if False else fig.legend(h, l, ncol=2, loc='center', bbox_to_anchor=(0.55, 0.497), columnspacing=1.2, handlelength=2.2, handletextpad=0.4, labelspacing=0.2)
    label(ax[0], 'a', -0.13, 1.01); label(ax[1], 'b', -0.13, 1.01); fig.subplots_adjust(left=0.125, right=0.985, bottom=0.085, top=0.955, hspace=0.50); save(fig, 'fig3_transient_grains')


def fig6():
    fig, ax = plt.subplots(2, 1, figsize=(COLW, 3.9)); d = [r for r in rd('weak_surround.csv') if r[0] == 'present']; C = {1.0: INK, 0.5: '#882255', 0.25: '#E69F00', 0.1: FULL}; M = {1.0: 's', 0.5: 'D', 0.25: '^', 0.1: 'o'}; T = {1.0: ('$1$', 2.42, 0.045), 0.5: ('$1/2$', 3.05, 0.20), 0.25: ('$1/4$', 3.45, 0.48), 0.1: ('$1/10$', 3.25, 0.70)}
    k0 = next(int(r[3]) for r in d if float(r[2]) == 0.9)
    for q in (0.1, 0.25, 0.5, 1.0):
        v = sorted((float(r[2]), int(r[3])) for r in d if float(r[1]) == q and float(r[2]) > 1); x, k = np.array(v).T; ax[0].errorbar(x, k / 48, yerr=wilson(k, 48), fmt='-' + M[q], color=C[q], lw=0.9); ax[0].text(T[q][1], T[q][2], T[q][0], color=C[q], fontsize=8, ha='left')
    ax[0].axhline(k0 / 48, color='0.45', ls='--', lw=0.8); ax[0].text(1.25, k0 / 48 + 0.015, 'core alone', fontsize=7, color='0.3', va='bottom'); ax[0].set_ylim(-0.03, 1.05); ax[0].set_xlim(1.2, 4.0); ax[0].set_xlabel(r'outer radius $R\sqrt{\varepsilon_0}/a$', labelpad=1); ax[0].set_ylabel('single-crystal fraction')
    mu = np.array([1e-3, 3e-4, 1e-4]); v, lo, hi = np.array([[0.120, 0.150, 0.156], [0.092, 0.120, 0.127], [0.152, 0.186, 0.188]]); ej = np.array([0.200, 0.100, 0.052]); ax[1].errorbar(mu, v, yerr=[v - lo, hi - v], fmt='o', color=FULL)
    m = np.geomspace(7e-5, 1.5e-3, 50); v0 = np.exp(np.mean(np.log(v))); m0 = np.exp(np.mean(np.log(mu))); ax[1].plot(m, v0 * (m / m0) ** 0.25, '--', color=RING, lw=0.9); L = mu / ej ** 2; p = np.polyfit(np.log(mu), np.log(L * v0 / np.exp(np.mean(np.log(L)))), 1); ax[1].plot(m, np.exp(np.polyval(p, np.log(m))), '-', color=MODEL, lw=1.0)
    ax[1].text(1.02e-4, 0.083, r'$v\propto\mu^{1/4}$', color=RING, fontsize=8); ax[1].text(1.02e-4, 0.205, r'$v\propto\mu/\varepsilon_{\rm j}^2$', color=MODEL, fontsize=8); ax[1].set_xscale('log'); ax[1].set_xlim(7e-5, 1.5e-3); ax[1].set_ylim(0, 0.25); ax[1].set_xlabel(r'ramp rate $\mu$', labelpad=1); ax[1].set_ylabel(r'threshold speed $v_{1/2}$')
    label(ax[0], 'a', -0.13, 1.01); label(ax[1], 'b', -0.13, 1.01); fig.subplots_adjust(left=0.13, right=0.97, bottom=0.09, top=0.955, hspace=0.30); save(fig, 'fig6_routes')


def fig7():
    P = {(float(r[0]), r[1], float(r[2])): (float(r[5]), float(r[7]), float(r[8])) for r in rd('criterion.csv') if r[1] != 'th'}; D = {}
    for r in rd('second_e.csv'):
        if r[5] == '0.5' and r[6] == '0.7854' and r[7] == '' and r[1] != 'th':
            D.setdefault((float(r[0]), r[1], float(r[2])), []).append((float(r[4]), int(r[9])))
    G = {0.35: ('#56B4E9', 'v'), 0.5: ('#009E73', 'o'), 0.7: ('#E69F00', '^'), 1.0: ('#0072B2', 's'), 1.4: ('#882255', 'D')}; fig, ax = plt.subplots(2, 3, figsize=(TEXTW, 3.5), sharex=True, sharey=True); x = np.linspace(0.7, 6.2, 300)
    for i, kind in enumerate(('sh', 'ring')):
        for j, e in enumerate((0.1, 0.2, 0.4)):
            a_ = ax[i, j]
            for g, (c, mk) in G.items():
                if (e, kind, g) in D:
                    v = np.array(sorted(D[e, kind, g])); h, s, ce = P[e, kind, g]; a_.errorbar(v[:, 0], v[:, 1] / 48, yerr=wilson(v[:, 1], 48), fmt=mk, color=c, ms=3.5, lw=0.8); a_.plot(x, ce / (1 + np.exp(-s * (np.log(h) - np.log(x)))), color=c, lw=0.8)
            a_.set_ylim(-0.03, 1.05); a_.set_xlim(0.7, 6.2); a_.text(0.97, 0.95, r'$\varepsilon_0/g_2^2=%g$' % e + ('\nfull equation' if i == 0 else '\nring only'), transform=a_.transAxes, ha='right', va='top', fontsize=7); label(a_, 'abcdef'[3 * i + j], 0.0, 1.01)
    for a_ in ax[1]:
        a_.set_xlabel(r'$R\sqrt{\varepsilon_0}/a$')
    for a_ in ax[:, 0]:
        a_.set_ylabel('single-crystal fraction')
    fig.legend(handles=[plt.Line2D([], [], ls='-', marker=mk, color=c, ms=3.5, lw=0.8, label=r'$g_2=%g$' % g) for g, (c, mk) in G.items()], loc='upper center', ncol=5, bbox_to_anchor=(0.5, 1.01)); fig.subplots_adjust(left=0.065, right=0.99, bottom=0.105, top=0.89, hspace=0.16, wspace=0.05); save(fig, 'fig7_fractions')


if __name__ == '__main__':
    for n in (sys.argv[1:] or '1234567'):
        globals()['fig' + n]()
