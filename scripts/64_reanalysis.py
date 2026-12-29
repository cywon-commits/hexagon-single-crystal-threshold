"""Re-analysis of cached orders for the paper: criterion 0.90 / 0.95 / 0.98 and bootstrap of the g2 -> 0 extrapolation (needs the cache of script 60).
Usage: python 64_reanalysis.py   (data/criterion.csv, data/extrapolation.csv, data/half_values.csv)"""
from _common import *
import numpy as np, csv, importlib.util
from pathlib import Path
from scipy.optimize import minimize
sp = importlib.util.spec_from_file_location('s60', Path(__file__).with_name('60_second_e_and_checks.py')); s60 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s60)
NS = 48


def fit(gr):                                                                      # same fit as script 60
    x = np.log(np.concatenate([[a] * len(v) for a, v in gr])); y = np.concatenate([v for _, v in gr]).astype(float)

    def f(p):
        P = np.clip(1 / (1 + np.exp(-p[2])) / (1 + np.exp(-np.clip(p[1] * (p[0] - x), -50, 50))), 1e-9, 1 - 1e-9); return -np.sum(y * np.log(P) + (1 - y) * np.log(1 - P)) + 1e-3 * p[1] ** 2 + 0.5 * max(0, p[2] - 3.5) ** 2
    r = min((minimize(f, [h, 6, 3], method='Nelder-Mead', options=dict(maxiter=5000)) for h in (0.3, 0.8, 1.4)), key=lambda r: r.fun); return float(np.exp(r.x[0])), float(r.x[1]), float(1 / (1 + np.exp(-r.x[2])))


if __name__ == '__main__':
    D = {}
    for c in dict.fromkeys(q for G in s60.GROUPS.values() for q in G):
        if len(c) == 7 and c[5] == 0.5 and c[6] == s60.DX0 and s60.name(c).exists():
            D.setdefault(c[:4], []).append((c[4], np.load(s60.name(c))[:, 0]))
    idx = np.random.default_rng(0).integers(0, NS, (200, NS)); H, crit = {}, []
    for k in sorted(D):
        r = [fit([(x, v > q) for x, v in D[k]])[0] for q in (0.90, 0.95, 0.98)]; f = fit([(x, v > 0.95) for x, v in D[k]])
        b = np.array([fit([(x, v[i] > 0.95) for x, v in D[k]])[0] for i in idx]); H[k] = (f, b); crit.append([*k, *np.round(r, 2), *np.round([f[1], f[2], *np.percentile(b, [2.5, 97.5])], 2)]); print(crit[-1], flush=True)
    with open(DATA / 'criterion.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['e', 'kind', 'g0', 'kappa', 'half_0.90', 'half_0.95', 'half_0.98', 'slope', 'ceiling', 'lo_0.95', 'hi_0.95']); w.writerows(crit)
    out = []
    for e in (0.2, 0.4):
        for kind in ('sh', 'ring'):
            g = np.array(sorted(k[2] for k in H if k[0] == e and k[1] == kind and k[2] <= 1.01)); h = np.array([H[e, kind, q, 0.0][0][0] for q in g]); B = np.array([H[e, kind, q, 0.0][1] for q in g])
            s, c = np.polyfit(g ** 2, h, 1); cb = np.array([np.polyfit(g ** 2, B[:, j], 1) for j in range(B.shape[1])]); out.append([e, kind, round(c, 2), *np.round(np.percentile(cb[:, 1], [2.5, 97.5]), 2), round(s, 2), *np.round(np.percentile(cb[:, 0], [2.5, 97.5]), 2)]); print(out[-1])
    with open(DATA / 'extrapolation.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['e', 'kind', 'limit_g2_to_0', 'lo', 'hi', 'slope_in_g2sq', 'lo', 'hi']); w.writerows(out)
