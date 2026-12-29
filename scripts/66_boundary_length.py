"""Does the damping of a foreign wave on the lattice, sigma (script 63), order the thresholds?  R eps0 / a = C sqrt(|sigma|), one constant C
(equivalently R / xi = C' xi / l with l = 2 / sqrt|sigma|, the length over which a foreign wave dies out in the lattice).
C is fitted to the 48-spot thresholds of script 60 with g2 <= 1 and then compared with the independent 16-spot map of script 44.
Usage: python 66_boundary_length.py   (data/boundary_length.csv)"""
from _common import *
import numpy as np, csv, importlib.util
from pathlib import Path


def load(n):
    sp = importlib.util.spec_from_file_location('m' + n[:2], Path(__file__).with_name(n)); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


s63, s64 = load('63_foreign_wave.py'), load('64_reanalysis.py')
rows = []
for r in csv.DictReader(open(DATA / 'criterion.csv')):
    if r['kind'] == 'sh':
        e, g = float(r['e']), float(r['g0']); rows.append(['48 spots', e, g, float(r['half_0.95']), float(r['lo_0.95']), float(r['hi_0.95'])])
M = {}
for r in csv.DictReader(open(DATA / 'spot_map.csv')):
    e0, g, R = float(r['eps0']), float(r['g2']), float(r['R_over_a'])
    if (r['box'] == '512') == (e0 == 0.1 and g > 0.8):
        M.setdefault((e0, g), []).append((R * np.sqrt(e0), int(r['n_single_final'])))
rng = np.random.default_rng(1)
for (e0, g), v in sorted(M.items()):
    v = [(x, k) for x, k in v if x > 0.85]
    if min(k for _, k in v) > 6:
        print('out of range', e0, g, v); continue
    f = lambda c: s64.fit([(x, np.arange(16) < k) for x, k in c])[0]; b = [f([(x, rng.binomial(16, k / 16)) for x, k in v]) for _ in range(100)]; rows.append(['map, 16 spots', round(e0 / g ** 2, 3), g, f(v), *np.percentile(b, [2.5, 97.5])])
out = []
for t, e, g, x, lo, hi in rows:
    s = -s63.sigma(e * g * g, g)[0]; out.append([t, e, g, x, lo, hi, s / g ** 2, x * np.sqrt(e * g * g) / np.sqrt(s)])
fit_ = [r for r in out if r[0] == '48 spots' and r[2] < 1.01]; C = np.exp(np.mean([np.log(r[7]) for r in fit_])); sd = lambda v: np.std(np.log(v), ddof=1)
print('C = %.2f, scatter (s.d. of ln) %.3f; of R sqrt(eps0): %.3f; of R eps0: %.3f  (%d thresholds, g2 <= 1)' % (C, sd([r[7] for r in fit_]), sd([r[3] for r in fit_]), sd([r[3] * np.sqrt(r[1]) * r[2] for r in fit_]), len(fit_)))
for r in out:
    print(r[0], 'e %.3f g2 %.2f' % (r[1], r[2]), 'x %.2f (%.2f-%.2f)' % tuple(r[3:6]), 's %.4f' % r[6], 'C %.2f' % r[7], 'measured / rule %.2f' % (r[7] / C))
for t, m in (('map, g2 <= 1', lambda r: r[2] < 1.01), ('map, g2 = 1.3', lambda r: r[2] > 1.01)):
    v = [r[7] / C for r in out if r[0] != '48 spots' and m(r)]; print(t, 'measured / rule: %.2f-%.2f, mean %.2f' % (min(v), max(v), np.exp(np.mean(np.log(v)))))
print('g2 = 1, |sigma| at eps = 0.05, 0.1, 0.2, 0.3:', [round(float(-s63.sigma(q, 1.0)[0]), 4) for q in (0.05, 0.1, 0.2, 0.3)], ' kappa -> 0: (R sqrt(eps0) / a) =', [round(float(C * np.sqrt(18 * ((1 + np.sqrt(1 + 15 * e)) / 15) ** 2 / e - 1)), 2) for e in (0.1, 0.2, 0.4)])
with open(DATA / 'boundary_length.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['set', 'e', 'g2', 'half_R_sqrt_eps0_over_a', 'lo', 'hi', 'sigma_over_g2sq (abs)', 'R eps0 / (a sqrt|sigma|)', 'over the fitted C']); w.writerows([[r[0], *np.round(r[1:7], 4), round(r[7], 3), round(r[7] / C, 3)] for r in out])
X, Y = np.log([r[6] / r[1] for r in fit_]), np.log([r[3] for r in fit_]); p = np.polyfit(X, Y, 1); print('free exponent of |sigma| / eps0: %.2f +- %.2f' % (p[0], np.sqrt(np.sum((Y - np.polyval(p, X)) ** 2) / (len(X) - 2) / np.sum((X - X.mean()) ** 2))))
