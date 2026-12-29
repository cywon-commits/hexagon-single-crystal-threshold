"""Compare the numbers of the tables in main.tex with the data files (guide B, P2).  Usage: python check_numbers.py"""
import csv, re, pathlib
H = pathlib.Path(__file__).resolve().parent; D = H.parent / 'data'; tex = (H / 'main.tex').read_text(); rd = lambda f: list(csv.reader(open(D / f)))[1:]; bad = n = 0


def need(s, where):
    global bad, n; n += 1
    alt = [s] + [s[:m.start()] + f'{float(m[0]) + d:.{len(m[0].split(".")[1])}f}' + s[m.end():] for m in re.finditer(r'\d+\.\d+', s) for d in (10 ** -len(m[0].split('.')[1]), -10 ** -len(m[0].split('.')[1]))] if where[:4] in ('rule', 'two ') else [s]        # the CSV is rounded: one unit in the last digit
    if not any(q in tex for q in alt):
        bad += 1; print('MISSING', where, s)


for e, kind, g0, k, a, h, b, sl, ce, lo, hi in rd('criterion.csv'):
    if kind != 'th':
        need(f'{float(h):.2f} [{float(lo):.2f}, {float(hi):.2f}]', f'half {e} {kind} {g0}')
for e, kind, c, lo, hi, *_ in rd('extrapolation.csv'):
    need(f'{float(c):.2f} [{float(lo):.2f}, {float(hi):.2f}]', f'limit {e} {kind}')
for t, e, g, x, lo, hi, s, C, q in rd('boundary_length.csv'):
    if t.startswith('48'):
        need(f'{float(s):.3f} & {float(q):.2f}', f'rule {e} {g}')
for r in rd('two_orientations.csv'):
    x = (float(r[3]) * float(r[4])) ** 0.5; need(f'{x:.2f} & ', 'two ' + r[0])
o = {(r[0], r[1], r[2]): r[4] for r in rd('offring_waves.csv')}
for lab, m in (('0.35--0.5 ', 'band0.35-0.5'), ('0.5--0.65 ', 'band0.5-0.65'), ('0.35--0.65 (between two grains) ', 'side'), ('Above 0.65 (harmonics of the lattice) ', 'harm'), ('Above 0.33 (ring only) ', 'win0.33')):
    need(f"{lab}& {o[m, '1.0', '2.6']} & {o[m, '1.0', '3.2']}", 'band ' + m)
P = {(r[0], float(r[1]), float(r[2]), float(r[3])): r[6] for r in rd('planted_nuclei.csv') if r[4] == '0.2'}
for lab, k, x in (('Perfect hexagon', 'amp', 0.0), (r'Two waves $\times0.5$', 'amp', 0.5), (r'Two waves $\times0.25$', 'amp', 0.75), ('One wave only', 'amp', 1.0), (r'One wave turned by $20^\circ$', 'rot', 20.0), (r'One wave turned by $30^\circ$', 'rot', 30.0), ('Isotropic part 0.3', 'iso', 0.3), ('Isotropic part 1', 'iso', 1.0), ('Isotropic part 2', 'iso', 2.0), ('Isotropic only', 'iso', float('inf'))):
    need(lab + ''.join(' & ' + '/'.join(P[k, x, w, R] for R in (4.0, 6.5, 8.0)) for w in (2.0, 4.0, 8.0)), 'nuclei')
S = {(float(r[4]), r[5], r[6], r[7]): r[9] for r in rd('second_e.csv') if r[:3] == ['0.2', 'sh', '1.0']}
for lab, k in (('Reference', ('0.5', '0.7854', '')), (r'$\Delta t=0.25$', ('0.25', '0.7854', '')), (r'$\Delta t=0.125$', ('0.125', '0.7854', '')), (r'Grid spacing $\pi/6$', ('0.5', '0.5236', 'same')), ('48 other spots', ('0.5', '0.7854', 'new'))):
    need(lab + ''.join(' & ' + S[(x, *k)] for x in (1.7, 2.1, 2.6)), 'check')
b = rd('box_check.csv'); need('--- & ' + ' & '.join(r[6] for r in b) + '\\\\', 'box'); need('--- & ' + ' & '.join(r[7] for r in b) + '\\\\', 'box differing')
print(n, 'entries checked,', bad, 'missing')
