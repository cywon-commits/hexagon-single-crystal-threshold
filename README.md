# hexagon-single-crystal-threshold

When does a hexagonal pattern that grows from one point become a **single crystal**? A theory study with the
Swift–Hohenberg equation and its three-wave amplitude equations (paper IV of the ferrofluid series).

$$\partial_t u=\varepsilon(\mathbf r,t)\,u-(1+\nabla^2)^2u+g_2u^2-u^3+\text{noise}$$

The question comes from [`rosensweig-frozen-transport`](https://github.com/cywon-commits/rosensweig-frozen-transport)
(colloid transport above a solidified ferrofluid spike lattice, paper III), where grain boundaries slow the transport.
This repository was split off from it on 2026-12-28 (its commit 545c3b6 holds the earlier history). Script, figure, result
and note-section numbers are unchanged, so they have gaps.

## What holds now

- **The verdict falls after nucleation.** Changing the disc radius from 4a to 8a at nucleation takes 36 of 48 single crystals to 0; the
  reverse gives 33. The field outside the nucleus is not needed.
- **Threshold radius.** As $g_2^2/k^4\to0$ the threshold obeys the scaling law of the amplitude equations, $R_{1/2}\sqrt{\varepsilon_0}=F(\varepsilon_0/g_2^2)$, with
  $F(0.2)\approx4.5a$ and $F(0.4)\approx3.7a$. Waves off the critical ring, which enter through $\kappa=g_2^2/k^4$, lower it: to about half at $g_2=1$, where
  $R_{1/2}\approx1.8\,k\xi^2$ is a useful empirical formula. Grains of other orientation form in every disc; in small ones they shrink by
  curvature before the edge of the pattern carries them to the rim. For $\kappa\le1$ the threshold follows $R_{1/2}\simeq3.05\,a\sqrt{|\sigma|}/\varepsilon_0$ within about 8 %
  ($\sigma$: growth rate of a foreign wave on the perfect lattice; empirical, not derived). Two lattices in the $k$-free amplitude equations give 4.7-5.2 a for the threshold without a fit.
- **Threshold speed of a ramp**: 0.120, 0.150, 0.156 for $\mu=10^{-3}$, $3\times10^{-4}$, $10^{-4}$, nearly independent of the ramp rate.
- **For an experiment**: a surround at 1/10 of the central $\varepsilon$ is nearly harmless at any width tested, 1/4 costs a third of the single
  crystals, 1/2 all of them ($\varepsilon_0=0.2$, $g_2=1$).

**Correction of 2026-12-28.** The coefficient $(e^{L\Delta t}-1)/L$ of the time step was computed in single precision; in 512² boxes some modes
on the critical ring did not grow. It is fixed. Results 46, 48, 49 and 51 were recomputed (see 53-54). The 512² data of results 19-34 and part of 42 were not
(a check of 19 at $g_2=1$ gives the same defect fractions). 256² data were not affected.

The manuscript is [`paper/main.pdf`](paper/main.pdf). The derivations are in [`notes/threshold.md`](notes/threshold.md) (Korean), the paper plan in [`paper/plan.md`](paper/plan.md) (Korean).

## All results in order

Written as they were found; later results correct earlier ones. Withdrawn or superseded: 25 (withdrawn), 41 (the argument that
excludes every $\mu^{1/4}$ mechanism), 42-43 (mechanism and constant, by 49-51), 44 (constant, by 45), 51-52 (scaling law without harmonics and its constant, by 54; 45 and 49 hold instead). Numbers in 46, 48, 49 are those before the correction above.
The $\mu$ independence of the threshold speed was found in 34, withdrawn in 42 and confirmed in 46.

19. **Hexagonal KZ defects are grain boundaries.** Ramped hexagonal Swift–Hohenberg ($g_2$ = 0.6–1.5, 512²):
    $\hat\varepsilon\propto\mu^{0.54}$ (KZ ½ with its log), but the 5/7 density goes as $\mu^{0.16-0.18}$ with
    $\rho\,\xi_6\approx0.09$ constant: defects sit on grain-boundary lines, $\rho\propto1/\xi_6$, not $\xi^{-2}$.
    $g_2$ changes the amount, not the exponent.
22. **A slow threshold front makes a single crystal.** Growing the $\varepsilon=0$ front from one point at speed $v$
    (same $g_2=1$, $\mu=10^{-3}$, 512²): $v\le0.2$ gives no 5/7 cone at all (3500 cones, one orientation); defects
    appear between 0.2 and 0.5, at 1.3–3 times $\hat\xi/\hat t=0.16$ of the uniform ramp, and stay below the uniform
    density (half of it at $v=2$).
25. *(Withdrawn, see 34: an accident of two noise seeds.)* **The front criterion is a gradient, not a speed.** Repeating result 22 at $\mu=10^{-4}$ and $3\times10^{-4}$:
    the onset speed scales as $\mu^{0.7-1.0}$, not as $\hat\xi/\hat t\propto\mu^{1/4}$ (the 5.19 prediction fails).
    The three ramps collapse on the spatial slope of $\varepsilon$ behind the front: single crystals whenever the
    slope is steep enough, $\mu/v\gtrsim0.004$ per unit length (about 0.025 per wavelength), whatever $\mu$.
29. **Front defects come from the start, not from a lagging edge.** In a quasi-1D strip the hexagon edge runs ahead
    of the $\varepsilon=0$ line for every $v\le0.3$ and lags only at $v=1$; nothing nucleates ahead of it. A planar
    front grown from a single-crystal seed stays defect-free up to $v=0.3$ (both noise seeds), while fronts grown
    from noise pick up defects already at $v$ = 0.1–0.2. Circular fronts started from noise hold 15–20 defects within
    $r<40$ for $v\ge0.5$; with a seeded centre, 0–2. Practical reading: seed the point where curing starts.
34. **Unseeded fronts: a probability set by speed.** With 24 noise seeds per point, the chance of a single-crystal nucleus
    collapses on the front speed $v$ (one half at $v\approx0.15$–0.19 for $\mu=10^{-4}$–$10^{-3}$), not on $\mu/v$. Boundaries
    formed in the nucleus are copied outward unchanged by slow fronts (0 of 15 healed), so seed or slow the start only.
41. **Hexagon front speed and the threshold speed of the ramp.** With equal amplitudes the hexagon amplitude
    equations give a direction-independent pushed front, $v_f=(-g_2+3\sqrt{g_2^2+15\varepsilon})/\sqrt{15}$; planar
    Swift-Hohenberg fronts agree within 3-16 % at $\varepsilon=0$ for $g_2=0.5$-$1.5$. The threshold speed of the
    unseeded ramp (0.14 at $g_2=1$) is not this speed: it is four times smaller and not monotonic in $g_2$. It is
    independent of the ramp rate over a decade, which excludes every mechanism based on linear noise amplification
    (those must scale as $\mu^{1/4}$). Its origin is still open.
    (Result 42 withdraws the last two sentences.)
42. **What decides the nucleus.** With the same noise seeds the verdict is the same for $g_2=0.7$-$1$ (90-93 of 96
    runs): it is fixed by the noise field before the pattern is nonlinear. Stronger noise gives more single
    crystals. Both follow from the ratio of the supercritical disc at nucleation to the linear coherence length,
    $R_u/\xi=v\varepsilon_j^{3/2}/2\mu$ (half of the runs are single at 4-9). The dependence on the ramp rate is
    not determined: results vary between seed sets, and the earlier claim of independence is withdrawn.
43. **The linear problem.** In the cone $\varepsilon=\mu(t-r/v)$ the noise-grown field is not local noise but a
    wave fed from the first spot, with envelope $\exp[-\tfrac23(r/\ell)^{3/2}]$, $\ell=(4v/\mu)^{1/3}$ (measured
    slope 0.72-0.91 of $\tfrac12\sqrt{\mu r/v}$). At the edge of the supercritical disc the exponent is
    $\tfrac23R_u/\xi$: the variable of result 42 is the decay exponent of this mode. Its wavevector points along
    the radius ($\langle\cos2\alpha\rangle>0.9$ beyond 2.5 a), which one lattice cannot follow: foreign grains have
    radial wavevectors and sit between the lattice directions of the nucleus. The threshold constant (4-9) is
    not derived.
44. **The constant, with a controlled source.** One isotropic spot in a noise-free static disc
    $\varepsilon_0(1-r/R)$ is enough to give polycrystals. For $\varepsilon_0=0.2$ and 0.3 ($g_2=1$) half of the
    runs are single at $R=7.7\xi$ and $7.0\xi$, as in the ramp. The constant is not universal: it moves with
    $g_2$ (4.9-9.5 $\xi$ for 1.3-0.7) and the preparation, and at $\varepsilon_0=0.1$ nearly all runs are single
    up to $11.5\xi$. A hexagon spot with up to 0.3 of isotropic admixture always gives a single crystal.
45. **The variable is $R\varepsilon_0$.** Over $\varepsilon_0=0.1$-$0.3$ (512 box for 0.1) the verdict follows
    $R\varepsilon_0^{p}$ with $p=1.0$ (0.9-1.1): half of the runs are single at $R=C\,k\xi^2=4C/\varepsilon_0$,
    $C=1.76$-$1.93$ for $g_2=1$ (1.2-1.4 for 1.3, 1.8-2.5 for 0.7). This corrects results 43-44 ($R/\xi$).
    $g_2$ does not enter the inner formation (order at $0.6R$) but the outer part and the healing. For the ramp
    it gives $v_c\approx4C\mu/\varepsilon_j^2$, independent of $\mu$ up to a logarithm (0.16-0.27; not yet tested).
46. **Ramp test.** With independent seeds in a 512 box the threshold speed is 0.110, 0.126, 0.112 for
    $\mu=10^{-3}$, $3\times10^{-4}$, $10^{-4}$ (intervals of about $\pm$35%): independent of the ramp rate, restoring
    the claim withdrawn in result 42. The static-disc constant does not carry over: half of the runs are single
    at $v\varepsilon_j^2/4\mu=0.8$-$1.2$, not 1.8, and the remaining drift is not explained.
47. **Not a Fresnel distance.** At fixed $\varepsilon_0=0.2$ the source radius (rms angular harmonic of the linear
    field) changes 2.8-fold between preparations and the half radius stays at 4.3-5.9 a: the exponent is 0.1-0.2,
    not 2. $R_{1/2}\varepsilon_0/4=1.5$-$2.1$ holds for all ten preparations, without a derivation.
48. **Why the ramp constant is smaller.** At $\mu=10^{-3}$, one spot and noise give the same constant (1.72 and 1.61
    in a static disc, 1.19 and 1.24 in a growing one), and noise after nucleation changes none of 144 verdicts.
    The growth of the disc lowers it; freezing the disc at nucleation restores part (1.40; paired 11 to 0).
49. **Form of the threshold law.** The three-wave amplitude equations contain no $k$ and allow only
    $R\sqrt{\varepsilon_0}=F(\varepsilon_0/g_2^2)$; the data exclude this. With a $g_2$-dependent ceiling the power of
    $k$ is 0.97 (0.81-1.22), so $R_{1/2}=k\xi^2h(\varepsilon_0/g_2^2)$ with
    $h$ weak ($\sim e^{0.19}$) (an effective form; results 50-51 replace the reading as a diffraction length). The disc radius acts only after nucleation (4a to 8a: 1 of 24
    single, 8a to 4a: 18), and erasing the field beyond 2.5 a at nucleation changes little: the seed of the
    polycrystal is inside the nucleus, not in the outer waves (corrects results 43-45).
50. **Planted nuclei.** Halving two of the three waves or turning one by 20 degrees changes nothing; a perfect but
    narrow hexagon still gives a polycrystal in a large disc. At fixed width the half radius goes as
    $1/\varepsilon_0$ and grows about linearly with the width: it is not a diffraction length $kw^2$. The wavenumber
    selected by the front is excluded too (cubic dispersion changed from -1 to 2 times, no effect).
51. **$k$ enters through the non-resonant harmonics.** With the waves at $|k|=0,\sqrt3,2$ damped, the verdicts for
    $g_2=0.7$-$1.4$ fall on one curve, $R_{1/2}\sqrt{\varepsilon_0}=F(\varepsilon_0/g_2^2)$ with $F=3.95, 3.47, 3.15\,a$ at
    0.1, 0.2, 0.4, and the low ceiling at $g_2>1$ disappears. The harmonics shorten the radius by
    $1-0.2g_2^2/k^4$. The $1/\varepsilon_0$ of result 45 is an effective exponent; without harmonics it is $-0.66$.
52. **Why about 12 $\xi$ (attempt, not a derivation).** If a foreign grain forms once the local growth during the wait
    for the lattice front, $\Lambda=\max\varepsilon(r)\int(1/v_f-1/4\sqrt\varepsilon)dr$, reaches a fixed value, the smooth
    discs $1-x$, $1-x^2$, $1-x^4$ at $\varepsilon_0=0.1$-$0.4$ all give $\Lambda=0.52$-$0.68$. Discs with sharp edges do not
    (0.9-1.0), the front positions measured directly do not support the picture, and $\Lambda$ is not derived.
    A weak outer shelf ($0.25\varepsilon_0$) of any width tested is harmless.
53. **Weak surround, nothing damped.** Core of $0.9a/\sqrt{\varepsilon_0}$ (alone 44 of 48 single), surround out to $3.8a/\sqrt{\varepsilon_0}$: 40 of 48 at
    $0.1\varepsilon_0$, 28 at $0.25\varepsilon_0$, 0 at $0.5\varepsilon_0$. Replaces the last sentence of result 52.
54. **No $k$-free limit (corrects 51).** With the corrected time step, damping the harmonics no longer collapses the verdicts (half values 4.13, 3.38,
    2.94 a for $g_2=0.7, 1, 1.4$), and the damped threshold depends on the width of the undamped ring: it disappears when the ring is
    narrowed to $||\mathbf k|-1|<0.33$. Without damping, $R_{1/2}\sqrt{\varepsilon_0}\approx2.23a/g_2$ at $\varepsilon_0/g_2^2=0.2$ from $g_2=1.4$ to 0.5, and it exceeds
    4.6 a at 0.35 (power $-0.87$, $-0.93$ to $-0.80$): $R\propto k/\varepsilon_0$ again. The ratio with / without harmonics is 0.63-0.76
    for $\varepsilon_0=0.1$-$0.4$; the misfit at 0.3 was an error of the fitted formula.
    Recomputed: threshold speeds 0.120, 0.150, 0.156 (46); constants 1.84 frozen, 1.41 growing (48; the growing disc with one spot is withdrawn);
    swap 36, 33, 0, 0 of 48 and power of $k$ 1.25 (1.13-1.41) (49).
55. **Ring waves only.** Keeping only $||\mathbf k|-1|<w$ (sharp masks), the threshold does not depend on $w$ (0.27-0.5) and depends weakly on $g_2$: half
    values 4.18, 3.86, 3.46 a for $g_2=0.5, 0.7, 1$ (full equation 4.00, 3.43, 2.22). Damping single sets at $g_2=1$ helps most for the lattice harmonics. (A first version
    of this result, with smooth masks, named waves 0.35-0.5 off the ring as the main cause; the mask edge was damping the ring. Withdrawn.)
56. **One-parameter theory.** After rescaling, the off-ring waves always appear multiplied by $\kappa=g_2^2/k^4$. Changing only the off-ring decay by $g_0^2/\kappa$ at a fixed
    ring value $g_0$ predicts the thresholds of the full equation at $g_2=\sqrt\kappa$ without a fit: within 5 % for $\sqrt\kappa=0.7$-1, 8-18 % low at 0.5, 24 % low at 1.4.
57. **Small-$g_2$ limit and other $\varepsilon_0/g_2^2$ (corrects 54).** The order had been measured above a fixed amplitude 0.15; with 0.15 $g_2$ the half value at $g_2=0.35$ is 4.41 a, not
    above 4.6 a, and equals that of the ring-only equation (4.40 a). Both extrapolate to the same $F$ (4.6 and 4.4 a at $\varepsilon_0/g_2^2=0.2$, 3.6 and 3.7 a at 0.4). The
    one-parameter theory holds at 0.1, 0.2 and 0.4 within 25 %. Time step (down to 0.125) and grid ($\pi/6$) do not change the counts.
58. **Mechanism: transient grains.** In the $k$-free amplitude equations of two lattices, foreign grains always form. Below $R\approx17\xi$ (4.7 a at $\varepsilon_0/g_2^2=0.2$; 4.8 at 0.4, 5.2 at 0.1)
    they shrink and vanish, above it they reach the rim. The threshold hardly depends on the initial amplitude or the strength ratio; its weak
    $\varepsilon_0/g_2^2$ dependence misses the measured $F(0.4)$ by 30 %. Full equation, $g_2=0.5$, 2.6 a: all 48 runs are polycrystals for a while, 47 end as single crystals.
    Rounding noise is excluded (double precision gives the same counts). *(2026-12-30: areas per grain were too small by a factor 2 and are corrected; thresholds unchanged.)*
59. **Damping of a foreign wave orders the thresholds.** Off-ring waves weaken the damping $|\sigma|$ of a wave at 30° on the perfect lattice (closed form to third order, exact by linearisation).
    Nine thresholds with $\kappa\le1$ follow $R_{1/2}=C a\sqrt{|\sigma|}/\varepsilon_0$, $C=3.05$, with 8 % scatter (28 % for $\propto\xi$); seven conditions of the separate map (script 44) give 0.86-1.25, mean 0.99.
    It fails for $\kappa>1$ (0.57-0.84). It gives the $\varepsilon_0/g_2^2$ dependence of $F$ and a ramp threshold speed that hardly depends on $\mu$, but twice too large.
60. **Box check.** Boxes 1.5-2 times wider change 2 of 240 verdicts.

## Layout

```
src/frt/sh.py          pseudo-spectral Swift-Hohenberg ramps, 5/7 defects, orientation length
scripts/17_sh_kibble_zurek.py      fig15, data/sh_kz_defects.csv, sh_kz_orientation_length.csv, sh_kz_exponents.csv (~15 min)
scripts/20_front_ramp.py           fig18, data/front_ramp.csv (~20 min on two cores; compares with script 17)
scripts/23_front_vs_mu.py          fig21, data/front_vs_mu.csv, front_vs_mu_summary.csv (~45 min on two cores; reuses script 20's cache)
scripts/27_front_strip.py          fig25, data/front_strip.csv (quasi-1D strip fronts)
scripts/27b_planar_front.py        data/planar_front.csv (planar fronts: seeded, from noise)
scripts/27c_seeded_circular_front.py fig25b, data/seeded_circular_front.csv (needs 27b's table and script 20's cache)
scripts/32_front_nucleus.py        fig30, data/front_nucleus*.csv (run, survey: ~1.5 h)
scripts/39_hexagon_front_speed.py  run  data/hexagon_front_speed.csv (planar hexagon fronts; ~2 min)
scripts/40_nucleus_threshold.py    run | (none: data/nucleus_threshold*.csv, fig37)  unseeded ramp nuclei, 576 runs; ~22 min
scripts/41_nucleus_mechanism.py    run | big | big512 | (none: data/nucleus_mechanism.csv, fig38)  g2 and noise scans, larger boxes; ~15 min + ~1.5 h
scripts/42_linear_spreading.py     run | (none: data/linear_spreading.csv, fig39)  linear mode of the cone, radial wavevector, foreign grains; ~2 min
scripts/43_spot_in_disc.py         run | weak | (none: data/spot_in_disc.csv, fig40)  one spot in a static disc, no noise; ~20 min each
scripts/44_spot_map.py             run | big | (none: data/spot_map.csv, fig41)  (eps0, g2) map with the order in time; ~30 min + ~20 min
scripts/45_ramp_fresnel_test.py    run | (none: data/ramp_fresnel_test.csv, fig42)  unseeded ramp at three ramp rates, 512 box; ~75 min
scripts/46_source_radius.py        run | (none: data/source_radius.csv)  source radius of the linear field for ten preparations; ~1 min
scripts/47_disc_to_ramp.py         run | (none: data/disc_to_ramp.csv, fig43; needs 44, 45, 46)  static disc to ramp, one change at a time; ~25 min
scripts/48_threshold_law.py        const | uni | cut | swap | (none: data/threshold_law.csv, fig44; needs 44, 47)  scaling test and what decides the verdict; ~45 min
scripts/49_seeded_asymmetry.py     run | width  planted nuclei with a controlled asymmetry and width; ~50 min
scripts/50_wavenumber_selection.py run  cubic dispersion changed near the ring; ~10 min
scripts/51_harmonics_off.py        run | (none: tables and fig45 for 49-51; data/harmonics_off.csv, planted_nuclei.csv, wavenumber_selection.csv; needs 48, 54)  ~40 min
scripts/52_front_lag.py            run | shelf | (none: data/disc_shapes.csv, fig46)  disc shapes and the front-lag rule, harmonics damped; ~25 min
scripts/53_weak_surround.py        run | (none: data/weak_surround.csv)  weak surround in the full equation; ~15 min
scripts/54_harmonic_correction.py  run | (none: data/harmonic_correction.csv, fig47; needs 53)  harmonics on and off against eps0; ~40 min
scripts/55_residual_k.py           run | (none: data/residual_k.csv; needs 51)  strength and window of the damping; ~10 min
scripts/56_small_g2.py             run | (none: data/small_g2.csv)  constant eps0/g2^2 down to g2 = 0.35; ~75 min
scripts/57_offring_waves.py        run | (none: data/offring_waves.csv, fig49; needs 48, 51, 55)  narrow rings, selective damping; ~50 min
scripts/59_one_parameter_theory.py run | (none: data/one_parameter_theory.csv, fig50; needs 48, 56, 57)  off-ring waves as one parameter; ~35 min
scripts/60_second_e_and_checks.py  run A|B|C|D | (none: data/second_e.csv, fig51)  other eps0/g2^2, small g2, checks of the method; ~3 h; needs gcc and pyfftw
scripts/61_transient_grains.py      run | (none: data/transient_grains.csv; needs 60)  order against time in the full equation; ~10 min
scripts/62_two_orientations.py      [--rerun]  (data/two_orientations.csv, data/foreign_area_tracks.csv, fig52; needs 61)  two lattices, amplitude equations; ~4 min
scripts/63_foreign_wave.py          data/foreign_wave.csv (coupling and damping of a foreign wave; seconds)
scripts/64_reanalysis.py            data/criterion.csv, extrapolation.csv (needs 60's cache; ~3 min)
scripts/65_snapshots.py             [seed]  cache/snapshots.npz for Fig. 1 of the paper (seed 27; ~30 s)
scripts/66_boundary_length.py       data/boundary_length.csv (needs 63, 64)
scripts/67_box_check.py             data/box_check.csv (~1.5 h)
paper/main.tex, refs.bib, main.pdf  manuscript (REVTeX 4.2); paper/figures/make_figures.py [1 ... 7] draws its figures; paper/check_numbers.py compares its tables with data/
src/c/sh_etd.c                     time stepper of script 60 (compiled on first use)
figures/   committed figures      data/   small result tables (CSV)      cache/   regenerable intermediates (git-ignored)
```

Script 17 (uniform ramp) and `src/frt/sh.py` are kept in both repositories: the transport runs use its patterns.
Several scripts read the cached runs of earlier ones; run them in the order of their numbers.

## Reproduce

```bash
pip install -r requirements.txt
cd scripts && python 44_spot_map.py run && python 44_spot_map.py
```

## Conventions

Critical wavenumber 1, lattice constant $a=4\pi/\sqrt3=7.255$, $\xi=2/\sqrt\varepsilon$. A run counts as a single crystal when the
sixfold orientation order over the pattern exceeds 0.95.
