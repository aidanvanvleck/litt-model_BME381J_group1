# Project log

Running record of model changes and the results they produced, newest first.
Each entry: what changed (files), why, the result, and where the outputs are.
Background and decisions live in LITT_Project_Overview.md; how to run things
is in README.md.

---

## 2026-12-07 — Git repository and README rewrite (for the report appendix)

**Why.** The report needs the code; a public GitHub link lets the instructor
browse it. The README's hypothesis, results and TODO sections were stale.

**Changes.**
- `git init` (branch `main`), first commit. No model code changed.
- `.gitignore`: excludes simulation output (`results/**/*.npz`, ~490 MB,
  regenerable), logs, `.venv/`, `ToDo.txt`, and images extracted from the
  papers (`cao_figures/`, `results/validation/source_figures/`,
  `YaroslavskyFigures/*.png`). Digitized CSV/JSON data are kept.
- `README.md` rewritten: hypothesis, headline results table, model and
  course-method table, boundary conditions, verification, setup, commands to
  reproduce every result, layout, data sources, assumptions and limitations.
- Tests: 23/23 pass.

---

## 2026-12-04 — Proposed-experiment slide figure

**Changes.** New `analysis/plot_detector_slide.py` -> `results/figures/fig_detector_slide.png`:
predicted fluence rate at a probe 10 mm from the axis (midplane), % of its
laser-on value, canines 1 and 6, dynamic vs static. Headline runs; no new runs.
Steps are the 10 s Monte Carlo updates. Dynamic falls to 6% (canine 1) and 1%
(canine 6) by laser-off, most of the drop within 30 s; static stays at 100%.

## 2026-12-04 — Robustness slide figure

**Changes.** New `analysis/plot_robustness_slide.py` -> `results/figures/fig_robustness_slide.png`:
one row per model variant, static vs dynamic MAE vs MRI (sensitivity sweep as
ranges, h = 850 / 250 faded as ruled out by probes), count of dynamic < static
per row; 980 nm in a footnote (no MRI). Same sources as summary_tables.py;
no new runs, numbers as in the robustness table.
Footnote revised (980 nm removed, not in the talk); it now gives the probe
evidence against weak cooling. Mean probe error, dynamic model (static in
brackets): fixed wall +0.2 C (+4.4); h 3400 +0.4 (+4.8); 1700 +0.9 (+5.2);
850 +1.9 (+5.7); 250 +4.4 (+6.9). Mean RMS: 2.7, 2.5, 2.5, 3.3, 6.4 C (dynamic).
h = 250 is clearly excluded; h = 850 fits worse but "disfavored" is the
fairer word.

## 2026-12-04 — Probe-temperature slide figure and per-probe numbers

**Changes.** New `analysis/plot_probe_slide.py` -> `results/figures/fig_probe_slide.png`
(A: canine 4 model vs MR thermometry; B: mean model - measured error per probe,
all six canines, range whiskers). Headline runs; thermometry covers laser-on only,
so cooldown does not affect this comparison. No new runs.

**Results** (model - MR thermometry, mean over six canines; RMS in brackets)
| Probe | Static | Dynamic |
|---|---|---|
| 5.6 mm | +1.4 C (3.4) | -1.4 C (3.6) |
| 7.0 mm | +5.7 C (6.1) | +0.6 C (2.3) |
| 8.4 mm | +5.8 C (6.5) | +1.3 C (1.7) |
- Overall RMS per canine: static 3.9-6.8 C, dynamic 2.0-3.9 C; dynamic lower in 6/6.
- At 5.6 mm the dynamic model is no better than static (RMS higher in 4/6
  canines): it runs low, most in canine 3 (-2.8 C mean). 5.6 mm lies inside the
  lesion, where Cao note PRF thermometry is affected by tissue changes.

## 2026-12-04 — Mechanism figure for the presentation

**Why.** The outline's slide 6 figure (fig_2d_canine4_map) is a static-only
temperature map and does not show the mechanism.

**Changes.** New `analysis/plot_mechanism.py` -> `results/figures/fig_mechanism.png`
(canine 4 headline run, midplane): A absorbed power vs radius, static vs
dynamic, coagulated shell shaded; B absorption centroid vs time; C maximum
temperature vs radius with lesion edges. No new runs.

**Numbers (canine 4).** Tissue absorbs ~97% of the light in both models
(coolant 2.4% static, 3.1% dynamic). Centroid 5.4 -> 2.4 mm, most of the shift
in the first 30 s. Inside ~3.3 mm the dynamic model absorbs more (~4x at the
wall); outside the shell (~8 mm) ~50-100x less. Peak temperature 105 -> 153 C;
curves cross near 4.8 mm, dynamic cooler beyond. Lesion radius 9.5 -> 8.0 mm.

## 2026-12-04 — Equilibrium (null) test added to the heat solver

**Why.** Other class groups show a basic "fixed boundary, no change" check; we
only had stronger analytic checks. Cheap to add, and easy to present.

**Changes.** `tests/test_heat_damage.py::test_equilibrium_stays_put`: 2D grid,
tissue, catheter wall and outer boundaries all at 37 C, no light, perfusion on,
300 s. Temperature must stay at 37 C everywhere.

**Result.** Passes: maximum change < 1e-9 C. 23/23 tests pass.

## 2026-12-04 — Why Cao's static P1 model matches MRI: replication check

**Why.** Expected criticism: "your static model fails, so why did Cao's static
P1 model match MRI (0.52 mm)?" The robustness variants were not designed to
replicate Cao; this is the direct test.

**Changes**
- New: `experiments/run_2d_cao_replication.py` -> `results/cao_replication.npz`.
  Static, all six canines, Table 1 native properties vs g = 0 (scattering
  without the (1 - g) reduction), at laser-off and after 600 s cooldown.
- Reran `experiments/run_2d_scattering_diagnostic.py` (output below).

**Results**
- Cao Fig. 2A fluence (by eye) falls ~47x from 0.1 to 4 mm off the catheter.
  Our MC with Cao's own Table 1 values falls 14x (mu_eff 3.05 per cm); with
  g = 0, 112x (mu_eff 9.3). Cao's published profile is inconsistent with their
  stated properties and implies an effective attenuation near 9-10 per cm.
  Coagulated grey matter has mu_eff ~10 per cm.
- Static diameters vs Cao's P1 diameters (mean |difference|): Table 1 2.61 mm
  (laser-off); g = 0 0.79 mm (laser-off), 0.43 mm (after cooldown).
  vs MRI: g = 0 static 0.96 / 0.79 mm; Table 1 static 2.62 / 2.98; dynamic 0.53 / 0.48.
- 980 nm check (Cao's 980 values, g = 0.95 -> mu_eff 14.6 with g = 0): 980 -
  1064 shift -2.55 mm (g = 0) vs Cao -1.53 vs -0.43 with the reduction.
  Right direction and size class, overshoots.
- Interpretation: Cao's static model matches MRI because its light is
  deposited much closer to the catheter than their stated properties imply,
  i.e. it effectively has the light distribution of coagulated tissue. g = 0
  is one way to get that; it reproduces their 1064 diameters within ~0.4 mm
  but overshoots their 980 shift, so it is not their exact implementation.
  We cannot identify the cause without their code.

## 2026-12-03 — Report tables: robustness summary and detector prediction

**Why.** The report outline needs one robustness table and a number for the
proposed confirming experiment. No model changes, no new runs.

**Changes**
- New: `analysis/summary_tables.py` -> `results/summary_robustness.csv`,
  `results/summary_detector.csv`. Built from saved .npz results only.

**Results: robustness** (mean |error| vs MRI, mm; 6 canines unless noted)
- Dynamic < static in every variant: 6/6 (laser-off, cooldown on/off, all four
  wall h, both vaporization runs, 980 nm) and 5/5 in all 19 sensitivity runs.
  Smallest single-canine gap anywhere: 0.68 mm (h = 250, ruled out by probes);
  1.03 mm in the sensitivity sweep; >= 1.53 mm in every plausible variant.
- Dynamic MAE 0.48 (headline) to 1.00 across plausible variants (h >= 1700,
  vaporization on/off); static 2.97-3.29.

**Results: proposed experiment** (virtual detector, midplane, 10 mm from the axis)
- Static: fluence rate constant (0.66-0.88 W/cm^2).
- Dynamic: falls to 1-6% of its starting value by laser-off (x0.06 canine 1,
  x0.01 canine 6), half gone 20-30 s after laser-on. The coagulated shell
  (mu_eff ~10 vs ~3 per cm native) blocks the light. A 17-80x drop is a
  large, direct test of the mechanism with an isotropic fluence probe.
- Caveat: single-voxel Monte Carlo tally; the late, small values are noisier
  than the early ones, but the drop is far larger than the noise.

**Shared project doc updated** (rev 42):
abstracts (robustness sentence, vaporization bracket as main limitation; 244 /
266 words), methods table (all six methods done), 22 tests, robustness and
detector tables, later-Dec-3 change log, limitations, open items, and the
presentation and report outlines. This closes the deferred doc/abstract update.

## 2026-12-03 — Coolant water absorption checked (open item 8)

**Why.** WATER_MU_A was marked approximate, and the 980 nm comparison showed
it drives most of the 980 vs 1064 nm shift.

**Method.** Tabulated imaginary index k for liquid water at 25 C (Hale &
Querry 1973; Segelstein 1981, from refractiveindex.info), mu_a = 4 pi k / lambda.

**Results** (cm^-1)
| | params | Hale & Querry 1973 | Segelstein 1981 |
|---|---|---|---|
| 980 nm | 0.45 | 0.449 at 975 nm; 0.43 interpolated | 0.437 |
| 1064 nm | 0.14 | no point (1000 -> 1200 nm); interpolation gives 0.51-0.58, invalid | 0.151 |
- Both values agree with the reference data (980 within 3%, 1064 within 8%).
- H&Q's 25 nm (then 200 nm) grid cannot resolve 1064 nm: it falls in the
  absorption minimum between the 970 and 1200 nm water bands. Cite
  Segelstein 1981 for 1064 nm and H&Q (or both) for 980 nm.
- 980 nm sits on the 970 nm band peak: 0.426 at 984 nm, so a few nm of laser
  tolerance changes coolant absorption by ~5%.
- Effect of using Segelstein's 0.151 at 1064 nm: coolant absorption ~2.8% ->
  ~3.0% of launched power. Scaling from the 980 run (5.8 points of coolant
  absorption -> ~0.4 mm), that is ~0.015 mm: no rerun needed. Values kept, so
  all earlier results stand; params.py comment documents the sources.

## 2026-12-03 — 980 nm comparison (open item 7)

**Why.** The project began as a 980 vs 1064 nm comparison, and Cao2023 also
simulated every canine at 980 nm (lesions 1.2-2.0 mm smaller than their 1064 nm
models). Questions: does the static-vs-dynamic result hold at 980 nm, and is
Cao's 980 nm shift caused by the wavelength or by their property choice?
Simulation only: all canines were treated at 1064 nm, so no 980 nm MRI exists.

**Changes**
- New: `experiments/run_2d_980.py` -> `results/wl980/<canine>.npz` (log
  `results/wl980_run.log`); `analysis/plot_2d_980.py` -> `fig_2d_980.png`.
- Same protocol as the 1064 baseline (600 s cooldown, coolant on, 300k photons,
  MC every 10 s). Three runs per canine: Yaroslavsky static, Yaroslavsky
  dynamic, static with Cao's 980 nm native values (0.9/78/0.95 per cm).
  No model code changed.

**Results** (diameters in mm, mean over six canines)
- 980 - 1064 nm shift: static -0.40 (-0.25 to -0.56), dynamic -0.44
  (-0.31 to -0.58). Cao2023 models: -1.53 (-1.15 to -1.97).
- Static with Cao's 980 nm properties: -0.43 vs our 1064 static, almost the
  same as with Yaroslavsky's 980 values. Higher mu_a (0.9) is offset by lower
  mu_s' (78 x 0.05 = 3.9 vs 6.0 per cm). So in our model Cao's property choice
  does NOT explain their larger shift; it must come from something else in
  their model (not reported in enough detail to say what).
- Why 980 is only slightly smaller here: Yaroslavsky grey matter is nearly the
  same at 980 and 1064 nm (mu_a 0.51 vs 0.50 native, 1.35 vs 1.34 coagulated).
  The difference is the coolant: it absorbs 8.6% of launched light at 980 nm
  vs 2.8% at 1064 nm (10.9% vs 3.6% at the end of dynamic runs), so less
  power reaches tissue.
- Static - dynamic gap: 2.82 (1064) vs 2.86 (980); dynamic < static 6/6 at
  980 nm. The hypothesis result does not depend on wavelength.
- Caveat: WATER_MU_A[980] = 0.45 per cm drives most of the shift; item 8
  (Hale & Querry check) now matters more for this comparison.

## 2026-12-03 — Fresnel losses and Mie analysis (open item 6; course methods)

**Why.** Cover the last two course methods: geometric/wave optics (Fresnel at
the catheter) and Mie theory. Neither changes the simulation inputs; both are
quantitative checks of assumptions.

**Changes**
- `litt_model/source_optics.py`: full unpolarized Fresnel (s and p, total
  internal reflection), single-pass stack transmission, isotropic-emission
  average (rays from the axis are meridional, so coaxial interfaces act like a
  planar stack), and `net_power_factor()` = 1 - R_avg * p_coolant (reflected
  light stays in the catheter; only the coolant's share of an extra pass is lost).
- `litt_model/mie.py`: two-population sphere model (small, sigma 0.1; large,
  sigma 0.4; n_m = 1.35), fit to the digitized Yaroslavsky Fig. 3 mu_s(lambda)
  and g(lambda), 500-1100 nm; coagulation hypotheses size / index / amount / free.
  Requires `miepython` (added to requirements.txt; installed).
- `litt_model/monte_carlo.py`: matched-index note now cites the Fresnel result.
- New: `experiments/run_mie_fit.py`, `analysis/plot_mie.py`,
  `tests/test_optics.py` (Fresnel limits and TIR, stack product, small loss;
  Mie Rayleigh limit g -> 0 and lambda^-4, narrow population = single sphere).
  22/22 tests pass.

**Results: Fresnel** (water 1.33 -> polycarbonate 1.58 -> tissue 1.37)
- Wall reflectance 1.24% at normal incidence, 3.68% averaged over isotropic
  emission; no total internal reflection on the way out.
- Net loss of launched power 0.09-0.17% (coolant absorbs 2.4-4.6% per pass):
  the matched-index Monte Carlo is justified; not applied.
- Refraction makes rays slightly more radial in tissue (mean radial cosine
  0.785 -> 0.804); not modeled.

**Results: Mie** (scatterer index 1.46; 1.42 and 1.50 give the same picture)
- One population cannot fit (g rises with lambda in the data, falls in Mie):
  rms mu_s 19%. Two populations fit native: rms mu_s 4.6%, g 0.0024;
  small ~0.33 um, large ~3 um (2-5 um depending on assumed index).
- Coagulation hypotheses (rms mu_s / g against Fig. 3(b)):
  size only 125% / 0.025 (fails); index only 113% / 0.011 (fails: large
  scatterers saturate, so contrast barely raises mu_s while g collapses);
  amount only x3.50: 8.0% / 0.024 (mu_s right, g stays native);
  free: 8.1% / 0.006 (small volume x4.5, large x3.4, sizes x1.04-1.11).
- Interpretation: coagulation is consistent with ~3.5-4.5x more scattering
  structure at about the same size scale, with the small-scale share growing
  most (which lowers g). Effective parameters, not organelle sizes.
- The data show a coagulated mu_s plateau at 500-700 nm the smooth fits miss.

**Outputs:** `results/mie/mie_fits.npz`, `results/figures/fig_mie.png`.

---

## 2026-12-03 — Vaporization of tissue water (open item 5; charring reported only)

**Why.** Dynamic runs reached 154-195 C beside the catheter; boiling the water
in the >100 C region would take 13-65% of the delivered energy, a first-order
sink. Cao discusses vaporization/desiccation only as a source of MR
thermometry error, not in their model.

**Changes**
- `litt_model/params.py`: `T_VAP_C` = 100 C, `LATENT_HEAT_WATER` = 2.26e6 J/kg,
  `WATER_FRACTION_GREY` = 0.80 (APPROXIMATE, needs a source).
- `litt_model/heat.py`: `latent_capacity()`, `apply_vaporization()`: enthalpy
  correction after each step; a cell above 100 C with water left spends the
  excess on boiling and holds at 100 C; irreversible (steam escapes, no
  condensation). Dry tissue keeps native rho, c, k.
- `litt_model/simulate.py`: `vaporization=False` (default) / `water_fraction`;
  saves `vapor_frac`, `vapor_energy_J`, `dried_volume_mm3` (char-risk volume).
- Tests: exact plateau time rho w L V / P, energy conservation, irreversibility;
  1D run caps temperature. 18/18 pass. Default (off) reproduces earlier runs
  bit for bit.
- New: `experiments/run_2d_vapor.py`, `analysis/plot_2d_vapor.py`.
  Fixed 25 C wall and h = 1700, static and dynamic, 600 s cooldown.

**Results** (six canines; no vaporization -> vaporization)

| Wall | Model | Diameter MAE (mm) | Bias (mm) | Probe RMS all / 5.6 mm (C) | Peak (C) |
|---|---|---|---|---|---|
| Fixed 25 C | Static | 2.98 -> 2.97 | +2.98 -> +2.97 | 5.6 / 3.4 -> 5.6 / 3.4 | 109 -> 100 |
| Fixed 25 C | Dynamic | 0.48 -> 0.95 | +0.16 -> -0.79 | 2.7 / 3.6 -> 4.2 / 6.4 | 154 -> 138 |
| h = 1700 | Static | 3.29 -> 3.23 | +3.29 -> +3.23 | 6.2 / 4.2 -> 6.1 / 4.0 | 122 -> 100 |
| h = 1700 | Dynamic | 0.84 -> 1.00 | +0.75 -> -0.89 | 2.5 / 3.3 -> 4.5 / 6.9 | 195 -> 169 |

- Dynamic < static in 6/6 for both walls; the gap widens (static barely boils:
  0-3% of delivered energy; dynamic boils 4-14% fixed wall, 10-21% at h = 1700).
- Dynamic lesions shrink 0.4-1.5 mm (fixed wall) and now under-predict in 5/6.
- The dynamic probe fit gets clearly worse (5.6 mm: 3.6 -> 6.4 C), so a full,
  local, irreversible latent-heat sink over-cools. Reality is likely between
  the two runs: steam carries heat outward and recondenses in cooler tissue,
  which this model drops. Report no-vaporization and vaporization as a bracket:
  dynamic MAE 0.48-0.95 mm (fixed wall), static 2.97-2.98 mm.
- Charring (reported, not modeled): dried-out volume, all water boiled, is
  25-192 mm^3 in dynamic runs (fixed wall), 70-277 mm^3 at h = 1700, and 0 in
  every static run. Dried cells still heat past 100 C (dynamic peak 138 C).

**Outputs:** `results/vapor/`, `results/figures/fig_2d_vapor.png`.

**Open:** source for grey-matter water content; optional vapor-transport
(condensation) refinement; dry-tissue k and c.

---

## 2026-12-03 — Catheter wall cooling (open item 4)

**Why.** The main runs hold the catheter's outer wall at exactly 25 C, but the
coolant sits behind a polycarbonate wall of unreported thickness, so the real
outer wall is warmer. Wall resistance dominates over the coolant flow, so one
parameter (h) captures it. Polycarbonate k = 0.341 W/(m K) is Cao Table 1.

**Changes**
- `litt_model/heat.py`: `HeatSolver(h_wall=...)` convective (Robin) wall as a
  series resistance; `wall_h_from_thickness()` helper. `None` keeps the fixed 25 C.
- `litt_model/simulate.py`: `h_wall` argument.
- `tests/test_heat_damage.py`: analytic steady state with wall resistance
  (log profile plus wall temperature jump). 16/16 pass. `h_wall=None`
  reproduces the cooldown runs bit for bit.
- New: `experiments/run_2d_wall.py`, `analysis/plot_2d_wall.py`.
- h = 250 (fitted value from an MR-thermometry-validated 1064 nm model,
  arXiv 2204.07502), 850, 1700, 3400 W/(m^2 K) (~0.4, 0.2, 0.1 mm wall), and
  fixed 25 C (h = inf). All with 600 s cooldown, coolant on.

**Results** (six canines; mean |error| vs MRI mm; probe RMS at 5.6 mm, C)

| h | Static MAE | Dynamic MAE | Probe 5.6 mm static/dynamic | Dynamic peak C |
|---|---|---|---|---|
| 250 | 3.92 | 2.51 | 7.0 / 9.3 | 320 |
| 850 | 3.49 | 1.31 | 5.0 / 4.6 | 229 |
| 1700 | 3.29 | 0.84 | 4.2 / 3.3 | 195 |
| 3400 | 3.16 | 0.60 | 3.8 / 3.3 | 176 |
| fixed 25 C | 2.98 | 0.48 | 3.4 / 3.6 | 154 |

- Dynamic < static in 6/6 at every h; the dynamic model is closer to MRI at
  every h. The hypothesis does not depend on the wall.
- Weaker cooling enlarges both lesions. The dynamic model's absolute accuracy
  depends on h: its bias goes from +0.16 mm (fixed) to +0.37 (3400), +0.75
  (1700), +1.31 (850), +2.51 mm (250).
- Probe temperatures rule out weak cooling: at h = 250 dynamic probe error
  is 9.3 C. Probes cannot separate 1700, 3400 and fixed (3.3, 3.3, 3.6 C at
  5.6 mm; overall dynamic 2.5, 2.5, 2.7 C), so h is only bounded to >= ~1700.
- The fitted h = 250 from the other study does not transfer to this catheter.
- Dynamic peak temperatures rise (154 -> 176-195 C at h = 3400-1700),
  making the missing vaporization physics a larger limitation.

**Outputs:** `results/wall/`, `results/figures/fig_2d_wall.png`.

**Deferred:** the class doc and abstract still quote the fixed-wall numbers; add the
wall sweep to the doc's results/limitations and a robustness phrase to the abstract later.

---

## 2026-12-03 — Cooldown after laser-off (open item 3)

**Why.** Cao's MRI was taken ~10 min after laser-off, but our runs stopped at
laser-off, so post-laser damage was not counted. Cao does not say whether the
coolant kept flowing afterwards, so we bracket it.

**Changes**
- `litt_model/heat.py`: `step(..., wall_insulated=False)`; True = zero-flux
  catheter wall (coolant stopped).
- `litt_model/simulate.py`: new `cooldown_coolant=True` argument; after
  laser-off, False switches the wall to insulated. During the laser the wall is
  always 25 C.
- `tests/test_simulate.py`: new test (lesion never shrinks after laser-off,
  tissue cools, coolant-off is hotter and at least as large). 15/15 pass.
- Checked: `cooldown_s = 0` reproduces the canine 1 results bit for bit.
- New: `experiments/run_2d_cooldown.py`, `analysis/plot_2d_cooldown.py`.

**Results** (six canines, 1064 nm, 600 s cooldown; mean |predicted - MRI|, mm)

| | Laser-off | 10 min, coolant on | 10 min, coolant off |
|---|---|---|---|
| Static | 2.62 | 2.98 | 2.99 |
| Dynamic | 0.53 | 0.48 | 0.50 |
| Dynamic < static | 6/6 | 6/6 | 6/6 |

- Lesions grow 0.2-0.6 mm after laser-off and reach 95% of that growth
  25-50 s after laser-off, so the exact MRI time does not matter.
- Coolant on vs off differs by <= 0.05 mm: the unknown protocol does not matter.
- Dynamic errors after cooldown (coolant on): +1.23, -0.13, -0.83, +0.01,
  +0.65, +0.03 mm (canines 1-6), mixed in sign, where at laser-off they were
  mostly negative.

**Outputs:** `results/cooldown/`, `results/figures/fig_2d_cooldown_errors.png`,
`fig_2d_cooldown_growth.png`.

---

## 2026-12-01 — Sensitivity sweep (open item 2)

**Why.** Test whether dynamic < static and the accuracy gain survive
plausible changes in the inputs.

**Changes**
- New: `experiments/run_sensitivity.py`, `analysis/plot_sensitivity.py`.
  One-at-a-time around baseline, 5 distinct canine settings (canine 5 = 4),
  laser-off (no cooldown), seed 1.
- Ranges: coagulated mu_a +/-15%, mu_s +/-10%, g +/-0.03; native mu_a +/-40%,
  mu_s +/-10%, g +/-0.02 (PROVISIONAL, read by eye from Yar2002 Fig. 3 error
  bars); A_opt x0.01, 0.1, 10, 100; seeds 2 and 3.

**Results** (5 canines; baseline dynamic MAE 0.63 mm, static 2.50 mm)
- Dynamic < static in 5/5 for all 18 perturbed cases; smallest gap 1.03 mm
  (native mu_a -40%).
- Dynamic MAE 0.42-0.89 mm across cases; static 2.02-2.51 mm.
- Most sensitive: coagulated g (0.42-0.89 mm), then native mu_a.
- Kinetics barely matter: A_opt x0.01 to x100 gives 0.54-0.72 mm.
- Seed noise ~0.01 mm.

**Outputs:** `results/sensitivity/` (incl. `summary.csv`),
`results/figures/fig_sensitivity.png`.

**Still to do:** digitize the 1064 nm error bars and replace the provisional
ranges (only changed cases re-run).

---

## 2026-12-01 — Digitized Yaroslavsky Fig. 3 (open item 1)

**Why.** Coagulated and 980 nm values had been read by eye (+/-10%).

**Changes**
- `YaroslavskyFigures/`: WebPlotDigitizer CSV + JSON for Fig. 3(a) native and
  3(b) coagulated grey matter (axes in mm^-1).
- `litt_model/params.py` (cm^-1): 1064 coagulated 1.4/190/0.88 ->
  1.34/196/0.88; 980 native 0.6/60/0.90 -> 0.51/60/0.90; 980 coagulated
  1.3/200/0.88 -> 1.35/206/0.88. 1064 native kept at Table 1 (0.5/57/0.90);
  digitized native (0.55/56/0.904) agrees.

**Results:** 14/14 tests pass. Six-canine rerun: dynamic diameters moved
<= 0.02 mm, static unchanged; MAE static 2.62, dynamic 0.53 mm.

**Outputs:** `results/dynamic_2d_canine*.npz` (old runs in
`results/pre_digitization/`).
