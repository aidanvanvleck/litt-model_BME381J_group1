# Project context for Claude

Class project (biomedical optics course, UT Austin): a coupled light → heat →
damage model of laser interstitial thermal therapy (LITT) in brain. See
README.md for how to run everything; this file records the reasoning and
decisions behind the code.

## Hypothesis

A static model (optical properties fixed at native values) over-predicts the
1064 nm ablation size relative to a dynamic model in which optical properties
change with accumulated thermal damage.

History: started as a 980 vs 1064 nm comparison; narrowed to one wavelength
after class feedback; moved from 980 to 1064 nm because the validation data
(Cao et al. 2023 canines) are at 1064 nm.

## Course requirements this has to meet

- Use all six class methods (geometric/wave optics, optical properties, Mie,
  Monte Carlo, finite-difference heat, Arrhenius damage) or justify omitting one.
- Make at least one real change to modeling software. There was no class code;
  everything here was written for the project with AI assistance. The
  "real change" is the dynamic coupling (damage-dependent optical properties
  with Monte Carlo re-run during the ablation).
- Quantitative validation against published experimental data (Cao 2023).

## Key sources

- Cao et al., Front. Neurol. 2023 (PMC10588634): thermal properties
  (Table 1), canine laser settings (Table 2), human cases (Tables 3-4), probe
  temperatures (Fig. 4), lesion diameters (Fig. 6A). Their model used P1
  (diffusion), not Monte Carlo, with static optical properties; they list the
  static assumption as a limitation.
- Yaroslavsky et al., Phys. Med. Biol. 47:2059 (2002): native and coagulated
  optical properties of human brain. We use GREY matter: Cao's native 1064 nm
  values equal Yaroslavsky Table 1 grey matter. Coagulated values and 980 nm
  native values digitized from Fig. 3 with WebPlotDigitizer
  (YaroslavskyFigures/; about 2-4% reading error; native 1064 nm digitized
  values reproduce Table 1).
  Yaroslavsky's white-matter coagulated table row at 1064 nm contradicts its
  own Fig. 2(b); not used.
- Henriques 1947: Arrhenius parameters (A = 3.1e98 1/s, Ea = 6.28e5 J/mol).
  Cao lists Ea in J/(mol K), which is a units error.
- Cao's 980 nm native values do NOT match Yaroslavsky grey matter; kept
  separately as params.CAO2023_980_NATIVE, used only to reproduce Cao's 980 nm runs.

## Model decisions

- Units: SI everywhere; optical coefficients stored in cm^-1 in params.py and
  converted by params.optical_props(). Arrhenius uses kelvin.
- Geometry: axisymmetric (r, z) grid starting at the catheter outer wall.
  Grid.radial() is a 1D infinite-diffuser mode used only for development; it
  runs hotter than 2D (no end losses) and is not compared with data.
- Monte Carlo: own Numba implementation (MCML-style HG scattering, Russian
  roulette) with Woodcock tracking so properties can differ per voxel.
  Isotropic emission from the axis along the diffuser; matched refractive
  indices (no Fresnel yet). Coolant absorbs light; that energy is lost.
- Heat: explicit finite-volume Pennes bioheat. Catheter cooling is a fixed
  25 C boundary on the OUTER catheter wall (Cao puts it on the inner wall and
  conducts through polycarbonate of unreported thickness). Ours over-cools the
  first ~mm slightly; affects static and dynamic equally.
- Damage: two integrals, Omega_d (cell death, lesion = Omega_d >= 1) and
  Omega_opt (drives optical change; currently same parameters as cell death).
- Feedback: linear mixing by F = 1 - exp(-Omega_opt); g weighted by scattering.
- Monte Carlo update interval 10 s: 1D convergence study showed <= 10 s is
  within 0.04 mm of 2 s; 60 s biased the dynamic result toward static.
- Lesion metric: diameter = 2 x midplane radius where Omega_d = 1. Main runs stop at
  laser-off (cooldown_s = 0); Cao's MRI was ~10 min after laser-off, so a separate
  cooldown set (experiments/run_2d_cooldown.py) adds 600 s of post-laser damage.
- Canines 4 and 5 have identical settings, so their simulations are identical:
  5 distinct conditions, not 6, for any statistics.
- Canine 6 had a brief laser interruption at 120 s of 180 s; modeled as continuous.

## Verification and controls (all pass; python -m pytest -q tests/)

14 tests: MC energy balance and diffusion-theory agreement (about 2% median,
4-12 mm); heat vs analytic log steady state, perfusion exponential, 1D/2D
consistency, stability; Arrhenius constant-temperature timing; property
mixing; negative control (dynamic with coag == native) identical to static;
positive control (scattering x3) moves absorption toward the fiber.

## Results (2D, 1064 nm, six canines)

| Canine | Static (err) | Dynamic (err) | MRI | Temp RMS static -> dynamic |
|---|---|---|---|---|
| 1 | 15.01 (+2.59) | 13.19 (+0.77) | 12.42 | 3.9 -> 2.2 C |
| 2 | 16.94 (+2.15) | 14.42 (-0.37) | 14.79 | 4.7 -> 3.0 C |
| 3 | 17.67 (+1.79) | 14.85 (-1.03) | 15.88 | 5.7 -> 3.9 C |
| 4 | 18.46 (+2.53) | 15.33 (-0.60) | 15.93 | 6.7 -> 2.6 C |
| 5 | 18.46 (+3.17) | 15.33 (+0.04) | 15.29 | 6.8 -> 2.0 C |
| 6 | 20.50 (+3.46) | 16.66 (-0.38) | 17.04 | 5.7 -> 2.3 C |

- Mean absolute diameter error: static 2.62 mm, dynamic 0.53 mm, Cao's P1 model 0.52 mm.
- Dynamic < static in all 5 distinct settings (one-sided sign test p = 0.03).
- Static minus dynamic grows with delivered energy (about 1.1 mm per kJ, r = 0.98).
- Absorption centroid moves from about 5.5 to 2.5 mm from the axis.
- Static runs hot at 7.0 and 8.4 mm; dynamic tracks those probes. At 5.6 mm in
  canines 4-6, dynamic runs 2-6 C low late in the ablation.
- Dynamic peak temperatures 122-154 C next to the catheter: no vaporization or
  charring physics, the main limitation.

## Model variants: why each was run, and what it says about Cao (2026-12-04)

The variants test whether dynamic < static survives model changes; they were
not attempts to replicate Cao's P1 model. Only the g = 0 run targets Cao.
Static MAE is vs MRI; Cao's P1 model is 0.52 mm.

| Variant | Why we ran it | What it says about Cao |
|---|---|---|
| Headline: 10 min cooldown, coolant on, fixed 25 C wall | MRI was taken ~10 min after laser-off; lesions keep growing briefly | Static gets slightly worse (2.98 vs 2.62 mm), further from Cao |
| At laser-off (no cooldown) | Original setup, before cooldown was added | Static error 2.62 mm |
| Cooldown, coolant off (insulated wall) | Cao does not say whether coolant kept flowing after laser-off, so bracket it | Changes diameters by <= 0.05 mm |
| Convective wall, h = 3400 / 1700 W/m2K | Cao cools the inner wall through polycarbonate, not the tissue surface; h covers realistic cooling | Weaker cooling enlarges lesions: static worse (3.16 / 3.29 mm) |
| Convective wall, h = 850 / 250 | Lower bound, incl. the h = 250 fitted in an arXiv study | Ruled out by probe temperatures; static worse still |
| Vaporization, fixed wall / h = 1700 | Dynamic peak temperatures 122-154 C, so tissue near the catheter would boil | Static barely affected (2.97 / 3.23 mm) |
| Sensitivity sweep, 18 cases | Uncertainty in optical properties, optical-change kinetics, and Monte Carlo noise | Native-property cases ask "can plausible native values let static match MRI?" No: 2.02-2.51 mm |
| 980 nm | The original project question; Cao simulated 980 nm too | With Cao's 980 properties, shift is -0.43 mm, not Cao's -1.53 |
| Static with g = 0 (run_2d_cao_replication) | Direct test of why Cao's model fits | Reproduces Cao's diameters within 0.43 mm (vs 2.61 with Table 1 values) |

Why Cao's static model fits (see PROJECT_LOG 2026-12-04): Cao Fig. 2A fluence
falls ~47x from 0.1 to 4 mm off the catheter (by eye), implying mu_eff ~9-10
per cm; their Table 1 values give 3.05 (14x falloff). g = 0 gives 9.3 per cm,
close to coagulated grey matter (~10). So Cao's model deposits light like
coagulated tissue. g = 0 overshoots Cao's 980 nm shift (-2.55 vs -1.53 mm), so
it is not necessarily their implementation. Probe check of g = 0: not yet run.

## Open items

1. DONE (2026-12-01): Yaroslavsky Fig. 3 digitized; coagulated 1064 nm now
   1.34/196/0.88 per cm (was 1.4/190/0.88 by eye). Dynamic diameters moved
   <= 0.02 mm; pre-digitization runs kept in results/pre_digitization/.
2. Sensitivity sweep of the optical-change kinetics (params.ARRHENIUS_OPTICAL).
3. DONE (2026-12-03): 600 s cooldown after laser-off, coolant on (wall at 25 C) and
   off (insulated wall; Cao does not say). Lesions plateau 25-50 s after laser-off, so
   the exact MRI time does not matter, and coolant on vs off differs by <= 0.05 mm.
   Mean |error| vs MRI: static 2.62 -> 2.98 mm, dynamic 0.53 -> 0.48 mm (coolant on);
   dynamic < static in all 6. Results in results/cooldown/.
4. DONE (2026-12-03): convective wall (h_wall) swept 250-3400 W/m2K plus the fixed
   25 C wall. Dynamic < static in 6/6 at every h. Probes rule out h <= ~850; fixed
   wall and h = 1700-3400 are indistinguishable. Dynamic MAE 0.48 (fixed) to 0.84
   (h = 1700) mm. Headline stays the fixed wall; the sweep is the sensitivity.
5. DONE (2026-12-03): vaporization (latent-heat sink, irreversible) added as an
   option; charring reported as dried-out volume, not modeled. Dynamic < static 6/6
   with and without it. Dynamic MAE 0.48 -> 0.95 mm (fixed wall), bias +0.16 -> -0.79;
   probe fit worsens, so treat no-vapor / vapor as a bracket. Water content 0.80 needs a source.
6. DONE (2026-12-03): Fresnel (source_optics.py): wall R 3.7% isotropic average, net
   loss 0.09-0.17% -> matched indices justified. Mie (mie.py): two-population fit to
   Yaroslavsky spectra; coagulation = ~3.5-4.5x more scattering structure, sizes
   ~unchanged; size-only and index-only cannot fit. All six course methods now used.
7. DONE (2026-12-03): 980 nm comparison (simulation only). 980 lesions are
   0.40 (static) / 0.44 (dynamic) mm smaller than 1064, mostly from higher coolant
   absorption (8.6% vs 2.8%); static - dynamic gap unchanged (2.86 vs 2.82 mm, 6/6).
   Cao's 980 properties give the same shift, so Cao's -1.53 mm is not reproduced.
8. DONE (2026-12-03): WATER_MU_A checked. 980 nm 0.45 vs H&Q 0.449 (975 nm) /
   Segelstein 0.437; 1064 nm 0.14 vs Segelstein 0.151 (H&Q has no 1064 point and
   interpolation across the 1060 nm minimum is invalid). Values kept; effect ~0.015 mm.

## Working conventions

- Run everything from the project root with `python -m ...`.
- Experiments save .npz to results/; analysis scripts only load and plot.
- User is on Windows PowerShell (no `source`; use .venv\Scripts\Activate.ps1
  if a venv is wanted). Global Python 3.11 has all dependencies.
- Keep the shared figure style in analysis/style.py.
