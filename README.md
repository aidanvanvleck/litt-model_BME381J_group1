# LITT coupled light–heat–damage model with damage-dependent optics

A simulation of laser interstitial thermal therapy (LITT) in brain at 1064 nm,
built for a graduate biomedical optics course project (BME 381J, UT Austin).
It couples Monte Carlo photon transport, Pennes bioheat conduction and
Arrhenius thermal damage, and compares two versions of the model against the
in vivo canine ablations of Cao et al. (2023).

## Hypothesis

A **static** model, in which tissue keeps its native optical properties for the
whole ablation, over-predicts the lesion diameter relative to a **dynamic**
model, in which each voxel's optical properties shift from native toward
coagulated values as thermal damage accumulates.

## Main results (six canines, 1064 nm)

| | Static | Dynamic |
|---|---|---|
| Lesion diameter, mean absolute error vs MRI | 2.98 mm | **0.48 mm** |
| Mean bias vs MRI | +2.98 mm | +0.16 mm |
| Closer to MRI than the other model | 0 / 6 | **6 / 6** (sign test, 5 distinct settings, p = 0.03) |
| MR thermometry, mean error at 5.6 / 7.0 / 8.4 mm | +1.4 / +5.7 / +5.8 °C | −1.4 / +0.6 / +1.3 °C |

- **Mechanism:** coagulated grey matter scatters 3.4× and absorbs 2.7× more than
  native tissue. The coagulated shell absorbs the light close to the cooled
  catheter (absorption centroid 5.4 → 2.4 mm), so less heat reaches the lesion
  edge.
- **The static − dynamic gap grows with delivered energy** (about 1.1 mm per kJ,
  r = 0.99).
- **Robustness:** dynamic < static in every canine under every variant tested:
  lesion measured at laser-off or after a 10 min cooldown, coolant on or off
  after laser-off, convective catheter wall, tissue water vaporization, ±1 SD
  optical properties, and optical-change kinetics ×0.01 to ×100.
- **Main limitation:** vaporization. Modeling it as a local heat sink raises
  the dynamic error to 0.95 mm (static 2.97 mm); steam transport and charring
  are not modeled.

## Model

| Step | Method (course topic) | Code |
|---|---|---|
| Light | Monte Carlo photon transport: photon packets (MCML-style weights, Henyey–Greenstein, Russian roulette), Woodcock tracking on a voxelized axisymmetric (r, z) grid, cylindrical diffusing source | [`litt_model/monte_carlo.py`](litt_model/monte_carlo.py) |
| Heat | Pennes bioheat equation, explicit finite difference (finite-volume form) | [`litt_model/heat.py`](litt_model/heat.py) |
| Damage | Arrhenius integrals, Henriques parameters: Ω_d (cell death, lesion edge at Ω_d = 1) and Ω_opt (optical change) | [`litt_model/damage.py`](litt_model/damage.py) |
| Optical properties | Yaroslavsky et al. (2002) native and coagulated grey matter, mixed by the coagulated fraction F = 1 − exp(−Ω_opt) | [`litt_model/properties.py`](litt_model/properties.py), [`litt_model/params.py`](litt_model/params.py) |
| Coupled loop | Static: Monte Carlo once. Dynamic: Monte Carlo re-run every 10 s with updated properties | [`litt_model/simulate.py`](litt_model/simulate.py) |
| Mie theory (check) | Two-population Mie fit to Yaroslavsky's spectra: coagulation ≈ 3.5–4.5× more scattering material at about the same size | [`litt_model/mie.py`](litt_model/mie.py) |
| Geometric/wave optics (check) | Fresnel losses at the coolant–catheter–tissue interfaces: net 0.09–0.17% of launched power, so matched indices are justified | [`litt_model/source_optics.py`](litt_model/source_optics.py) |

**Boundary and initial conditions:** tissue starts at 37 °C; the outer
boundaries (r = 30 mm, z = ±30 mm) are held at 37 °C; the catheter wall is held
at the coolant temperature, 25 °C. After laser-off the simulation continues for
600 s (coolant on) before the lesion is measured, matching the timing of Cao's
MRI.

Every constant, with its source, is in [`litt_model/params.py`](litt_model/params.py).
Units are SI throughout (optical coefficients are stored in cm⁻¹ and converted).

## Verification

`tests/` holds automated checks against known answers, including:

- **Monte Carlo:** matches the analytic diffusion solution for a line source
  (4–12 mm, where diffusion theory holds); conserves energy; same seed gives
  the same answer; a scattering shell reduces the outer fluence.
- **Heat:** matches the analytic steady log profile around the cooled catheter
  (< 0.05 °C), the analytic perfusion-limited temperature rise (< 0.01 °C), and
  the temperature jump at a convective wall; 2D reduces to 1D; nothing changes
  at equilibrium; the time step is stable.
- **Damage:** Ω = 1 at exactly the analytic time at constant temperature;
  Henriques gives ~1 s at 60 °C.
- **Vaporization:** exact 100 °C plateau time and energy conservation.
- **Optics:** Fresnel limits and total internal reflection; Mie Rayleigh limit.
- **Coupled model:** a negative control (coagulated = native properties)
  reproduces the static model bit for bit; damage never decreases after
  laser-off.

## Setup

Python 3.10 or newer.

```bash
python -m venv .venv
# Windows:      .venv\Scripts\activate
# macOS/Linux:  source .venv/bin/activate
pip install -r requirements.txt
python -m pytest -q tests/        # all tests should pass (~1–2 min)
```

Run everything from the project root using `python -m ...`, so the
`litt_model` package is found. The first Monte Carlo call compiles with Numba
(~10 s).

## Reproducing the results

Simulation output (`.npz`, ~490 MB) is not stored in the repository.
Experiments write it to `results/`, and analysis scripts read it, so figures
can be re-made without re-simulating. Full 2D runs take minutes per canine;
the sensitivity sweep takes several hours.

```bash
# Headline: six canines, static and dynamic, 600 s cooldown (coolant on and off)
python -m experiments.run_2d_cooldown
python -m experiments.run_2d_dynamic_canines     # same, measured at laser-off

# Robustness
python -m experiments.run_2d_wall                # convective catheter wall
python -m experiments.run_2d_vapor               # tissue water vaporization
python -m experiments.run_sensitivity            # optical properties, kinetics, seeds
python -m experiments.run_2d_980                 # 980 nm comparison
python -m experiments.run_2d_cao_replication     # Cao's stated properties, g = 0 check

# Course-method checks and development
python -m experiments.run_mie_fit
python -m experiments.run_static_mc_demo
python -m experiments.run_1d_development         # controls, update-interval convergence

# Report figures and tables  -> results/figures/, results/summary_*.csv
python -m analysis.plot_mechanism
python -m analysis.plot_probe_slide
python -m analysis.plot_robustness_slide
python -m analysis.plot_detector_slide
python -m analysis.summary_tables
```

A single simulation:

```python
from litt_model.grid import Grid
from litt_model.simulate import simulate

grid = Grid(r_c=0.775e-3)                                    # 2D (r, z)
static = simulate(grid, 1064, power_W=15, time_s=120, cooldown_s=600)
dynamic = simulate(grid, 1064, power_W=15, time_s=120, cooldown_s=600, dynamic=True)
print(static.lesion, dynamic.lesion)
```

## Layout

| Path | Contents |
|---|---|
| `litt_model/` | The model: parameters, grid, Monte Carlo, heat, damage, properties, coupled loop, Mie, Fresnel |
| `tests/` | Verification tests |
| `experiments/` | Scripts that run each set of simulations |
| `analysis/` | Figures and summary tables |
| `results/validation/` | Digitized Cao et al. data: MRI diameters (Fig. 6A) and MR thermometry (Fig. 4) |
| `results/figures/` | Generated figures |
| `YaroslavskyFigures/` | Digitized Yaroslavsky Fig. 3 spectra (WebPlotDigitizer CSV/JSON) |
| `PROJECT_LOG.md` | Dated log of every model change and result |

## Data sources

Experimental data and optical properties were digitized from published
figures (WebPlotDigitizer). Images of those figures are not included.

- Cao, et al. (2023). *Frontiers in Neurology* 14:1237394. Canine ablation
  settings, MRI lesion diameters, MR thermometry, tissue thermal properties.
- Yaroslavsky, A. N., et al. (2002). *Physics in Medicine and Biology* 47:2059.
  Native and coagulated grey-matter optical properties.
- Wang, L., Jacques, S. L., Zheng, L. (1995). MCML. *Computer Methods and
  Programs in Biomedicine* 47:131.
- Henriques, F. C. (1947). Arrhenius parameters for thermal injury.
  *Archives of Pathology* 43:489.
- Pennes, H. H. (1948). Bioheat equation. *Journal of Applied Physiology* 1:93.
- Hale, G. M., Querry, M. R. (1973). Water optical constants. *Applied Optics*
  12:555.

## Assumptions and limitations

- Tissue is homogeneous grey matter; thermal properties and perfusion are
  constant (perfusion does not shut down in coagulated tissue).
- The diffuser emits isotropically from the fiber axis; refractive indices are
  matched (justified by the Fresnel check).
- The 25 °C condition is applied at the outer catheter wall (the strongest
  possible cooling); a convective wall is tested as a robustness check.
- Vaporization is off in the headline runs and tested separately as a heat
  sink; steam transport and charring are not modeled.
- Optical-change kinetics for brain are not measured; the cell-death
  parameters are used and varied ×0.01 to ×100.
