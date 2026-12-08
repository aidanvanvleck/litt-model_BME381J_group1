"""
Model parameters, each with its source.

UNIT CONVENTION
---------------
Everything inside the model is SI: meters, seconds, kelvin/celsius, watts.
Optical coefficients are *stored* here in cm^-1 because that is how the
literature reports them, and converted to m^-1 by `optical_props()`.

Anything marked TODO is a value the group still needs to pull from the paper
named next to it. Placeholders are set to None (or flagged PLACEHOLDER) so the
code fails loudly instead of silently running with a made-up number.

Key references
--------------
[Cao2023]   Cao et al., Front. Neurol. 2023 (PMC10588634). Table 1 (tissue
            properties), Table 2 (canine laser settings).
[Yar2002]   Yaroslavsky et al., Phys. Med. Biol. 47:2059 (2002). Native and
            coagulated optical properties of human brain, 360-1100 nm.
[Henr1947]  Henriques, Arch. Pathol. 43:489 (1947). Arrhenius parameters for
            skin burns; used by the Visualase console and by Cao2023.
[HQ1973]    Hale & Querry, Appl. Opt. 12:555 (1973). Optical constants of water.
"""

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
R_GAS = 8.314  # J/(mol K), universal gas constant
T_BODY_C = 37.0  # deg C, initial tissue and arterial blood temperature

# ---------------------------------------------------------------------------
# Optical properties of brain tissue  (cm^-1 for mu_a and mu_s; g unitless)
# ---------------------------------------------------------------------------
# Tissue: human GREY matter, Yar2002. Cao2023's native 1064 nm values are
# exactly Yar2002 Table 1, grey matter (0.05 mm^-1, 5.7 mm^-1, 0.90).
#
# Yar2002 tabulates only a few wavelengths. Everything else comes from its
# spectra, Fig. 3(a) native and Fig. 3(b) coagulated (grey matter, mean of 7
# samples), DIGITIZED with WebPlotDigitizer (CSV + project JSON in
# YaroslavskyFigures/; figure axes are in mm^-1, x10 here). Values are the
# symbol centres linearly interpolated to the wavelength; reading error about
# 2-4%, much smaller than the samples' own SD (the error bars).
# Check: digitized 1064 nm native (0.55, 56, 0.904 /cm) matches Table 1.
#
# Why grey, not white: (1) it is what Cao used; (2) Yar2002's white-matter
# coagulated row at 1064 nm (Table 2: 0.1, 27, 0.89 per mm) shows almost no
# change from native and disagrees with its own Fig. 2(b), so it is not a
# reliable endpoint.
OPTICAL = {
    1064: {
        "native":     {"mu_a": 0.5, "mu_s": 57.0,  "g": 0.90},  # Yar2002 Table 1 (= Cao2023 T1)
        "coagulated": {"mu_a": 1.34, "mu_s": 196.0, "g": 0.88},  # Yar2002 Fig. 3(b), digitized
    },
    980: {
        "native":     {"mu_a": 0.51, "mu_s": 60.0,  "g": 0.90},  # Yar2002 Fig. 3(a), digitized
        "coagulated": {"mu_a": 1.35, "mu_s": 206.0, "g": 0.88},  # Yar2002 Fig. 3(b), digitized
    },
}

# Cao2023 Table 1 lists different 980 nm native values (0.9, 78, 0.95 per cm)
# and cites Yar2002, but they do not match Yar2002's grey-matter spectrum at
# 980 nm. Use these only to reproduce Cao's own 980 nm simulations.
CAO2023_980_NATIVE = {"mu_a": 0.9, "mu_s": 78.0, "g": 0.95}

# Absorption coefficient of the water coolant inside the catheter (cm^-1).
# CHECKED (2026-12-03) as mu_a = 4 pi k / lambda from tabulated k, 25 C:
#   980 nm : Hale & Querry 1973 0.449 (975 nm point), 0.43 interpolated;
#            Segelstein 1981 0.437. Sits on the 970 nm band peak, so it
#            drops ~5% per 5 nm above 980 (laser tolerance matters a little).
#   1064 nm: H&Q has no point between 1000 and 1200 nm, and interpolating
#            across the 1060 nm minimum gives 0.51-0.58 (wrong). Segelstein
#            1981 (finer grid, same group) gives 0.151.
# Values kept (within 3% and 8%); the 1064 difference moves coolant
# absorption from ~2.8% to ~3.0%, a negligible effect on lesion size.
WATER_MU_A = {
    1064: 0.14,
    980: 0.45,
}

# ---------------------------------------------------------------------------
# Thermal properties of brain tissue and blood  [Cao2023 Table 1]
# ---------------------------------------------------------------------------
THERMAL = {
    "rho": 1040.0,     # kg/m^3, tissue density
    "c": 3590.0,       # J/(kg K), tissue specific heat
    "k": 0.503,        # W/(m K), tissue thermal conductivity
    "omega_b": 0.0048, # 1/s, blood perfusion rate
    "rho_b": 1050.0,   # kg/m^3, blood density
    "c_b": 3640.0,     # J/(kg K), blood specific heat
    "T_a": T_BODY_C,   # deg C, arterial blood temperature
}

# Catheter boundary condition [Cao2023 Sec. 2.1.1]: the INNER edge of the
# catheter tube wall is held at 25 C. Cao models the polycarbonate wall and
# the cooling water thermally (properties below); the wall thickness is not
# reported, so our first version puts the 25 C condition on the outer wall.
T_COOLANT_C = 25.0

# Vaporization of tissue water (simulate(..., vaporization=True)).
# Tissue holds at T_VAP until each cell's water has boiled off; the water is
# then gone for good (steam escapes). Dry-tissue rho, c and k are left at the
# native values in this first version.
T_VAP_C = 100.0               # deg C, boiling point (ignores tissue pressure)
LATENT_HEAT_WATER = 2.26e6    # J/kg, water at 100 C
WATER_FRACTION_GREY = 0.80    # kg water / kg tissue, APPROXIMATE: find a source

# Thermal properties of the applicator materials [Cao2023 Table 1, ref 38]
COOLING_WATER = {"rho": 1000.0, "k": 0.598, "c": 4137.0}  # kg/m^3, W/(m K), J/(kg K)
POLYCARBONATE = {"rho": 1300.0, "k": 0.341, "c": 2300.0}

# ---------------------------------------------------------------------------
# Arrhenius damage parameters
# ---------------------------------------------------------------------------
# Cell death: Henriques parameters [Henr1947], as used by Cao2023 and Visualase.
# Note: Cao2023 lists Ea in J/(mol K); the correct unit is J/mol.
ARRHENIUS_CELL_DEATH = {"A": 3.1e98, "Ea": 6.28e5}  # 1/s, J/mol

# Optical-property change: kinetics for brain are poorly characterized.
# Default to the cell-death values, and sweep these in the sensitivity check.
ARRHENIUS_OPTICAL = {"A": 3.1e98, "Ea": 6.28e5}  # TODO: justify / sweep

# ---------------------------------------------------------------------------
# Applicator geometry
# ---------------------------------------------------------------------------
# Default applicator = the 10 mm / 1.55 mm configuration used in canines 4-6
# and (diffuser length) in all eight human cases [Cao2023 Tables 2-4].
APPLICATOR = {
    "catheter_outer_radius": 1.55e-3 / 2,  # m (D1 = 1.55 mm)
    "diffuser_length": 10e-3,              # m (L1 = 10 mm)
}

# ---------------------------------------------------------------------------
# Laser exposure cases  [Cao2023]
# ---------------------------------------------------------------------------
# Canine experiments, all 1064 nm, water-cooled diffusing applicator [Table 2].
# Canine 6 was interrupted at 120 s; Cao analyzed temperatures only up to 120 s.
CANINE_CASES = [
    {"id": "canine1", "power_W": 10.0, "time_s": 90.0,  "diffuser_length": 4e-3,  "catheter_diameter": 1.55e-3},
    {"id": "canine2", "power_W": 10.0, "time_s": 150.0, "diffuser_length": 4e-3,  "catheter_diameter": 2.3e-3},
    {"id": "canine3", "power_W": 10.0, "time_s": 180.0, "diffuser_length": 4e-3,  "catheter_diameter": 2.3e-3},
    {"id": "canine4", "power_W": 15.0, "time_s": 120.0, "diffuser_length": 10e-3, "catheter_diameter": 1.55e-3},
    {"id": "canine5", "power_W": 15.0, "time_s": 120.0, "diffuser_length": 10e-3, "catheter_diameter": 1.55e-3},
    {"id": "canine6", "power_W": 15.0, "time_s": 180.0, "diffuser_length": 10e-3, "catheter_diameter": 1.55e-3},
]

# Human epilepsy cases [Tables 3 and 4]. Catheter diameter is not reported.
HUMAN_CASES = [
    {"id": "patient1", "wavelength": 1064, "power_W": 12.0, "time_s": 240.0, "diffuser_length": 10e-3},
    {"id": "patient2", "wavelength": 1064, "power_W": 15.0, "time_s": 180.0, "diffuser_length": 10e-3},
    {"id": "patient3", "wavelength": 1064, "power_W": 15.0, "time_s": 240.0, "diffuser_length": 10e-3},
    {"id": "patient4", "wavelength": 1064, "power_W": 15.0, "time_s": 240.0, "diffuser_length": 10e-3},
    {"id": "patient5", "wavelength": 1064, "power_W": 15.0, "time_s": 300.0, "diffuser_length": 10e-3},
    {"id": "patient6", "wavelength": 1064, "power_W": 15.0, "time_s": 300.0, "diffuser_length": 10e-3},
    {"id": "patient7", "wavelength": 980,  "power_W": 12.0, "time_s": 180.0, "diffuser_length": 10e-3},
    {"id": "patient8", "wavelength": 980,  "power_W": 12.0, "time_s": 120.0, "diffuser_length": 10e-3},
]

# ---------------------------------------------------------------------------
# Validation data  [Cao2023]
# ---------------------------------------------------------------------------
# MR thermometry probe radii, measured from the CENTER OF THE FIBER (not the
# catheter wall) [Sec. 3.2]. Temperature curves exist only as plots (Fig. 4);
# digitize them (e.g. WebPlotDigitizer) into results/validation/*.csv.
THERMOMETRY_RADII = (5.6e-3, 7.0e-3, 8.4e-3)  # m

# Ablation diameters (mm), canine T2-weighted MRI ~10 min post-ablation.
# Digitized from the bar chart in Fig. 6A by pixel measurement of the
# embedded figure (results/validation/cao2023_fig6a_diameters.csv).
# Check: MRI minus Cao's 1064 model gives -1.22 to +0.84 mm; Cao's text
# reports -1.2 to +0.83 mm.
CANINE_DIAMETERS_MM = {
    #            MRI    Cao 1064 model  Cao 980 model (simulation only)
    "canine1": (12.42, 13.64, 12.49),
    "canine2": (14.79, 14.84, 13.52),
    "canine3": (15.88, 15.04, 13.80),
    "canine4": (15.93, 15.59, 13.83),
    "canine5": (15.29, 15.59, 13.83),
    "canine6": (17.04, 16.70, 14.73),
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def optical_props(wavelength_nm, state="native"):
    """Return {'mu_a', 'mu_s', 'g'} in SI units (m^-1) for one tissue state.

    state is 'native' or 'coagulated'. Raises if the value has not been filled
    in yet, so a dynamic run can never quietly use missing data.
    """
    if wavelength_nm not in OPTICAL:
        raise KeyError(f"No optical data for {wavelength_nm} nm")
    props = OPTICAL[wavelength_nm][state]
    if props is None:
        raise ValueError(
            f"{state} optical properties at {wavelength_nm} nm are not set. "
            "Fill them in params.OPTICAL from Yaroslavsky et al. 2002."
        )
    return {
        "mu_a": props["mu_a"] * 100.0,  # cm^-1 -> m^-1
        "mu_s": props["mu_s"] * 100.0,
        "g": props["g"],
    }


def to_si(props_cm):
    """Convert {'mu_a', 'mu_s' in cm^-1, 'g'} to SI (m^-1)."""
    return {"mu_a": props_cm["mu_a"] * 100.0, "mu_s": props_cm["mu_s"] * 100.0,
            "g": props_cm["g"]}


def water_mu_a(wavelength_nm):
    """Coolant absorption coefficient in m^-1."""
    return WATER_MU_A[wavelength_nm] * 100.0


def reduced_scattering(p):
    """mu_s' = mu_s (1 - g), same units as p['mu_s']."""
    return p["mu_s"] * (1.0 - p["g"])


def mu_eff(p):
    """Diffusion-theory effective attenuation, sqrt(3 mu_a (mu_a + mu_s'))."""
    return (3.0 * p["mu_a"] * (p["mu_a"] + reduced_scattering(p))) ** 0.5
