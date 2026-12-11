"""
Bridge between the web page and the autils Python package.

The page sends its inputs as JSON to `compute()`, which returns every displayed value as JSON.
All size conversions come from autils itself (autils.autils). This file only adds:

  1. EXTENSIONS: physics the page needs that autils does not have yet (gas properties for
     gases other than air, the average-charge interpolation, and a few one-line formulas).
     These are written to be moved into autils as-is; once they are there, delete them here.
  2. A gas context: autils' slip correction `cc()` and viscosity `mu()` are air-only, and some
     autils functions call `cc()` without temperature and pressure. While computing, this file
     routes those calls to the selected gas at the page's temperature and pressure, so every
     autils conversion uses the same gas conditions.
  3. `compute()`: maps page inputs to autils calls and collects the outputs.

Units at this boundary: SI (m, kg, Pa·s), except temperature in K and pressure in atm,
matching autils.
"""

import json
from contextlib import contextmanager

import numpy as np

from autils import autils as au

# Iterations for autils' slip-corrected solvers (its `n` argument). autils defaults to 3, which
# under-converges at high Knudsen number (about 10% error in d_a for ~5 nm particles in argon);
# 10 converges to the 4 significant figures the page shows across 5 nm to 2 µm.
N_ITER = 10


# ======================================================================
# 1. EXTENSIONS (candidates to move into autils)
# ======================================================================

KB = 1.380649e-23   # Boltzmann constant [J/K]

# Gas properties, as in the original web app (js/gases.json). Reference conditions: 296.15 K, 101325 Pa.
#   M: molar mass [g/mol]; S: Sutherland constant [K];
#   mu_ref: viscosity at the reference conditions [Pa·s];
#   mfp_ref: mean free path at the reference conditions [m].
GASES = {
    "Air":   {"M": 28.966, "S": 110.4, "mu_ref": 183.245e-7, "mfp_ref": 6.73e-08},
    "Ar":    {"M": 39.948, "S": 141.4, "mu_ref": 224.8e-7, "mfp_ref": 7.03e-08},
    "He":    {"M": 4.003, "S": 73.8, "mu_ref": 197.11e-7, "mfp_ref": 1.94e-07},
    "H2":    {"M": 2.016, "S": 66.7, "mu_ref": 88.61e-7, "mfp_ref": 1.24e-07},
    "CH4":   {"M": 16.043, "S": 173.7, "mu_ref": 110.75e-7, "mfp_ref": 5.45e-08},
    "C2H6":  {"M": 30.069, "S": 223.2, "mu_ref": 93.37e-7, "mfp_ref": 3.33e-08},
    "C4H10": {"M": 58.123, "S": 255, "mu_ref": 75.06e-7, "mfp_ref": 1.93e-08},
    "N2O":   {"M": 44.013, "S": 241, "mu_ref": 147.88e-7, "mfp_ref": 4.39e-08},
    "CO2":   {"M": 44.01, "S": 220.5, "mu_ref": 148.12e-7, "mfp_ref": 4.38e-08},
}
T_REF = 296.15    # [K]
P_REF = 101325.0  # [Pa]


def gas_mu(T, p, gas="Air"):
    """Gas viscosity [Pa·s] from Sutherland's law. T in K, p in atm (unused: no pressure dependence)."""
    g = GASES[gas]
    return g["mu_ref"] * (T / T_REF) ** 1.5 * (T_REF + g["S"]) / (T + g["S"])


def gas_mfp(T, p, gas="Air"):
    """Mean free path [m]; Kim et al. (2005), ISO 15900 Eqn 4. T in K, p in atm."""
    g = GASES[gas]
    return g["mfp_ref"] * (T / T_REF) ** 2 * (1 / p) * (T_REF + g["S"]) / (T + g["S"])


def gas_cc(d, T, p, gas="Air"):
    """Cunningham slip correction for diameter d [m]; Kim et al. (2005) coefficients."""
    Kn = knudsen(d, gas_mfp(T, p, gas))
    return 1 + Kn * (1.165 + 0.483 * np.exp(-0.997 / Kn))


def knudsen(d, mfp):
    """Knudsen number, 2 λ / d."""
    return 2 * mfp / d


def diffusion(B, T):
    """Particle diffusion coefficient [m²/s] from mechanical mobility B [s/kg] (Stokes–Einstein)."""
    return KB * T * B


def radius_of_gyration(dp, npp, kf, Df):
    """Radius of gyration [m] of a fractal aggregate: Rg = dp/2 · (Npp/kf)^(1/Df)."""
    return dp / 2 * (npp / kf) ** (1 / Df)


def intac(m_star, q0, nu, prop, n):
    """
    Average transmitted mass through a mass-to-charge classifier, by interpolating between
    the singly-charged and the charge-limited regimes (draft manuscript, unpublished).
    m_star in fg; returns (average transmitted mass [fg], c0, beta).
    """
    c0 = (1 / (prop["k"] * 1e18)) ** (1 / prop["zet"])
    beta = 1 / prop["zet"]
    power = beta * nu
    mbar = (m_star ** n + (c0 ** nu * q0 * m_star) ** (n / (1 - power))) ** (1 / n)
    return mbar, c0, beta


# ======================================================================
# 2. GAS CONTEXT for autils' air-only cc() and mu()
# ======================================================================

_au_cc, _au_mu = au.cc, au.mu   # originals, restored after each computation
_ctx = {"T": T_REF, "p": 1.0, "gas": "Air"}


def _cc(d, T=None, p=None, opt=None):
    """Stand-in for autils.cc: the selected gas at the page's T and p, unless told otherwise."""
    if isinstance(T, str) or opt is not None:   # an explicit model was requested: honour it
        return _au_cc(d, T, p, opt)
    return gas_cc(d, _ctx["T"] if T is None else T, _ctx["p"] if p is None else p, _ctx["gas"])


def _mu(T=None, p=None):
    return gas_mu(_ctx["T"] if T is None else T, _ctx["p"] if p is None else p, _ctx["gas"])


@contextmanager
def gas_conditions(T, p, gas):
    """Inside this block, every autils call uses the given gas at T [K] and p [atm]."""
    _ctx.update(T=T, p=p, gas=gas)
    au.cc, au.mu = _cc, _mu
    try:
        yield
    finally:
        au.cc, au.mu = _au_cc, _au_mu


# ======================================================================
# 3. PAGE BRIDGE
# ======================================================================

def _f(x):
    """Plain float for JSON (non-finite values become None)."""
    x = float(np.asarray(x).ravel()[0])
    return x if np.isfinite(x) else None


def _interp_tick(x, xs, ys):
    """dm at which the converted quantity equals x (log-log interpolation), or None if off the grid."""
    if len(xs) < 2 or not (xs.min() <= x <= xs.max()):
        return None
    order = np.argsort(xs)
    return float(np.exp(np.interp(np.log(x), np.log(xs[order]), np.log(ys[order]))))


def compute(inputs_json):
    """
    inputs_json: JSON with the page's inputs (see js/app.js, collectInputs()).
    Returns JSON with every displayed value, in the units the page shows (converted in app.js).
    """
    i = json.loads(inputs_json)
    T, p, gas = i["T"], i["p"], i["gas"]
    out = {}

    with gas_conditions(T, p, gas):
        # -- gas --
        mfp = gas_mfp(T, p, gas)
        out["mu"] = gas_mu(T, p, gas)
        out["mfp"] = mfp

        # -- mass-mobility relation --
        prop = au.MassMob(zet=i["zet"], rho100=i["rho100"], rhom=i["rhom"],
                          dp100=i["dp100"], DTEM=i["Dtem"])
        out["m0"] = _f(prop["m0"])
        out["m100"] = _f(prop["m100"])
        out["chi100"] = _f(au.dm2chi(100e-9, prop, N_ITER))
        out["chi100s"] = _f(au.dm2chi(100e-9, prop, 0))

        # -- mobility diameter, optionally from the mass input --
        dm = i["dm"]
        if i.get("from_mass"):
            dm = _f(au.mp2dm(i["mp"], prop))
        out["dm"] = dm

        mp = au.dm2mp(dm, prop)
        rho = au.dm2rhoeff(dm, prop)
        da = au.dm2da(dm, prop, N_ITER)
        B, zp = au.dm2zp(dm, 1)
        out.update(
            mp=_f(mp), rho=_f(rho), packing=_f(rho / prop["rhom"]),
            dve=_f(au.dm2dve(dm, prop)),
            da=_f(da), das=_f(au.dm2da(dm, prop, 0)),
            chi=_f(au.dm2chi(dm, prop, N_ITER)), chis=_f(au.dm2chi(dm, prop, 0)),
            Kn=_f(knudsen(dm, mfp)),
            Cc=_f(au.cc(dm)), Cca=_f(au.cc(da)),
            B=_f(B), zp=_f(zp), D=_f(diffusion(B, T)),
        )

        # -- primary particles and fractal aggregate --
        dpp = au.dm2dpp(dm, prop)
        npp = au.dm2npp(dm, prop)
        out.update(dp=_f(dpp), Np=_f(npp),
                   Rg=_f(radius_of_gyration(dpp, npp, i["kf"], i["Df"])))

        # -- concentration --
        out["Ms"] = _f(i["Ns"] * 1e6 * mp * 1e9)   # #/cm³ · kg -> µg/m³

        # -- lognormal distribution (Hatch-Choate) --
        cmd, sg = i["cmd"], i["sg"]
        zet = prop["zet"]
        mmd = au.hc(cmd, sg, zet)                        # mass median (mobility) diameter
        mbar = au.hc(cmd * 1e9, sg, zet, prop["k"])      # mean particle mass [kg], as in au.dn2m
        out.update(
            mmd=_f(mmd),
            cmad=_f(au.dm2da(cmd, prop, N_ITER)), mmad=_f(au.dm2da(mmd, prop, N_ITER)),
            cmm=_f(au.dm2mp(cmd, prop)), mmm=_f(au.dm2mp(mmd, prop)),
            smp=_f(au.sdm2smp(sg, prop)), sda=_f(au.sdm2sda(sg, cmd, prop, N_ITER)),
            M=_f(i["N"] * 1e6 * mbar * 1e9),
        )

        # -- plot: where the aerodynamic-diameter and particle-mass ticks fall on the dm axis --
        # d_a ticks: autils' forward conversion (dm -> da) on a dense grid, inverted by interpolation.
        # More robust than calling au.da2dm per tick, whose initial fsolve step can fail for large da.
        dm_grid = np.logspace(np.log10(i["plot_min"]), np.log10(i["plot_max"]), 240)
        with np.errstate(all="ignore"):
            da_grid = np.asarray(au.dm2da(dm_grid, prop, N_ITER), float)
        ok = np.isfinite(da_grid) & (da_grid > 0)
        out["da_ticks"] = [_interp_tick(v * 1e-9, da_grid[ok], dm_grid[ok]) for v in i["da_ticks"]]
        out["mp_ticks"] = [_f(au.mp2dm(v * 1e-18, prop)) for v in i["mp_ticks"]]

        # -- average charge --
        mbar_t, c0, beta = intac(i["mstar"], i["q0"], i["nu"], prop, i["n_interp"])
        out.update(mtr=_f(mbar_t), qtr=_f(mbar_t / i["mstar"]), c0=_f(c0), beta=_f(beta))

    return json.dumps(out)
