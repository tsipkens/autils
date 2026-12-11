<p align="center"><img src="docs/imgs/favicon-magenta.png" alt="autils logo" width="72"></p>

# autils

Analysis utilities for aerosol particle characterization: convert between mobility, aerodynamic, volume-equivalent and mass-based sizes, and between moments of lognormal size distributions. Similar MATLAB code is available as [mat-autils](https://github.com/tsipkens/mat-autils). A browser version of the calculator, in [`docs/`](docs/), runs this package directly.

## Contents

| File | Contents |
|---|---|
| `autils.py` | Conversion functions and the `MassMob` mass–mobility class |
| `props.py` | Instrument property containers (CPMA/APM, DMA, AAC, ELPI) and default configurations |
| `config/` | YAML files with instrument defaults |
| `tools.py` | Plotting helpers (needs `matplotlib`) |
| `docs/` | Contains the web app (see below) |

Requires Python 3 with `numpy`, `scipy`, `pyyaml` and `tabulate`. All inputs and outputs are in SI units (m, kg, K, Pa). Pressure is in atm for `cc`, `mu` and `dm2zp`, as in the existing functions.

## Usage

```python
from autils import autils as au

prop = au.MassMob('soot')          # presets: 'soot', 'NaCl', 'water', ...; or set zet, rho100, rhom
dm = 200e-9                        # mobility diameter [m]

au.dm2da(dm, prop)                 # aerodynamic diameter [m]
au.dm2mp(dm, prop)                 # particle mass [kg]
au.dm2chi(dm, prop)                # dynamic shape factor
B, zp = au.dm2zp(dm, 1)            # mechanical mobility, electrical mobility (singly charged)
au.da2dm(100e-9, prop)             # ... and back
au.hc(100e-9, 1.8, prop['zet'])    # Hatch-Choate: mass median diameter from the count median and GSD
```

`MassMob` stores the mass–mobility relationship, *m* = *k*·*d*<sub>m</sub><sup>ζ</sup> (exponent `zet`, also `Dm`), and fills in whichever of `rho100` (effective density at 100 nm), `m100`, `m0` and `k` you did not supply.

## Functions

Most functions are named `<from>2<to>`, with `dm` for mobility diameter, `da` aerodynamic diameter, `dve` volume-equivalent diameter, `mp` particle mass, `zp` electrical mobility, `chi` dynamic shape factor, `rhoeff` effective density, and `dpp` and `npp` the primary particle diameter and count.

- **Single particles:** `dm2da`, `da2dm`, `dm2dve`, `dve2dm`, `dm2mp`, `mp2dm`, `dm2zp`, `zp2dm`, `mp2zp`, `dm2chi`, `dm2rhoeff`, `dm2dpp`, `dm2npp`, plus two-input forms such as `dm_da2mp`, `dm_mp2da` and `mp_da2dm`.
- **Gas:** `cc` (slip correction) and `mu` (viscosity), for air.
- **Distributions:** `hc` (Hatch–Choate), `sdm2sda` and `sdm2smp` (convert the GSD), `get_geo` (GMD and GSD from data, with optional lognormal fitting) and `dn2m` (mass concentration from a number distribution).
- **Properties:** `MassMob`, and `props.pma`, `props.dma`, `props.aac` and `props.elpi` for instrument settings.

Functions that include the slip correction (`dm2da`, `da2dm`, `dm2chi`, ...) solve iteratively with Newton's method. The default is `n=3` iterations, which is quick but under-converges at high Knudsen number (for ~5 nm particles in argon, *d*<sub>a</sub> can be about 10 % high). Pass a larger `n` (for example `n=10`), or `n=np.inf` to use `scipy.optimize.fsolve`. The docstrings in `autils.py` describe the arguments in more detail.

## Web app

[`docs/`](docs/) is a static web page for the same conversions. It runs this package in the browser with [Pyodide](https://pyodide.org), so the page and the package give the same answers. See [`app/README.md`](docs/README.md) for deployment.