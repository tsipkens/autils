# autils web app

The aerosol utilities app from the autils-web site. It runs the
[autils](https://github.com/tsipkens/autils) **Python** package in the browser with
[Pyodide](https://pyodide.org). The page has no physics of its own: every number comes from autils.
So the web app and the package can't drift apart.

## What's here

```
index.html          the page (plain HTML; edit directly)
wiki.html           notes page linked from the (i) icons
style.css           all styling, including the loading shimmer
imgs/               logo.svg (logo and favicon); favicon-emerald.png (PNG favicon fallback)
js/config.js        where Pyodide and autils come from  ← the only file you normally edit
js/app.js           loads Python, sends the inputs to it, formats the results
js/plot.js          the d3 distribution plot (drawing only)
js/site.js          collapsible sections, summaries on collapsed headings, menu, presets
js/theme.js         light/dark toggle (shared with the other sites)
py/autils_app.py    the bridge: page inputs (JSON) → autils → results (JSON)
```

## How it runs

1. The page opens with the readouts, plot and summaries showing a magenta shimmer. This is the angled
   band from the aerosol-icon-project's loading glyphs. It is fixed to the window, so one band sweeps
   across every box. A status line under the intro says what is loading.
2. `app.js` loads Pyodide (Python 3.14) from the jsDelivr CDN. It then loads numpy and pyyaml
   (scipy is replaced by a small stand-in, see `js/config.js`).
   It fetches `autils.py` and `props.py` from the first source in `config.js` that has them and puts
   them in Python's file system as the package `autils`.
3. `py/autils_app.py` is imported. Any change to an input calls `updater()`, and `updater()` calls
   `autils_app.compute(json)`. A recalculation takes about a millisecond.
4. The status line then shows the Python version and where autils came from, e.g.
   `Python 3.14 · autils from tsipkens/autils@main`. If loading fails, it shows the error and a
   Retry button.

The first visit downloads Python itself (about 13 MB before compression), then numpy and pyyaml.
The browser caches all of it, so later visits start much faster.

## Deploying

The page is static. Any static host works, including GitHub Pages. Opening `index.html` straight from
disk (`file://`) does not work, because browsers block `fetch` there. To try it locally, run:

```
python -m http.server     # from the folder above app/, then open http://localhost:8000/app/
```

**Where autils comes from** (`autilsSources` in `js/config.js`, tried in order):

- `'../'`: use this when `app/` sits at the root of the autils repository. The page then always runs
  the Python next to it, and a GitHub Pages site for that repository stays in step with every commit.
- `https://raw.githubusercontent.com/tsipkens/autils/main/` is the fallback, for when the app lives
  in a separate repository. To freeze the app against a release, replace `main` with a tag or commit
  hash.

Only `autils.py` and `props.py` are fetched. The package's own `__init__` imports `tfer`, which isn't
in the repository, so the app writes an empty `__init__.py`. autils imports `tabulate` only to print
tables, and Pyodide doesn't ship it, so the app stubs it.

## The bridge (`py/autils_app.py`)

This file is the only Python that belongs to the app. It holds:

- `compute(inputs_json)`: the page's inputs in, all results out, in SI units. The page does the unit
  conversion and the formatting.
- **Gases other than air.** autils' `cc` and `mu` are for air only. The bridge has the gas table
  (from the old `gases.json`) and swaps in gas-aware versions inside `with gas_conditions(T, p, gas)`.
  For air these match autils exactly.
- Small additions autils doesn't have yet: Knudsen number, diffusion coefficient, radius of gyration,
  and the mass-to-charge classifier average-charge model (`intac`).
- `N_ITER = 10` for autils' slip-corrected solvers. See the notes below.
- Plot ticks. The aerodynamic-diameter axis ticks come from autils' `dm2da` on a fine grid, read off by
  interpolation. Calling `da2dm` once per tick sometimes fails for large diameters.

If any of the additions move into autils, delete them here and call the package instead.

## Numbers compared with the old JavaScript version

I ran the bridge against the original `autils.js` on 61 random cases covering every gas. Most outputs
agree to 1e-14. The rest differ for the reasons below. In each case except `Np`, the new value is the
correct one.

| Output | Max. difference | Cause |
|---|---|---|
| B, Zp, D (mobility, diffusion) | up to 187 % | The JS used air's viscosity for every gas. Python uses the selected gas. For air the difference is 0.5 % (D 6.81 vs 6.78 ×10⁻⁶ cm²/s). |
| M (mass concentration) | up to 76 % | The JS Hatch–Choate step assumed D<sub>m</sub> = 3 (exp(9/2·ln²σ<sub>g</sub>)). For the default soot, numerical integration gives 0.3786 µg/m³. Python gives 0.3786; the JS gave 0.619. |
| N<sub>p</sub>, R<sub>g</sub> | up to 230 % | **Check this in autils.** `dm2npp` uses the exponent 3(1−D<sub>TEM</sub>), which ignores D<sub>m</sub>. The JS used (d<sub>ve</sub>/d<sub>p</sub>)³, which gives N<sub>100</sub>·(d<sub>m</sub>/100 nm)<sup>D<sub>m</sub>−3D<sub>TEM</sub></sup>. The two agree only at 100 nm or when D<sub>m</sub> = 3. The app now shows autils' value. |
| d<sub>a</sub>, C<sub>c</sub>(d<sub>a</sub>), σ<sub>da</sub>, CMAD/MMAD | ≤ 0.2 % | Solver precision. The bridge is within 7e-5 of the exact root; the JS was within 2e-3. |

**About autils' default of `n=3`.** `dm2da`, `da2dm` and `dm2chi` default to three Newton iterations.
That doesn't converge at high Knudsen number: for 5.6 nm particles in argon, d<sub>a</sub> comes out
10 % high (99.8 nm instead of 90.4 nm). The bridge passes `n=10`, which converges everywhere on the
plot. Raising the default in autils may be worth doing.

## Testing note

I tested the app in Pyodide 314.0.8 (Python 3.14), served locally, with numpy. The CDN couldn't be
reached from the test environment, so scipy and pyyaml were stand-ins there. With `N_ITER = 10`,
`compute()` never calls scipy; autils only imports it. I checked the maths separately in CPython with
the real scipy. Before deploying, do one load from the real CDN.

## Possible improvements

- **Cleaner scipy handling.** The app skips scipy (the largest download) with a stand-in module in
  `js/config.js`. If autils imported scipy only inside the functions that use it, the stand-in could go.
- **Pinning.** Pin `autilsSources` to a release tag so a change on `main` can't break the live page.
  Then bump the tag on purpose.
- **Offline / installable.** A service worker that caches Pyodide and the wheels would make this a PWA
  that works offline.
