/* Where the app gets Python and the autils package. Edit here when deploying.

   autilsSources is tried in order. Each entry is a base URL holding autils.py and props.py:
     - '../' works when this app/ folder sits at the root of the autils repository
       (e.g. served by GitHub Pages), so the page always runs the code next to it;
     - otherwise it falls back to the main branch on GitHub.
   To pin a version, point at a tag or commit instead of a branch, e.g.
     'https://raw.githubusercontent.com/tsipkens/autils/<tag-or-commit>/'                        */
window.AUTILS_CONFIG = Object.assign({
  pyodide: 'https://cdn.jsdelivr.net/pyodide/v314.0.8/full/',   // Pyodide release (Python 3.14)
  packages: ['numpy', 'pyyaml'],                                   // loaded from Pyodide. scipy is skipped (see below)
  // autils imports scipy but the calculator never calls it, and scipy is the largest download.
  // This stand-in satisfies the import and raises a clear error if a scipy function is ever called.
  // To use the real scipy instead, add 'scipy' to packages and set pythonPreamble: ''.
  pythonPreamble: `
import sys, types
def _no_scipy(*a, **k):
    raise RuntimeError("scipy was not loaded (see js/config.js)")
_sp, _opt, _st = (types.ModuleType(n) for n in ("scipy", "scipy.optimize", "scipy.stats"))
_opt.fsolve = _opt.minimize = _opt.least_squares = _no_scipy
_st.norm = types.SimpleNamespace(pdf=_no_scipy, cdf=_no_scipy, ppf=_no_scipy)
_sp.optimize, _sp.stats = _opt, _st
sys.modules.update({"scipy": _sp, "scipy.optimize": _opt, "scipy.stats": _st})
`,
  autilsSources: ['../', 'https://raw.githubusercontent.com/tsipkens/autils/main/'],
  autilsFiles: ['autils.py', 'props.py'],                          // the modules the app imports
  bridge: 'py/autils_app.py',                                      // page <-> autils glue (this folder)
}, window.AUTILS_CONFIG || {});
