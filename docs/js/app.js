/* Runs the calculator on the autils Python package, in the browser, via Pyodide.

   1. load():    starts Pyodide, loads numpy/scipy, fetches autils and the bridge (py/autils_app.py).
   2. updater(): reads the page's inputs, calls autils_app.compute() in Python, and writes the results.
                 The inputs' onchange handlers call it; calls made while Python loads run once it is ready.

   Everything physical happens in Python. This file only moves numbers in and out and formats them. */
(() => {
  const C = window.AUTILS_CONFIG;
  const $ = id => document.getElementById(id);
  let compute = null;               // autils_app.compute, once loaded
  let queued = null;                // an updater() call made before Python was ready
  let readyMsg = '';                // status text once loaded (restored after a failed calculation clears)

  /* ---------- status line under the intro ---------- */
  const status = (msg, state = 'busy') => {
    const el = $('py-status');
    el.dataset.state = state;
    $('py-msg').innerHTML = msg;
  };

  /* ---------- loading ---------- */
  const loadScript = src => new Promise((ok, fail) => {
    const s = document.createElement('script');
    s.src = src; s.onload = ok; s.onerror = () => fail(new Error(`could not load ${src}`));
    document.head.appendChild(s);
  });

  const fetchText = async url => {
    const res = await fetch(url, { cache: 'no-cache' });
    if (!res.ok) throw new Error(`${res.status} for ${url}`);
    const text = await res.text();
    if (/^\s*</.test(text)) throw new Error(`${url} returned a web page, not Python`);
    return text;
  };

  /* autils.py and props.py come from the first source that has both (see config.js) */
  const fetchAutils = async () => {
    const errors = [];
    for (const base of C.autilsSources) {
      try {
        const files = await Promise.all(C.autilsFiles.map(f => fetchText(new URL(f, new URL(base, location.href)).href)));
        return { base, files };
      } catch (e) { errors.push(e.message); }
    }
    throw new Error('autils not found: ' + errors.join('; '));
  };

  const describe = base => /raw\.githubusercontent\.com\/([^/]+\/[^/]+)\/([^/]+)/.test(base)
    ? `${RegExp.$1}@${RegExp.$2}` : 'local copy';

  async function load() {
    try {
      status('Starting Python…');
      if (!window.loadPyodide) await loadScript(C.pyodide + 'pyodide.js');
      const [py, autilsSrc, bridgeSrc] = await Promise.all([
        loadPyodide({ indexURL: C.pyodide }),
        fetchAutils(),
        fetchText(C.bridge),
      ]);

      status('Loading numpy and scipy…');
      await py.loadPackage(C.packages);

      status('Loading autils…');
      const FS = py.FS, root = '/home/pyodide';
      FS.mkdirTree(`${root}/autils`);
      FS.writeFile(`${root}/autils/__init__.py`, '');   // the app imports modules directly, not autils' own __init__
      C.autilsFiles.forEach((f, k) => FS.writeFile(`${root}/autils/${f}`, autilsSrc.files[k]));
      FS.writeFile(`${root}/autils_app.py`, bridgeSrc);
      await py.runPythonAsync(`
import sys, types
sys.path.insert(0, "${root}")
try:                          # autils imports tabulate only to print tables; the app never prints
    import tabulate
except ImportError:
    sys.modules["tabulate"] = types.SimpleNamespace(tabulate=lambda rows, headers=(), **kw: str(rows))
${C.pythonPreamble || ''}
import autils_app
`);
      compute = py.globals.get('autils_app').compute;
      const ver = py.runPython('import sys; ".".join(map(str, sys.version_info[:2]))');
      readyMsg = `Python ${ver} · autils from ${describe(autilsSrc.base)}`;
      status(readyMsg, 'ready');
      document.body.classList.remove('py-loading');
      window.updater(queued ?? false);
    } catch (err) {
      console.error(err);
      status(`Python could not load. ${err.message}. <button type="button" class="linkish" onclick="location.reload()">Retry</button>`, 'error');
      document.body.classList.replace('py-loading', 'py-error');   // stop the shimmer; readouts stay at '-'
    }
  }

  /* ---------- inputs ---------- */
  const num = id => Number($(id).value);

  const collectInputs = fromMass => {
    let mp = num('m-val') * 1e-18;                         // fg -> kg
    if ($('m-unit').innerHTML === 'ag') mp *= 1e-3;        // the field shows ag for small masses
    return {
      T: num('T-val'), p: num('p-val'), gas: $('gas-val').value,
      rho100: num('rho100-val'), zet: num('zet-val'), rhom: num('rhom-val'),
      dm: num('dm-val') * 1e-9, from_mass: fromMass, mp,
      dp100: num('dp100-val'), Dtem: num('Dtem-val'), kf: num('kf-val'), Df: num('Df-val'),
      Ns: num('Ns-val'),
      cmd: num('cmd-val') * 1e-9, sg: num('sg-val'), N: num('N-val'),
      mstar: num('mstar-val'), q0: num('q0-val'), nu: num('nu-val'), n_interp: num('n-interp-val'),
      da_ticks: daValues, mp_ticks: mpValues,                // from plot.js (nm and fg)
      plot_min: dmin * 1e-9, plot_max: dmax * 1e-9,
    };
  };

  /* ---------- outputs (same formatting as before) ---------- */
  /* a readout that changes swaps straight to its new value with a short fade-in
     (not on the first fill: the stylesheet already fades everything in once Python is ready) */
  const shown = {}, still = matchMedia('(prefers-reduced-motion: reduce)');
  const show = (id, html) => {
    html = String(html);
    if (shown[id] === html) return;
    const first = !(id in shown);
    shown[id] = html;
    $(id).innerHTML = html;
    if (!first && !still.matches) $(id).animate([{ opacity: 0, transform: 'translateY(4px)' }, { opacity: 1, transform: 'none' }], { duration: 200, easing: 'ease-out' });
  };
  const prec = (v, n) => (v == null ? '-' : v.toPrecision(n));
  const sci = (v, n) => (v == null ? '-' : format10(v, n));

  const render = (o, fromMass, live) => {
    show('mu-val', sci(o.mu, 3));
    show('lam-val', sci(o.mfp * 1e9, 3));

    show('m0-val', sci(o.m0 * 1e18, 3));
    show('m100-val', prec(o.m100 * 1e18, 3));
    show('chi100-valo', prec(o.chi100, 3));
    show('chi100s-valo', prec(o.chi100s, 3));

    if (fromMass) $('dm-val').value = Number((o.dm * 1e9).toPrecision(4));
    const mfg = o.mp * 1e18;
    if (live && document.activeElement === $('m-val')) { /* don't rewrite the mass while it is being typed */ }
    else if (mfg <= 1e-2) { $('m-val').value = Number((mfg * 1e3).toPrecision(3)); $('m-unit').innerHTML = 'ag'; }
    else { $('m-val').value = Number(mfg.toPrecision(3)); $('m-unit').innerHTML = 'fg'; }

    show('Kn-val', sci(o.Kn, 4));
    show('rho-val', o.rho == null ? '-' : Math.round(o.rho));
    show('packing-val', prec(o.packing, 3));
    show('chi-val', prec(o.chi, 3));
    show('chis-val', prec(o.chis, 3));
    show('Cc-val', prec(o.Cc, 3));
    show('Cca-val', prec(o.Cca, 3));
    show('dve-val', prec(o.dve * 1e9, 4));
    show('da-val', prec(o.da * 1e9, 4));
    show('das-val', prec(o.das * 1e9, 4));
    show('B-val', sci(o.B * 1e-9, 3));                     // s/kg -> m/(N·ns)
    show('Zp-val', sci(o.zp * 1e4, 3));                    // m²/(V·s) -> cm²/(V·s)
    show('D-val', sci(o.D * 1e4, 3));                      // m²/s -> cm²/s

    show('dp-val', prec(o.dp * 1e9, 3));
    show('Np-val', o.Np == null ? '-' : Math.round(o.Np));
    show('Rg-val', prec(o.Rg * 1e9, 4));
    show('Ms-val', prec(o.Ms, 4));

    show('mmd-val', prec(o.mmd * 1e9, 4));
    show('cmad-val', prec(o.cmad * 1e9, 4));
    show('mmad-val', prec(o.mmad * 1e9, 4));
    show('cmm-val', prec(o.cmm * 1e18, 4));
    show('mmm-val', prec(o.mmm * 1e18, 4));
    show('smp-val', prec(o.smp, 3));
    show('sda-val', prec(o.sda, 3));
    show('M-val', prec(o.M, 4));

    show('c0-val', prec(o.c0, 4));
    show('bet-val', prec(o.beta, 4));
    show('mtr-val', sci(o.mtr, 4));
    show('qtr-val', sci(o.qtr, 4));

    plotter(num('cmd-val') * 1e-9, o.mmd, num('sg-val'), { da: o.da_ticks, mp: o.mp_ticks });
  };

  /* ---------- the one entry point the page calls ---------- */
  window.updater = function (fromMass = false, live = false) {
    if (!compute) { queued = queued || fromMass; return; }   // run once Python is ready
    try {
      const out = JSON.parse(compute(JSON.stringify(collectInputs(fromMass))));
      render(out, fromMass, live);
    } catch (err) {
      if (live) return;   // a half-typed number (e.g. "0.") can fail; keep the last results until it's finished
      console.error(err);
      status(`Calculation failed: ${String(err.message).split('\n').filter(Boolean).pop()}`, 'error');
      return;
    }
    if ($('py-status').dataset.state === 'error') status(readyMsg, 'ready');
  };

  /* update as you type: at most one calculation per frame (each takes about a millisecond).
     Enter, Tab or leaving a field still runs the inputs' own onchange, which tidies the mass field. */
  let typing = null;
  document.addEventListener('input', e => {
    const el = e.target;
    if (!el.matches('main input[type=number]') || el.value === '') return;   // empty or not yet a number
    if (!typing) requestAnimationFrame(() => { window.updater(typing.id === 'm-val', true); typing = null; });
    typing = el;
  });

  /* setMassMobProp: used by the preset buttons (was in output.js) */
  window.setMassMobProp = (rho, zet, rhom = rho) => {
    $('rho100-val').value = rho; $('zet-val').value = zet; $('rhom-val').value = rhom;
    window.updater();
  };

  load();
})();
