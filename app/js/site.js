/* Page behaviour: mobile menu, current section in the nav, mass-mobility presets, gas summary. */
(() => {
  const $ = id => document.getElementById(id);

  /* ---------- mobile menu ---------- */
  const drawer = $('drawer'), scrim = $('scrim'), menuBtn = $('menuBtn');
  const setMenu = open => {
    drawer.classList.toggle('open', open);
    scrim.classList.toggle('show', open);
    document.body.classList.toggle('no-scroll', open);
    menuBtn.setAttribute('aria-expanded', open);
    drawer.inert = !open;
    if (open) $('menuClose').focus();
  };
  menuBtn.addEventListener('click', () => setMenu(true));
  $('menuClose').addEventListener('click', () => setMenu(false));
  scrim.addEventListener('click', () => setMenu(false));
  drawer.querySelectorAll('a').forEach(a => a.addEventListener('click', () => setMenu(false)));
  document.addEventListener('keydown', e => { if (e.key === 'Escape' && drawer.classList.contains('open')) setMenu(false); });

  /* ---------- highlight the section in view ---------- */
  const links = [...document.querySelectorAll('[data-nav]')];
  const sections = [...new Set(links.map(a => a.dataset.nav))].map(id => $(id)).filter(Boolean);
  const mark = () => {
    const y = scrollY + 120;
    let cur = null;
    sections.forEach(s => { if (s.offsetTop <= y) cur = s.id; });
    if (innerHeight + scrollY >= document.body.scrollHeight - 4) cur = sections[sections.length - 1]?.id;
    links.forEach(a => a.classList.toggle('current', a.dataset.nav === cur));
  };
  addEventListener('scroll', mark, { passive: true });
  mark();

  /* ---------- folding sections and panels ---------- */
  const setFold = (el, open) => {
    el.classList.toggle('collapsed', !open);
    const btn = el.querySelector(':scope > .fold-head .fold-btn');
    btn.setAttribute('aria-expanded', open);
    el.querySelector(':scope > .fold-body').inert = !open;
  };
  document.querySelectorAll('.fold').forEach(el => {
    const head = el.querySelector(':scope > .fold-head');
    head.addEventListener('click', e => {
      /* presets, legend chips and links in the heading keep their own clicks */
      if (e.target.closest('a, input, select, .chips') ) return;
      setFold(el, el.classList.contains('collapsed'));
    });
  });

  /* a nav link (or a #hash on load) to a collapsed section opens it first */
  const openTarget = id => { const sec = $(id); if (sec?.classList.contains('collapsed')) setFold(sec, true); };
  links.forEach(a => a.addEventListener('click', () => openTarget(a.dataset.nav)));
  if (location.hash) openTarget(location.hash.slice(1));

  /* ---------- mass-mobility presets (uses setMassMobProp from output.js) ---------- */
  const chips = [...document.querySelectorAll('#presets .chip')];
  const ids = ['rho100-val', 'zet-val', 'rhom-val'];
  const syncPresets = () => {
    const cur = ids.map(id => Number($(id).value));
    chips.forEach(c => {
      const v = c.dataset.preset.split(',').map(Number);
      c.setAttribute('aria-pressed', v.every((x, i) => Math.abs(x - cur[i]) < 1e-9));
    });
  };
  chips.forEach(c => c.addEventListener('click', () => {
    const [rho, zet, rhom] = c.dataset.preset.split(',').map(Number);
    setMassMobProp(rho, zet, rhom);
    syncPresets();
  }));
  ids.forEach(id => $(id).addEventListener('input', syncPresets));
  syncPresets();

  /* ---------- summaries shown in collapsed headings ----------
     Each .fold-sum holds a template such as "d<sub>m</sub> {dm-val} nm"; every {id} is replaced by
     that element's current value (inputs), selected option (selects) or contents (results). */
  const sums = [...document.querySelectorAll('.fold-sum')];
  const valueOf = id => {
    const el = $(id);
    if (!el) return '';
    if (el.tagName === 'SELECT') return el.options[el.selectedIndex].text;
    if (el.tagName === 'INPUT') return el.value;
    return el.innerHTML.trim();
  };
  const refreshSums = () => sums.forEach(s => {
    s.innerHTML = s.dataset.summary.replace(/\{([\w-]+)\}/g, (_, id) => valueOf(id));
  });

  /* updater() (output.js) recalculates everything; refresh the summaries after each run.
     The inline onchange="updater()" handlers look the name up when called, so they use this wrapper. */
  const calc = window.updater;
  window.updater = function (...args) { const r = calc.apply(this, args); refreshSums(); return r; };
  refreshSums();
})();
