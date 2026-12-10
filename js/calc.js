/* A calculation of your own: the program of these pages for a few small systems, with a choice of basis set, method and grid. */
(function () {
'use strict';
const { $, COL, METHOD, fixed, sig, Plot, segmented, slider, ks } = DFT;
const SYSTEMS = {
  He:  { label: 'helium atom', atoms: () => [{ el: 'He', z: 0 }], charge: 0 },
  Be:  { label: 'beryllium atom', atoms: () => [{ el: 'Be', z: 0 }], charge: 0, only: 'large' },
  H2:  { label: 'hydrogen molecule', atoms: R => [{ el: 'H', z: -R / 2 }, { el: 'H', z: R / 2 }], charge: 0 },
  HeH: { label: 'HeH<sup>+</sup>', atoms: R => [{ el: 'He', z: -R / 2 }, { el: 'H', z: R / 2 }], charge: 1 },
  He2: { label: 'two helium atoms', atoms: R => [{ el: 'He', z: -R / 2 }, { el: 'He', z: R / 2 }], charge: 0 }
};
function start() {
  const P = new Plot('cC'), Eh = '&nbsp;<i>E</i><sub>h</sub>';
  let sys = 'H2', basis = '6-31G', method = 'PBE', sR, sN, sA, timer = null, res = null;
  function calculate() {
    const S = SYSTEMS[sys], two = S.atoms(1).length === 2, R = sR.value(), b = S.only || basis;
    const mol = ks.molecule(S.atoms(R), b, S.charge), t0 = performance.now();
    const c = new ks.Calc(mol, { functional: method, nr: sN.value(), na: two ? sA.value() : undefined });
    c.run(300);
    res = { c, two, R, b, ms: performance.now() - t0, g: two && c.converged ? ks.bondGradient(c).total : null };
    show();
  }
  function show() {
    if (!res) return;
    const c = res.c, L = c.last, mol = c.mol, n = mol.n, nocc = mol.nocc, zs = mol.atoms.map(a => a.z), lo = Math.min(...zs) - 4, hi = Math.max(...zs) + 4, N = 401;
    const row = (name, v, cls) => '<tr' + (cls ? ' class="hl"' : '') + '><td class="l">' + name + '</td><td>' + fixed(v, 6) + '</td></tr>';
    $('tCe').innerHTML = '<thead><tr><th class="l">term</th><th>energy (<i>E</i><sub>h</sub>)</th></tr></thead><tbody>' +
      row('kinetic energy, <i>T</i><sub>s</sub>', L.eT) + row('attraction to the nuclei, <i>V</i><sub>ne</sub>', L.eV) + row('Coulomb energy, <i>J</i>', L.eJ) +
      (c.fun.ax > 0 ? row('exact exchange' + (c.fun.ax < 1 ? ' (' + fixed(100 * c.fun.ax, 0) + ' per cent)' : ''), L.eK) : '') + (c.dft ? row('functional, <i>E</i><sub>xc</sub>', L.eXC) : '') +
      (mol.atoms.length > 1 ? row('repulsion of the nuclei, <i>V</i><sub>nn</sub>', L.vnn) : '') + row('total energy', L.E, true) + '</tbody>';
    const eps = L.eps.slice().sort((a, b) => a - b), shown = eps.slice(0, Math.min(n, nocc + 2));
    $('tCo').innerHTML = '<thead><tr><th class="l">orbital</th><th>electrons</th><th>energy (<i>E</i><sub>h</sub>)</th></tr></thead><tbody>' +
      shown.map((e, i) => '<tr><td class="l">' + (i + 1) + '</td><td>' + (i < nocc ? 2 : 0) + '</td><td>' + fixed(e, 5) + '</td></tr>').join('') + '</tbody>';
    $('rC').innerHTML = (c.converged ? 'Converged after ' + c.it + ' cycles' : '<b>Not converged after ' + c.it + ' cycles</b>') + ' (' + fixed(res.ms / 1000, 2) + ' s). ' + n + ' basis functions' +
      (c.dft ? ', ' + c.grid.n + ' grid points; the density summed over the grid gives ' + fixed(L.xc.nel, 7) + ' electrons' : '; no grid is needed for Hartree–Fock') + '.' +
      (res.g !== null ? ' d<i>E</i>/d<i>R</i> = ' + fixed(res.g, 5) + Eh + ' bohr<sup>−1</sup>.' : '');
    const zz = Array.from({ length: N }, (_, i) => lo + (hi - lo) * i / (N - 1)), d = ks.alongLine(c, zz.map(() => 0), zz);
    let top = 0; for (let i = 0; i < N; i++) top = Math.max(top, d.rho[i]);
    P.scale(lo, hi, 0, top * 1.08); P.axes('position along the axis z (bohr)', '');
    for (const z of zs) P.vdash(z, COL.band);
    P.line(N, i => zz[i], i => d.rho[i], (METHOD[method] || METHOD.LDA).col, 3);
    P.hoverTag(x => { const i = Math.max(0, Math.min(N - 1, Math.round((x - lo) / (hi - lo) * (N - 1)))); return 'z = ' + fixed(zz[i], 2) + '   ρ = ' + sig(d.rho[i], 3); });
    P.present();
  }
  function changed() {
    const S = SYSTEMS[sys], two = S.atoms(1).length === 2;
    if (S.only) basis = S.only;
    for (const b of $('segCb').querySelectorAll('button')) {
      b.disabled = !!S.only && b.dataset.v !== S.only; b.classList.toggle('on', b.dataset.v === basis); b.setAttribute('aria-pressed', b.dataset.v === basis ? 'true' : 'false');
    }
    $('sCR').disabled = !two; $('sCa').disabled = !two || method === 'HF'; $('sCn').disabled = method === 'HF';
    $('rC').innerHTML = 'calculating …';
    clearTimeout(timer); timer = setTimeout(() => { try { calculate(); } catch (err) { console.error(err); DFT.figError = String(err.stack || err); $('rC').innerHTML = 'The calculation failed: ' + err; } }, 120);
  }
  sR = slider('sCR', 'vCR', v => fixed(v, 2) + ' bohr', changed); sN = slider('sCn', 'vCn', v => String(v), changed); sA = slider('sCa', 'vCa', v => String(v), changed);
  sR.init(); sN.init(); sA.init();
  segmented('segCs', v => { sys = v; changed(); }); segmented('segCb', v => { basis = v; changed(); }); segmented('segCm', v => { method = v; changed(); });
  P.onDraw = show; changed();
}
if ($('cC')) start();
})();
