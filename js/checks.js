/* How the calculations were checked: the calculations of the pages are repeated here and compared with independent
   references. The reference values from PySCF are in refdata.js; those from ORCA and NIST are given below. */
(function () {
'use strict';
const { $, sigHtml, later, ks } = DFT, REF = window.DFT_REF;
const NAME = { HF: 'HF', LDA: 'LDA', PBE: 'PBE', PBE0: 'PBE0' }, BASIS = { 'sto-3g': 'STO-3G', '6-31g': '6-31G', '6-311g': '6-311G', large: 'large' };
const h2mol = (R, basis) => ks.molecule([{ el: 'H', z: -R / 2 }, { el: 'H', z: R / 2 }], basis);
// one of the reference calculations, repeated with the program of these pages (fine grids: 80 radial points, 30 angles)
function repeat(key) {
  const p = key.split('/');
  if (p[0] === 'H2') { const R = Number(p[1]); return ks.scf(h2mol(R, BASIS[p[2]]), { functional: NAME[p[3]], nr: 80, na: 30 }); }
  return ks.scf(ks.molecule([{ el: p[0], z: 0 }], BASIS[p[1]]), { functional: NAME[p[2]], nr: 80 });
}
const rows = [];
function add(what, value, limit, unit, note) {
  rows.push('<tr><td>' + what + '</td><td class="num">' + (value <= limit ? '' : '<b>') + sigHtml(value, 2) + (unit ? ' ' + unit : '') + (value <= limit ? ' — agrees' : ' — DOES NOT AGREE</b>') +
    '</td><td>' + 'below ' + sigHtml(limit, 1) + (unit ? ' ' + unit : '') + (note ? '. ' + note : '') + '</td></tr>');
  return value <= limit;
}
function run() {
  const Eh = '<i>E</i><sub>h</sub>', keys = Object.keys(REF.calc), done = {};
  const get = k => done[k] || (done[k] = repeat(k));
  const group = (filter, f) => { let m = 0; for (const k of keys) if (filter(k)) m = Math.max(m, Math.abs(f(get(k), REF.calc[k]))); return m; };
  let ok = true;
  // 1. energies and orbital energies against PySCF
  const he = k => k.startsWith('He/'), be = k => k.startsWith('Be/'), h2 = k => k.startsWith('H2/1.4/'), far = k => k.startsWith('H2/') && !h2(k);
  const count = f => keys.filter(f).length;
  ok = add('Helium atom: energies with Hartree–Fock, LDA, PBE and PBE0 in four basis sets (' + count(he) + ' calculations), against PySCF ' + REF.pyscf, group(he, (c, r) => c.last.E - r.E), 2e-6, Eh) && ok;
  ok = add('Helium atom: energies of the occupied orbital, the same calculations', group(he, (c, r) => c.last.eps[0] - r.eps), 5e-6, Eh) && ok;
  ok = add('Helium atom: exchange–correlation energies <i>E</i><sub>xc</sub> of the converged calculations', group(k => he(k) && REF.calc[k].Exc !== undefined, (c, r) => c.last.eXC - r.Exc), 2e-6, Eh) && ok;
  ok = add('Beryllium atom: energies with Hartree–Fock, LDA and PBE in the large basis set, against PySCF', group(be, (c, r) => c.last.E - r.E), 5e-6, Eh) && ok;
  ok = add('Hydrogen molecule at 1.4 bohr: energies with four methods in three basis sets (' + count(h2) + ' calculations), against PySCF', group(h2, (c, r) => c.last.E - r.E), 5e-6, Eh,
    'The grid of a molecule is less accurate than that of an atom') && ok;
  ok = add('Hydrogen molecule at 1.0, 2.0, 3.0 and 6.0 bohr (6-31G, four methods): energies, against PySCF', group(far, (c, r) => c.last.E - r.E), 5e-6, Eh) && ok;
  ok = add('The same calculations: d<i>E</i>/d<i>R</i> from the parts of section 6, against the analytic gradients of PySCF', group(far, (c, r) => ks.bondGradient(c).total - r.g), 5e-6, Eh + ' bohr<sup>−1</sup>') && ok;
  // 2. the functionals against Libxc
  const F = { LDA: ks.functional('LDA'), PBE: ks.functional('PBE'), B88: ks.functional('B88'), PBEx: ks.functional('PBEx'), PBEc: { ax: 0, parts: [[ks.cPBE, 1]], gga: true },
    PW92: { ax: 0, parts: [[ks.cPW92, 1]], gga: false }, VWN: { ax: 0, parts: [[ks.cVWN, 1]], gga: false } };
  let worst = 0;
  for (const name in F) REF.xc.points.forEach(([rho, sg], i) => {
    const o = ks.evalXC(F[name], rho, sg), r = REF.xc[name][i];
    [o.e, o.vr, o.vs].forEach((v, j) => { if (r[j] !== 0) worst = Math.max(worst, Math.abs(v / r[j] - 1)); else worst = Math.max(worst, Math.abs(v)); });
  });
  ok = add('The functionals LDA, VWN, PW92, B88 and PBE (exchange, correlation and both): <i>e</i>, ∂<i>e</i>/∂ρ and ∂<i>e</i>/∂σ at four points with densities from 0.0001 to 2, against the library Libxc',
    worst, 1e-6, '(relative)') && ok;
  // 3. ORCA 6.1.1 (DefGrid3, VeryTightSCF, no density fitting)
  const orca = [['He/6-31g/LDA', -2.826697741], ['He/6-31g/PBE', -2.884458206], ['H2/2.0/6-31g/PBE', -1.127865332], ['H2/1.4/6-31g/PBE0', -1.163882771]];
  ok = add('Energies of four calculations (helium with LDA and PBE, hydrogen molecule with PBE and PBE0, 6-31G), against ORCA 6.1.1', Math.max(...orca.map(([k, e]) => Math.abs(get(k).last.E - e))), 5e-6, Eh,
    'The two programs use slightly different fits for the correlation energy of the uniform gas within PBE') && ok;
  ok = add('d<i>E</i>/d<i>R</i> of the hydrogen molecule at 2.0 bohr with PBE, against the analytic gradient of ORCA 6.1.1', Math.abs(ks.bondGradient(get('H2/2.0/6-31g/PBE')).total - 0.087169004), 5e-6, Eh + ' bohr<sup>−1</sup>') && ok;
  // 4. LDA energies of atoms at the basis-set limit (NIST, Atomic Reference Data for Electronic Structure Calculations)
  ok = add('LDA energies of the helium and the beryllium atom in the large basis sets, against the values of NIST for the limit of a complete basis set (−2.834836 and −14.447209 ' + Eh + ')',
    Math.max(Math.abs(get('He/large/LDA').last.E + 2.834836), Math.abs(get('Be/large/LDA').last.E + 14.447209)), 2e-5, Eh, 'What remains is the error of the basis sets') && ok;
  // 5. the parts of the calculation against one another
  const c = get('H2/2.0/6-31g/PBE'), P = c.last.P, n = c.mol.n, d = 1e-5; let dv = 0;
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    const shift = s => { const Q = P.map(r => r.slice()); Q[i][j] += s; if (i !== j) Q[j][i] += s; return ks.xcOnGrid(c.fun, c.grid, c.bg, Q).Exc; };
    dv = Math.max(dv, Math.abs((shift(d) - shift(-d)) / (2 * d) / (i === j ? 1 : 2) - c.last.xc.Vxc[i][j]));
  }
  ok = add('The matrix <b>V</b><sup>xc</sup> (hydrogen molecule, PBE): each element against the change of <i>E</i><sub>xc</sub> when the density matrix is changed a little', dv, 1e-7, Eh) && ok;
  ok = add('The number of electrons from the sum of the density over the grid (hydrogen molecule; helium and beryllium atom)',
    Math.max(Math.abs(c.last.xc.nel - 2), Math.abs(get('He/large/PBE').last.xc.nel - 2), Math.abs(get('Be/large/PBE').last.xc.nel - 4)), 1e-6, 'electrons') && ok;
  const num = (ks.scf(h2mol(2.001, '6-31G'), { functional: 'PBE', nr: 80, na: 30 }).last.E - ks.scf(h2mol(1.999, '6-31G'), { functional: 'PBE', nr: 80, na: 30 }).last.E) / 0.002;
  ok = add('d<i>E</i>/d<i>R</i> from the parts of section 6 against the difference of two complete calculations at 1.999 and 2.001 bohr (PBE)', Math.abs(ks.bondGradient(c).total - num), 2e-6, Eh + ' bohr<sup>−1</sup>') && ok;
  let dx = 0;
  for (const el of ['He', 'Be']) {
    const a = ks.atom(el, 'HF', 'large'), g = ks.makeGrid(a.mol, 100, 1), rs = Array.from(g.r), e = ks.exactExchangeDensity(a.mol, a.last.P, rs, rs.map(() => 0));
    let s = 0; for (let q = 0; q < g.n; q++) s += g.w[q] * e[q];
    dx = Math.max(dx, Math.abs(s - a.last.eK));
  }
  ok = add('The exact exchange energy per volume of section 7, summed over the grid, against the exchange energy from the two-electron integrals (helium and beryllium)', dx, 1e-6, Eh) && ok;
  $('rows').innerHTML = rows.join('');
  $('verdict').innerHTML = ok ? 'All comparisons agree within the limits given.' : '<b>At least one comparison does not agree.</b>';
  return ok;
}
DFT.runChecks = run;
if ($('rows')) later(() => { try { run(); } catch (err) { console.error(err); DFT.figError = String(err.stack || err); $('rows').innerHTML = '<tr><td colspan="3">The checks could not be run: ' + err + '</td></tr>'; } });
})();
