/* Section 7: how functionals work. Figures of the pages, by page name. */
(function () {
'use strict';
const { $, COL, METHOD, FONT, FS, fixed, sig, Plot, segmented, slider, later, arrow, symText, ks } = DFT;
const PI = Math.PI, KJ = DFT.HARTREE_KJ, Eh = '&nbsp;<i>E</i><sub>h</sub>', NAMES = ['HF', 'LDA', 'PBE', 'PBE0'];
const CXD = 0.75 * Math.cbrt(3 / PI);                              // Dirac's constant: e_x = -CXD rho^(4/3)
const KF = rho => Math.cbrt(3 * PI * PI * rho), RSOF = rho => Math.cbrt(3 / (4 * PI * rho));
const redGrad = (rho, sg) => Math.sqrt(sg) / (2 * KF(rho) * rho);  // the reduced gradient s from rho and sigma = |grad rho|^2
const EXU = rs => -0.75 * Math.cbrt(9 / (4 * PI * PI)) / rs;       // exchange energy per electron of the uniform gas, -0.4582 / r_s
const signed = (x, d) => (x > 0 ? '+' : '') + fixed(x, d);
const lin = (a, b, n) => Array.from({ length: n }, (_, i) => a + (b - a) * i / (n - 1));
const only = (...parts) => ({ ax: 0, parts: parts.map(f => [f, 1]), gga: true });   // a functional that consists of the given parts
// the label of the x axis with the symbols of the text: a single letter (r, s) in italics, r_s with a subscript
function xLabel(P, str) { const g = P.g; g.fillStyle = COL.ink; g.textBaseline = 'alphabetic'; symText(g, str, P.m.l + P.pw / 2, P.H - 9, 'center'); }
// accurate energies of three atoms in hartree: total and correlation energy from Chakravorty et al., Phys. Rev. A, 1993, 47, 3649;
// exchange energy of Hartree–Fock theory
const ATOMS = { He: { name: 'helium', E: -2.9037, Ex: -1.0258, Ec: -0.0420 }, Be: { name: 'beryllium', E: -14.6674, Ex: -2.6669, Ec: -0.0943 },
  Ne: { name: 'neon', E: -128.9376, Ex: -12.1084, Ec: -0.3905 } };
// the hydrogen atom, unrestricted calculations with PySCF 2.13.1 in a large basis set of s functions (tools/pyscf_open_shell.py): energy, orbital energy
const H_ATOM = { HF: [-0.4999971, -0.4999971], LDA: [-0.4786683, -0.2689747], PBE: [-0.4999870, -0.2790878], PBE0: [-0.5013194, -0.3355276] };
// twice the energy of a hydrogen atom in the basis set 6-31G with each method (PySCF, the same script)
const TWO_H = { HF: -0.996466, LDA: -0.952089, PBE: -0.994863, PBE0: -0.998219 };
// nearly exact curve of H2: full CI in the basis set cc-pVQZ (tools/h2_reference_curve.py)
const REF_R = Array.from({ length: 34 }, (_, i) => (7 + i) / 10).concat([4.5, 5, 5.5, 6, 7, 8, 9, 10]);
const REF_E = [-0.9207565, -1.0189865, -1.0826995, -1.1236771, -1.1492526, -1.1641785, -1.1716323, -1.1737958, -1.1722018, -1.1679482, -1.1618342,
  -1.1544486, -1.14623, -1.1375077, -1.1285306, -1.1194882, -1.1105248, -1.1017512, -1.0932515, -1.0850894, -1.0773121, -1.0699535, -1.0630366, -1.0565754,
  -1.0505759, -1.0450378, -1.0399548, -1.0353159, -1.0311054, -1.0273043, -1.0238906, -1.0208399, -1.0181267, -1.0157242,
  -1.0074606, -1.0033776, -1.0014644, -1.0005964, -1.0000374, -0.9999261, -0.9999022, -0.9998958];
const REF_2H = -0.9998912;                                         // twice the energy of a hydrogen atom in cc-pVQZ
const H2_DE = 0.17447, H2_EC = -0.0408;                            // exact bond energy (without zero-point vibration) and correlation energy of H2 at 1.4 bohr

// Hartree–Fock calculation of an atom in the large basis set, a radial grid for integrals, and curves against the distance from the nucleus
function atomData(el) {
  return ks.cached('s7atom|' + el, () => {
    const c = ks.atom(el, 'HF', 'large'), g = ks.makeGrid(c.mol, 100, 1), bg = ks.basisOnGrid(c.mol, g), P = c.last.P, dg = ks.densityOnGrid(bg, P);
    const RM = el === 'He' ? 4 : 6, N = 300, rs = lin(0.02, RM, N), d = ks.radialProfile(c, rs);
    // the fraction of the electrons that are at points where the reduced gradient is below t
    const below = t => { let n = 0, m = 0; for (let q = 0; q < g.n; q++) if (dg.rho[q] > 1e-14) { const w = g.w[q] * dg.rho[q]; n += w; if (redGrad(dg.rho[q], dg.sig[q]) < t) m += w; } return m / n; };
    return { c, P, RM, N, rs, d, below, exc: fun => ks.xcOnGrid(fun, g, bg, P).Exc, at: x => Math.max(0, Math.min(N - 1, Math.round((x - 0.02) / (RM - 0.02) * (N - 1)))) };
  });
}
// The hydrogen atom with its exact density e^(-2r)/pi on a radial grid, and what the functionals give for it.
//   pol:  the electron has one spin (exchange by spin scaling, E_x[rho] = E_x^unpolarized[2 rho] / 2; correlation in the form for one spin)
//   half: half of this cloud, again with one spin (the electron divided between two distant nuclei)
//   unp:  the same density with half an electron of each spin, as at each atom of a stretched hydrogen molecule
function hydrogen() {
  return ks.cached('s7hydrogen', () => {
    const g = ks.radialBecke(300, 1), GA = (1 - Math.log(2)) / (PI * PI), BE = 0.06672455060314922, PHI = Math.pow(2, -1 / 3);
    // correlation energy per electron of the uniform gas with all spins parallel (Perdew and Wang, 1992)
    const ecPol = rs => { const A = 0.015545, x = Math.sqrt(rs); return -2 * A * (1 + 0.20548 * rs) * Math.log(1 + 1 / (2 * A * (14.1189 * x + 6.1977 * rs + 3.3662 * rs * x + 0.62517 * rs * rs))); };
    // the gradient term of the PBE correlation for all spins parallel (phi = 2^(-1/3))
    const hPol = (n, grad, ec) => {
      const t = grad / (2 * PHI * Math.sqrt(4 * KF(n) / PI) * n), t2 = t * t, p3 = PHI * PHI * PHI, A = BE / GA / (Math.exp(-ec / (GA * p3)) - 1);
      return GA * p3 * Math.log(1 + BE / GA * t2 * (1 + A * t2) / (1 + A * t2 + A * A * t2 * t2));
    };
    const part = (f, rho, sg) => { const o = { e: 0, vr: 0, vs: 0 }; f(rho, sg, o, 1); return o.e; };
    const r = { J: 5 / 16, pol: { xLDA: 0, xPBE: 0, cLDA: 0, cPBE: 0 }, half: { xLDA: 0, cLDA: 0 }, unp: { xLDA: 0, xPBE: 0, cLDA: 0, cPBE: 0 } };
    for (let i = 0; i < g.r.length; i++) {
      const d = Math.exp(-2 * g.r[i]) / PI, sg = 4 * d * d, w = 4 * PI * g.w[i]; if (!(d > 1e-12)) continue;
      r.pol.xLDA += w * part(ks.xSlater, 2 * d, 4 * sg) / 2; r.pol.xPBE += w * part(ks.xPBE, 2 * d, 4 * sg) / 2;
      const e1 = ecPol(RSOF(d)); r.pol.cLDA += w * d * e1; r.pol.cPBE += w * d * (e1 + hPol(d, 2 * d, e1));
      r.half.xLDA += w * part(ks.xSlater, d, sg) / 2; r.half.cLDA += w * d / 2 * ecPol(RSOF(d / 2));
      r.unp.xLDA += w * part(ks.xSlater, d, sg); r.unp.xPBE += w * part(ks.xPBE, d, sg);
      r.unp.cLDA += w * part(ks.cVWN, d, sg); r.unp.cPBE += w * part(ks.cPBE, d, sg);
    }
    return r;
  });
}
// Hartree–Fock calculation of two equal atoms at the distance R in the large basis set
const pairHF = (el, R) => ks.cached('s7pair|' + el + R, () => ks.scf(ks.molecule([{ el, z: -R / 2 }, { el, z: R / 2 }], 'large'), { functional: 'HF' }));
const FPBE = s => 1.804 - 0.804 / (1 + 0.2195149727645171 * s * s / 0.804);
function FB88(s, beta) { const x = 2 * Math.cbrt(6 * PI * PI) * s; return 1 + beta / (1.5 * Math.cbrt(3 / (4 * PI))) * x * x / (1 + 6 * beta * x * Math.asinh(x)); }
function erf(x) {
  const t = 1 / (1 + 0.3275911 * Math.abs(x));
  const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return x < 0 ? -y : y;
}
// the deviations for the test set GMTKN55 (WTMAD-2 in kcal/mol) from Table 1 of Luise et al., arXiv:2506.14665v6: name, value, rung
const WTMAD = [['revPBE', 8.35, 2], ['r²SCAN', 7.25, 3], ['B97M-V', 5.56, 3], ['B3LYP', 6.38, 4], ['M06-2X', 4.83, 4], ['ωB97X-V', 3.96, 4], ['ωB97M-V', 3.23, 4]];
const RUNG = { 2: '#b4b4b4', 3: '#7a7a7a', 4: '#333333' };
// horizontal bars, one for each functional; rows: [name, value, rung or a colour]
DFT.wtmadChart = function (id, rows) {
  const P = new Plot(id, { l: FS < 17 ? 86 : 106, r: 52, t: 10 });
  function draw() {
    const n = rows.length, g = P.g;
    P.scale(0, 9, 0, n); P.axes('WTMAD-2 (kcal mol⁻¹)', '', { noY: true });
    const h = Math.min(26, P.ph / n * 0.62);
    rows.forEach((d, i) => {
      const y = P.Y(n - i - 0.5), x0 = P.X(0), x1 = P.X(d[1]);
      g.fillStyle = RUNG[d[2]] || d[2]; g.fillRect(x0, y - h / 2, x1 - x0, h);
      g.font = FONT; g.fillStyle = COL.ink; g.textBaseline = 'middle';
      g.textAlign = 'right'; g.fillText(d[0], x0 - 9, y); g.textAlign = 'left'; g.fillText(fixed(d[1], 2), x1 + 7, y);
    });
    g.strokeStyle = COL.axis; g.lineWidth = 1.3; g.beginPath(); g.moveTo(P.X(0), P.m.t); g.lineTo(P.X(0), P.H - P.m.b); g.stroke();
    P.present();
  }
  P.onDraw = draw; draw();
};
DFT.WTMAD = WTMAD;

DFT.figures({
  'xc-numbers'() {
    const P = new Plot('cN7', { l: 16, r: 16, t: 8 }), lg = Math.log10;
    let el = 'Ne';
    function draw() {
      const a = ATOMS[el], rows = [{ label: 'total energy: − E =', v: -a.E, col: COL.A }, { label: 'exchange energy: − E_x =', v: -a.Ex, col: COL.A },
        { label: 'correlation energy: − E_c =', v: -a.Ec, col: COL.A }, { label: 'covalent bond: 0.1 to 0.2', lo: 0.1, hi: 0.2, col: COL.ref },
        { label: 'hydrogen bond: 0.003 to 0.01', lo: 0.003, hi: 0.01, col: COL.ref }, { label: 'accuracy wanted, 4 kJ mol⁻¹:', v: 0.0016, col: COL.ref }];
      const n = rows.length, g = P.g, labels = ['0.001', '0.01', '0.1', '1', '10', '100'];
      P.scale(-3.5, 2.5, 0, n);
      P.axes('', '', { noY: true, xTicks: labels.map((label, k) => ({ v: k - 3, label })) });
      xLabel(P, 'energy in E_h (logarithmic scale)');
      rows.forEach((r, i) => {
        const ym = P.Y(n - i - 0.5) + FS * 0.55, x = r.v ? P.X(lg(r.v)) : (P.X(lg(r.lo)) + P.X(lg(r.hi))) / 2;
        if (r.v) { g.beginPath(); g.arc(x, ym, 6, 0, 2 * PI); g.fillStyle = r.col; g.fill(); }
        else { g.strokeStyle = r.col; g.lineWidth = 9; g.lineCap = 'round'; g.beginPath(); g.moveTo(P.X(lg(r.lo)), ym); g.lineTo(P.X(lg(r.hi)), ym); g.stroke(); g.lineCap = 'butt'; }
        const text = r.label + (r.v ? ' ' + sig(r.v, r.v < 0.01 ? 2 : 4) : '');
        g.font = FONT; g.fillStyle = COL.ink; g.textBaseline = 'bottom';
        const w = g.measureText(text).width;
        symText(g, text, Math.max(P.m.l + 2, Math.min(P.W - P.m.r - w - 2, x - w / 2)), ym - 10, 'left');
      });
      P.present();
      const acc = 0.0016, two = x => Number(x.toPrecision(2));
      $('rN7').innerHTML = 'In the ' + a.name + ' atom <i>E</i><sub>x</sub> is ' + fixed(100 * a.Ex / a.E, a.Ex / a.E < 0.1 ? 1 : 0) + ' per cent of the total energy, and <i>E</i><sub>c</sub> is smaller than <i>E</i><sub>x</sub> by a factor of ' +
        fixed(a.Ex / a.Ec, 0) + '. An accuracy of 0.0016' + Eh + ' is one part in ' + two(-a.Ex / acc) + ' of <i>E</i><sub>x</sub> and one part in ' + two(-a.Ec / acc) + ' of <i>E</i><sub>c</sub>.';
    }
    segmented('segN7', v => { el = v; draw(); });
    P.onDraw = draw; draw();
  },

  'uniform-gas'() {
    const a = atomData('He');
    const where = t => { for (let i = 1; i < a.N; i++) if (a.d.rho[i] < t) { const l0 = Math.log(a.d.rho[i - 1]), l1 = Math.log(a.d.rho[i]); return a.rs[i - 1] + (a.rs[i] - a.rs[i - 1]) * (l0 - Math.log(t)) / (l0 - l1); } return NaN; };
    $('rU7').innerHTML = 'In the helium atom these three densities are found at ' + fixed(where(1), 2) + ', ' + fixed(where(0.1), 2) + ' and ' + fixed(where(0.01), 2) + ' bohr from the nucleus.';
  },
  'gas-energies'() {
    const P = new Plot('cL7', { l: 86 }), lg = Math.log10, N = 200, X0 = -1, X1 = 1.4, xs = lin(X0, X1, N), ec = rs => ks.ecVWN(rs).ec;
    // Ceperley and Alder, Phys. Rev. Lett., 1980, 45, 566: energies of the unpolarized gas minus kinetic and exchange energy, in hartree
    const CA = [[1, -0.0598], [2, -0.0451], [5, -0.0282], [10, -0.0186], [20, -0.0115]];
    function draw() {
      P.scale(X0, X1, -2.3, 1);
      P.axes('', '', { xTicks: (P.pw < 330 ? [0.1, 1, 10] : [0.1, 0.2, 0.5, 1, 2, 5, 10, 20]).map(v => ({ v: lg(v), label: String(v) })),
        yTicks: [0.01, 0.1, 1, 10].map(v => ({ v: lg(v), label: String(v) })) });
      xLabel(P, 'r_s (bohr)');
      P.line(N, i => xs[i], i => lg(-EXU(Math.pow(10, xs[i]))), COL.A, 3);
      P.line(N, i => xs[i], i => lg(-ec(Math.pow(10, xs[i]))), COL.B, 3);
      P.dots(CA.length, i => lg(CA[i][0]), i => lg(-CA[i][1]), 4.5, COL.ink, '#fff');
      P.hoverTag(x => { const rs = Math.pow(10, x); return sig(rs, 3) + ' bohr   exchange ' + sig(EXU(rs), 3) + '   correlation ' + sig(ec(rs), 3); });
      P.present();
    }
    const part = rs => fixed(100 * ec(rs) / EXU(rs), 0) + ' per cent of ε<sub>x</sub> at <i>r</i><sub>s</sub> = ' + rs + ' bohr';
    $('rL7').innerHTML = 'ε<sub>c</sub> amounts to ' + part(1) + ' and to ' + part(5) + ': the lower the density, the more the correlation energy counts beside the exchange energy.';
    P.onDraw = draw; draw();
  },

  'lda'() {
    const a = atomData('He'), P = new Plot('cLd'), PT = [0.3, 0.8, 1.6], at = r => ks.radialProfile(a.c, [r]).rho[0], pd = PT.map(at), top = a.d.rho[0] * 1.08;
    function draw() {
      P.scale(0, 2.4, 0, top); P.axes('', ''); xLabel(P, 'distance from the nucleus r (bohr)');
      PT.forEach((r, k) => P.vdash(r, COL.ink2, 0, pd[k]));
      P.line(a.N, i => a.rs[i], i => a.d.rho[i], COL.A, 3);
      P.dots(PT.length, k => PT[k], k => pd[k], 5, COL.ink, '#fff');
      PT.forEach((r, k) => P.text(String(k + 1), r + 0.06, pd[k] + top * 0.06, 'left', COL.ink, 'middle'));
      P.hoverTag(x => { const i = a.at(x); return 'r = ' + fixed(a.rs[i], 2) + '   ρ = ' + sig(a.d.rho[i], 3); });
      P.present();
    }
    const falls = [];
    PT.forEach((r, k) => {
      const rho = pd[k], rsr = RSOF(rho), e = EXU(rsr) + ks.ecVWN(rsr).ec;
      const f = 100 * at(r + rsr) / rho; falls.push(f < 1 ? 'less than 1' : fixed(f, 0));
      $('ldH' + k).innerHTML = 'point ' + (k + 1) + ': <i>r</i> = ' + fixed(r, 1) + ' bohr';
      $('ldB' + k).style.background = 'rgba(18,68,184,' + (0.8 * Math.cbrt(rho / pd[0])).toFixed(3) + ')';
      $('ldT' + k).innerHTML = 'ρ = ' + sig(rho, 3) + '<span class="num"><i>r</i><sub>s</sub> = ' + fixed(rsr, 2) + ' bohr</span><span class="num">ε<sub>xc</sub> = ' + fixed(e, 3) + Eh +
        '</span><span class="num"><i>e</i><sub>xc</sub> = ' + sig(rho * e, 3) + '</span>';
    });
    $('rLd').innerHTML = 'Going outwards from each point by its own <i>r</i><sub>s</sub>, the density falls to ' + falls[0] + ' per cent (point 1), ' + falls[1] + ' per cent (point 2) and ' + falls[2] +
      ' per cent (point 3) of its value at the point.';
    P.onDraw = draw; draw();
  },

  'lda-test'() {
    const Pa = new Plot('cT7a', { l: 86, b: 44 }), Pb = new Plot('cT7', { l: 86 });
    let el = 'He';
    function draw() {
      const a = atomData(el), N = a.N, rs = a.rs, rho = a.d.rho, f = i => 4 * PI * rs[i] * rs[i];
      const exact = ks.cached('s7exx|' + el, () => ks.exactExchangeDensity(a.c.mol, a.P, rs, rs.map(() => 0))), lda = i => -CXD * Math.pow(rho[i], 4 / 3);
      const pe = i => rho[i] > 1e-9 ? exact[i] / rho[i] : NaN, pl = i => -CXD * Math.cbrt(rho[i]);
      Pa.scale(0, a.RM, Math.min(pe(0), pl(0)) * 1.08, 0); Pa.axes('', '');
      Pa.line(N, i => rs[i], pe, COL.ink, 2.4); Pa.line(N, i => rs[i], pl, COL.A, 3);
      Pa.hoverTag(x => { const i = a.at(x); return 'r = ' + fixed(rs[i], 2) + '   exact ' + fixed(pe(i), 3) + '   LDA ' + fixed(pl(i), 3); });
      Pa.present();
      let lo = 0; for (let i = 0; i < N; i++) lo = Math.min(lo, f(i) * exact[i], f(i) * lda(i));
      Pb.scale(0, a.RM, lo * 1.08, 0); Pb.axes('', ''); xLabel(Pb, 'distance from the nucleus r (bohr)');
      Pb.line(N, i => rs[i], i => f(i) * exact[i], COL.ink, 2.4); Pb.line(N, i => rs[i], i => f(i) * lda(i), COL.A, 3);
      Pb.hoverTag(x => { const i = a.at(x); return 'r = ' + fixed(rs[i], 2) + '   exact ' + fixed(f(i) * exact[i], 4) + '   LDA ' + fixed(f(i) * lda(i), 4); });
      Pb.present();
      const x0 = a.c.last.eK, x1 = a.exc(ks.functional('LDAx'));
      $('rT7').innerHTML = 'Areas under the curves of the lower plot (' + ATOMS[el].name + '): <i>E</i><sub>x</sub> = ' + fixed(x0, 4) + Eh + ' exactly and ' + fixed(x1, 4) + Eh + ' with the LDA, which is ' +
        fixed(100 * x1 / x0, 0) + ' per cent of the exact value.';
    }
    segmented('segT7', v => { el = v; draw(); });
    Pa.onDraw = Pb.onDraw = draw; draw();
  },
  'lda-energies'() {
    const row = (first, name, p, q, cls) => '<tr' + (cls ? ' class="hl"' : '') + '><td class="l">' + first + '</td><td class="l">' + name + '</td><td>' + fixed(p, 4) + '</td><td>' + fixed(q, 4) + '</td><td>' +
      signed(q - p, 4) + '</td><td>' + signed(100 * (q / p - 1), 0) + ' %</td></tr>';
    let h = '<thead><tr><th class="l">atom</th><th class="l">energy</th><th>accurate</th><th>LDA</th><th>LDA − accurate</th><th>relative deviation</th></tr></thead><tbody>';
    for (const el of ['He', 'Be']) {
      const a = atomData(el), x0 = a.c.last.eK, x1 = a.exc(only(ks.xSlater)), c0 = ATOMS[el].Ec, c1 = a.exc(only(ks.cVWN));
      h += row(ATOMS[el].name, '<i>E</i><sub>x</sub>', x0, x1) + row('', '<i>E</i><sub>c</sub>', c0, c1) + row('', '<i>E</i><sub>x</sub> + <i>E</i><sub>c</sub>', x0 + c0, x1 + c1, true);
    }
    $('tLe').innerHTML = h + '</tbody>';
  },
  'overbinding'() {
    const P = new Plot('cOb', { l: 74, r: 14, t: 14, b: 14 }), h = hydrogen();
    const mol = ks.cached('s7h2xc', () => { const c = pairHF('H', 1.4), g = ks.makeGrid(c.mol, 80, 24), bg = ks.basisOnGrid(c.mol, g); return { ex: c.last.eK, lda: ks.xcOnGrid(only(ks.xSlater, ks.cPW92), g, bg, c.last.P).Exc }; });
    const errA = 2 * (h.pol.xLDA + h.pol.cLDA + h.J), errM = mol.lda - (mol.ex + H2_EC), over = errA - errM;
    function draw() {
      P.scale(0, 1, -0.215, 0.09); P.axes('', '', { noGridX: true, xTicks: [] });
      const g = P.g, lev = (x0, x1, y, col, lw) => P.line(2, i => (i ? x1 : x0), () => y, col, lw), small = P.pw < 330;
      lev(0.04, 0.38, 0, COL.ink, 2.4); lev(0.04, 0.38, errA, COL.A, 3); lev(0.62, 0.96, -H2_DE, COL.ink, 2.4); lev(0.62, 0.96, -H2_DE + errM, COL.A, 3);
      arrow(g, P.X(0.455), P.Y(0), P.X(0.455), P.Y(-H2_DE), COL.ink, 2); arrow(g, P.X(0.545), P.Y(errA), P.X(0.545), P.Y(-H2_DE + errM), COL.A, 2);
      g.font = FONT; g.textBaseline = 'middle';
      g.fillStyle = COL.ink; g.textAlign = 'right'; g.fillText(fixed(H2_DE * KJ, 0), P.X(0.455) - 7, P.Y(-0.07));
      g.fillStyle = COL.A; g.textAlign = 'left'; g.fillText(fixed((H2_DE + over) * KJ, 0), P.X(0.545) + 7, P.Y(-0.07));
      g.textAlign = 'center'; g.textBaseline = 'bottom'; g.fillText(signed(errA, 3), P.X(0.21), P.Y(errA) - 5); g.fillText(signed(errM, 3), P.X(0.79), P.Y(-H2_DE + errM) - 5);
      g.fillStyle = COL.ink; g.textBaseline = 'top'; g.fillText(small ? 'two atoms' : 'two hydrogen atoms', P.X(0.21), P.Y(0) + 7); g.fillText(small ? 'molecule' : 'hydrogen molecule', P.X(0.79), P.Y(-H2_DE) + 7);
      P.present();
    }
    $('rOb').innerHTML = 'For the two atoms the LDA value of <i>E</i><sub>xc</sub> is too high by ' + fixed(errA, 4) + Eh + ', for the molecule by ' + fixed(errM, 4) + Eh + '. The difference, ' + fixed(over, 4) + Eh + ' or ' +
      fixed(over * KJ, 0) + '&nbsp;kJ&nbsp;mol<sup>−1</sup>, is added to the bond energy.';
    P.onDraw = draw; draw();
  },

  'gga'() {
    const a = atomData('He'), P = new Plot('cG7'), top = a.d.rho[0] * 1.08;
    let sl;
    function draw() {
      const r0 = sl.value(), p = ks.radialProfile(a.c, [r0]), rho = p.rho[0], slope = -Math.sqrt(p.sig[0]), w = 0.3;
      P.scale(0, 2.4, 0, top); P.axes('', ''); xLabel(P, 'distance from the nucleus r (bohr)');
      P.line(a.N, i => a.rs[i], i => a.d.rho[i], COL.A, 3);
      P.vdash(r0, COL.C, 0, rho);
      P.line(2, i => r0 + (i ? w : -w), i => rho + slope * (i ? w : -w), COL.B, 2.6);
      P.dots(1, () => r0, () => rho, 5, COL.ink, '#fff');
      P.present();
      $('rG7').innerHTML = 'At <i>r</i> = ' + fixed(r0, 2) + ' bohr: ρ = ' + sig(rho, 3) + ' electrons per bohr<sup>3</sup> and |∇ρ| = ' + sig(-slope, 3) + ' electrons per bohr<sup>4</sup>.';
    }
    sl = slider('sG7', 'vG7', v => fixed(v, 2) + ' bohr', draw); sl.init();
    P.onDraw = draw; draw();
  },
  'reduced-gradient'() {
    const Pa = new Plot('cRg1', { b: 44 }), Pb = new Plot('cRg2');
    let el = 'He';
    function draw() {
      const a = atomData(el), N = a.N, rs = a.rs, d = a.d, rel = i => Math.sqrt(d.sig[i]) / d.rho[i], rsr = i => RSOF(d.rho[i]), s = i => redGrad(d.rho[i], d.sig[i]);
      const dens = i => 4 * PI * rs[i] * rs[i] * d.rho[i]; let top = 0; for (let i = 0; i < N; i++) top = Math.max(top, dens(i));
      Pa.scale(0, a.RM, 0, 9); Pa.axes('', ''); Pa.line(N, i => rs[i], rel, COL.A, 3); Pa.line(N, i => rs[i], rsr, COL.B, 2.4);
      Pa.hoverTag(x => { const i = a.at(x); return 'r = ' + fixed(rs[i], 2) + '   |∇ρ|/ρ = ' + fixed(rel(i), 2) + '   radius ' + fixed(rsr(i), 2); }); Pa.present();
      Pb.scale(0, a.RM, 0, 3); Pb.axes('', ''); xLabel(Pb, 'distance from the nucleus r (bohr)');
      Pb.area(N, i => rs[i], i => 2.7 * dens(i) / top, 0, 'rgba(0,0,0,0.10)'); Pb.line(N, i => rs[i], s, COL.A, 3);
      Pb.hoverTag(x => { const i = a.at(x); return 'r = ' + fixed(rs[i], 2) + '   s = ' + fixed(s(i), 2); }); Pb.present();
      const pc = t => fixed(100 * a.below(t), 0);
      $('rRg').innerHTML = 'In the ' + ATOMS[el].name + ' atom ' + pc(1) + ' per cent of the electrons are at points with <i>s</i> below 1, ' + pc(2) + ' per cent at points with <i>s</i> below 2 and ' + pc(3) +
        ' per cent at points with <i>s</i> below 3.';
    }
    segmented('segRg', v => { el = v; draw(); });
    Pa.onDraw = Pb.onDraw = draw; draw();
  },

  'enhancement'() {
    const P = new Plot('cE7'), N = 151, xs = lin(0, 3, N);
    function draw() {
      P.scale(0, 3, 0.9, 1.9); P.axes('', ''); xLabel(P, 'reduced gradient s');
      P.line(2, i => 3 * i, () => 1, COL.A, 2.4); P.line(N, i => xs[i], i => FPBE(xs[i]), COL.C, 3); P.line(N, i => xs[i], i => FB88(xs[i], 0.0042), COL.ink, 2.4);
      P.hoverTag(x => 's = ' + fixed(x, 2) + '   PBE ' + fixed(FPBE(x), 3) + '   B88 ' + fixed(FB88(x, 0.0042), 3));
      P.present();
    }
    const at = s => fixed(FB88(s, 0.0042), 3) + ' (B88) and ' + fixed(FPBE(s), 3) + ' (PBE)';
    $('rE7').innerHTML = 'At <i>s</i> = 1 the factors are ' + at(1) + ', at <i>s</i> = 2 they are ' + at(2) + ', at <i>s</i> = 3 they are ' + at(3) + '.';
    P.onDraw = draw; draw();
  },
  'one-parameter'() {
    const P = new Plot('cB7'), BETAS = Array.from({ length: 17 }, (_, i) => i * 0.0005), ELS = ['He', 'Be'], COLS = [COL.A, COL.B];
    const Ex = (el, beta) => atomData(el).exc(ks.functional('B88', { beta })), exact = el => atomData(el).c.last.eK;
    const err = (el, beta) => 100 * (Ex(el, beta) / exact(el) - 1);
    const curve = el => ks.cached('s7b88|' + el, () => BETAS.map(b => err(el, b)));
    let sl;
    function draw() {
      const beta = sl.value();
      P.scale(0, 0.008, -15, 8); P.axes('', '', { zero: true }); xLabel(P, 'parameter β');
      P.vdash(0.0042, COL.band); P.text('Becke: 0.0042', 0.0043, 6.8, 'left', COL.ink2, 'top');
      ELS.forEach((el, s) => P.line(BETAS.length, i => BETAS[i], i => curve(el)[i], COLS[s], 3));
      P.onPresent = c => ELS.forEach((el, s) => P.marker(c, beta, err(el, beta), 5.5, COLS[s]));
      P.present();
      $('tB7').innerHTML = '<thead><tr><th class="l">atom</th><th>exact <i>E</i><sub>x</sub></th><th>LDA (β = 0)</th><th>B88 with β = ' + fixed(beta, 4) + '</th><th>relative deviation</th></tr></thead><tbody>' +
        ELS.map(el => '<tr><td class="l">' + ATOMS[el].name + '</td><td>' + fixed(exact(el), 4) + '</td><td>' + fixed(Ex(el, 0), 4) + '</td><td>' + fixed(Ex(el, beta), 4) + '</td><td>' +
          signed(err(el, beta), 2) + ' %</td></tr>').join('') + '</tbody>';
    }
    sl = slider('sB7', 'vB7', v => fixed(v, 4), draw); sl.init();
    P.onDraw = draw; draw();
  },
  'pbe-factor'() {
    const P = new Plot('cP7'), N = 181, xs = lin(0, 6, N), MU = 0.2195149727645171, small = s => 1 + MU * s * s;
    function draw() {
      P.scale(0, 6, 0.9, 2.3); P.axes('', ''); xLabel(P, 'reduced gradient s');
      P.hdash(1.804, COL.ink2); P.line(N, i => xs[i], i => (small(xs[i]) < 2.4 ? small(xs[i]) : NaN), COL.ink2, 1.6, [5, 4]);
      P.line(N, i => xs[i], i => FB88(xs[i], 0.0042), COL.ref, 2.4); P.line(N, i => xs[i], i => FPBE(xs[i]), COL.C, 3);
      P.text('1 + κ = 1.804', 5.9, 1.83, 'right', COL.ink, 'bottom'); P.text('1 + μs²', 2.45, 2.15, 'left', COL.ink, 'middle');
      P.hoverTag(x => 's = ' + fixed(x, 2) + '   PBE ' + fixed(FPBE(x), 3) + '   1 + μs² ' + fixed(small(x), 3) + '   B88 ' + fixed(FB88(x, 0.0042), 3));
      P.present();
    }
    $('rP7').innerHTML = 'At <i>s</i> = 0.5 the PBE factor is ' + fixed(FPBE(0.5), 3) + ' and 1 + μ<i>s</i><sup>2</sup> is ' + fixed(small(0.5), 3) + '. At <i>s</i> = 6 the factor is ' + fixed(FPBE(6), 3) + '.';
    P.onDraw = draw; draw();
  },
  'gga-results'() {
    // a value with its relative deviation from the reference below it; d: decimals of the percentage (chosen by its size if not given)
    const cell = (v, ref, d) => { const p = 100 * (v / ref - 1), n = d !== undefined ? d : Math.abs(p) < 0.1 ? 2 : Math.abs(p) < 2 ? 1 : 0; return '<td>' + fixed(v, 4) + '<br>' + (Number(p.toFixed(n)) === 0 ? '0' : signed(p, n)) + ' %</td>'; };
    let h = '<thead><tr><th class="l">atom</th><th class="l">energy</th><th>accurate</th><th>LDA</th><th>B88</th><th>PBE</th></tr></thead><tbody>';
    for (const el of ['He', 'Be']) {
      const a = atomData(el), x0 = a.c.last.eK, c0 = ATOMS[el].Ec;
      h += '<tr><td class="l">' + ATOMS[el].name + '</td><td class="l"><i>E</i><sub>x</sub></td><td>' + fixed(x0, 4) + '</td>' + cell(a.exc(only(ks.xSlater)), x0) + cell(a.exc(only(ks.xB88)), x0) + cell(a.exc(only(ks.xPBE)), x0) + '</tr>' +
        '<tr><td class="l"></td><td class="l"><i>E</i><sub>c</sub></td><td>' + fixed(c0, 4) + '</td>' + cell(a.exc(only(ks.cVWN)), c0, 0) + '<td>–</td>' + cell(a.exc(only(ks.cPBE)), c0, 0) + '</tr>';
    }
    $('tGr').innerHTML = h + '</tbody>';
  },

  'meta-gga'() {
    [['H', 1.4], ['He', 5.6]].forEach(([el, R], k) => {
      const d = ks.alongLine(pairHF(el, R), [0], [0]);
      $('mgT' + k).innerHTML = 'ρ = ' + sig(d.rho[0], 2) + '<span class="num">|∇ρ| = 0, <i>s</i> = 0</span><span class="num">τ = ' + (d.tau[0] < 1e-9 ? '0' : sig(d.tau[0], 2)) + '</span>';
    });
  },
  'tau-w'() {
    const Pa = new Plot('cM7a', { b: 44 }), Pb = new Plot('cM7b');
    let el = 'Be';
    function draw() {
      const a = atomData(el), N = a.N, rs = a.rs, d = a.d, f = i => 4 * PI * rs[i] * rs[i], tw = i => d.sig[i] / (8 * d.rho[i]), diff = i => f(i) * Math.max(0, d.tau[i] - tw(i));
      // the area of the difference (a smooth curve; the integral of tau itself is the kinetic energy of the calculation)
      let top = 0, idiff = 0; for (let i = 0; i < N; i++) { top = Math.max(top, f(i) * d.tau[i]); if (i) idiff += (rs[i] - rs[i - 1]) * (diff(i) + diff(i - 1)) / 2; }
      Pa.scale(0, a.RM, 0, top * 1.1); Pa.axes('', '');
      Pa.line(N, i => rs[i], i => f(i) * d.tau[i], COL.A, 5); Pa.line(N, i => rs[i], i => f(i) * tw(i), COL.B, 2);
      Pa.hoverTag(x => { const i = a.at(x); return 'r = ' + fixed(rs[i], 2) + '   orbitals ' + sig(f(i) * d.tau[i], 3) + '   density ' + sig(f(i) * tw(i), 3); }); Pa.present();
      Pb.scale(0, a.RM, 0, 1.6); Pb.axes('', ''); xLabel(Pb, 'distance from the nucleus r (bohr)');
      Pb.line(N, i => rs[i], diff, COL.ink, 2.6);
      Pb.hoverTag(x => { const i = a.at(x); return 'r = ' + fixed(rs[i], 2) + '   difference ' + fixed(diff(i), 3); }); Pb.present();
      const T = a.c.last.eT, zero = idiff < 0.0005;
      $('rTw').innerHTML = 'Areas (' + ATOMS[el].name + '): ∫&thinsp;τ&thinsp;d<b class="v">r</b> = ' + fixed(T, 3) + Eh + ', which is <i>T</i><sub>s</sub>, and ∫&thinsp;τ<sub>W</sub>&thinsp;d<b class="v">r</b> = ' +
        fixed(T - idiff, 3) + Eh + (zero ? '; the two are equal.' : '; the difference, ' + fixed(idiff, 3) + Eh + ', is the area of the lower plot.');
    }
    segmented('segM7', v => { el = v; draw(); });
    Pa.onDraw = Pb.onDraw = draw; draw();
  },
  'alpha'() {
    const Pa = new Plot('cAl1', { b: 44 }), Pb = new Plot('cAl2'), SYS = { H2: ['H', 1.4, 'H<sub>2</sub>'], He2: ['He', 5.6, 'He···He'] }, N = 241;
    let sys = 'H2';
    const data = k => ks.cached('s7line|' + k, () => { const [el, R] = SYS[k], L = R / 2 + 2.4, zs = lin(-L, L, N), d = ks.alongLine(pairHF(el, R), zs.map(() => 0), zs);
      // the reduced gradient; within 0.1 bohr of a nucleus, where Gaussian functions cannot follow the density, it is interpolated
      const sv = zs.map((z, i) => redGrad(d.rho[i], d.sig[i]));
      for (const zn of [-R / 2, R / 2]) {
        let i0 = 0, i1 = -1; for (let i = 0; i < N; i++) { if (zs[i] < zn - 0.1) i0 = i; if (zs[i] > zn + 0.1 && i1 < 0) i1 = i; }
        for (let i = i0 + 1; i < i1; i++) sv[i] = sv[i0] + (sv[i1] - sv[i0]) * (zs[i] - zs[i0]) / (zs[i1] - zs[i0]);
      }
      return { R, L, zs, d, sv }; });
    function draw() {
      const { R, L, zs, d, sv } = data(sys), s = i => sv[i];
      const alpha = i => { const tw = d.sig[i] / (8 * d.rho[i]), tu = 0.3 * Math.pow(3 * PI * PI, 2 / 3) * Math.pow(d.rho[i], 5 / 3); return d.rho[i] > 1e-9 ? Math.max(0, (d.tau[i] - tw) / tu) : NaN; };
      let amax = 1.4; for (let i = 0; i < N; i++) if (isFinite(alpha(i))) amax = Math.max(amax, alpha(i));
      const near = x => Math.max(0, Math.min(N - 1, Math.round((x + L) / (2 * L) * (N - 1)))), mid = (N - 1) / 2;
      Pa.scale(-L, L, 0, 4); Pa.axes('', ''); Pa.vdash(-R / 2, COL.band); Pa.vdash(R / 2, COL.band); Pa.line(N, i => zs[i], s, COL.A, 3);
      Pa.dots(1, () => 0, () => s(mid), 5, COL.ink, '#fff');
      Pa.hoverTag(x => { const i = near(x); return 'z = ' + fixed(zs[i], 2) + '   s = ' + fixed(s(i), 2); }); Pa.present();
      Pb.scale(-L, L, 0, amax * 1.12); Pb.axes('', ''); xLabel(Pb, 'position on the axis z (bohr)'); Pb.vdash(-R / 2, COL.band); Pb.vdash(R / 2, COL.band);
      Pb.line(N, i => zs[i], alpha, COL.B, 3); Pb.dots(1, () => 0, () => alpha(mid), 5, COL.ink, '#fff');
      Pb.hoverTag(x => { const i = near(x); return 'z = ' + fixed(zs[i], 2) + '   α = ' + fixed(alpha(i), 2); }); Pb.present();
      $('rAl').innerHTML = SYS[sys][2] + ', distance between the nuclei ' + fixed(R, 1) + ' bohr. At the midpoint (dot): <i>s</i> = ' + fixed(s(mid), 2) + ' and α = ' + fixed(alpha(mid), alpha(mid) > 10 ? 0 : 2) + '.';
    }
    segmented('segAl', v => { sys = v; draw(); });
    Pa.onDraw = Pb.onDraw = draw; draw();
  },

  'self-interaction'() {
    const h = hydrogen(), row = (name, x, c, cls) => '<tr' + (cls ? ' class="hl"' : '') + '><td class="l">' + name + '</td><td>' + signed(h.J, 4) + '</td><td>' + fixed(x, 4) + '</td><td>' + fixed(c, 4) + '</td><td>' +
      signed(h.J + x + c, 4) + '</td></tr>';
    $('tH7').innerHTML = '<thead><tr><th class="l">hydrogen atom</th><th><i>J</i></th><th><i>E</i><sub>x</sub></th><th><i>E</i><sub>c</sub></th><th><i>J</i> + <i>E</i><sub>x</sub> + <i>E</i><sub>c</sub></th></tr></thead><tbody>' +
      row('LDA', h.pol.xLDA, h.pol.cLDA) + row('PBE', h.pol.xPBE, h.pol.cPBE) + row('exact', -h.J, 0, true) + '</tbody>';
  },
  'self-interaction-potential'() {
    const a = atomData('He'), P = new Plot('cSp'), N = 140, rs = lin(0.03, 5, N), rho = ks.radialProfile(a.c, rs).rho;
    const vh = ks.cached('s7vh', () => rs.map(r => 0.5 * ks.hartreePotential(a.c.mol, a.P, r, 0))), vx = i => 4 / 3 * CXD * Math.cbrt(rho[i]);
    const near = x => Math.max(0, Math.min(N - 1, Math.round((x - 0.03) / 4.97 * (N - 1))));
    function draw() {
      P.scale(0, 5, 0, 1.8); P.axes('', ''); xLabel(P, 'distance from the nucleus r (bohr)');
      P.line(N, i => rs[i], i => (rs[i] > 0.56 ? 1 / rs[i] : NaN), COL.ink2, 1.6, [5, 4]);
      P.line(N, i => rs[i], i => vh[i], COL.ink, 2.4); P.line(N, i => rs[i], vx, COL.A, 3);
      P.text('1/r', 0.75, 1.5, 'left', COL.ink, 'middle');
      P.hoverTag(x => { const i = near(x); return 'r = ' + fixed(rs[i], 2) + '   to be removed ' + fixed(vh[i], 3) + '   LDA removes ' + fixed(vx(i), 3); });
      P.present();
    }
    const at = r => { const i = near(r); return fixed(100 * vx(i) / vh[i], 0) + ' per cent at ' + r + ' bohr'; };
    $('rSp').innerHTML = 'Of the potential ½<i>v</i><sub>H</sub> that should be removed, the LDA removes ' + fixed(100 * vx(0) / vh[0], 0) + ' per cent at the nucleus, ' + at(1) + ', ' + at(2) + ' and ' + at(4) + '.';
    const e = m => ks.atom('He', m, 'large').last.eps[0];
    $('tH7').innerHTML = '<thead><tr><th class="l">method</th><th>H: energy</th><th>H: orbital energy</th><th>He: orbital energy</th></tr></thead><tbody>' +
      NAMES.map(m => '<tr><td class="l">' + METHOD[m].label + '</td><td>' + fixed(H_ATOM[m][0], 4) + '</td><td>' + fixed(H_ATOM[m][1], 4) + '</td><td>' + fixed(e(m), 4) + '</td></tr>').join('') +
      '<tr class="hl"><td class="l">exact</td><td>−0.5000</td><td>−0.5000</td><td>−0.9037</td></tr></tbody>';
    P.onDraw = draw; draw();
  },
  'delocalization'() {
    const h = hydrogen(), whole = { J: h.J, xc: h.pol.xLDA + h.pol.cLDA }, split = { J: h.J / 2, xc: 2 * (h.half.xLDA + h.half.cLDA) };
    [whole, split].forEach((q, k) => {
      $('dlT' + k).innerHTML = '<span class="num"><i>J</i> = ' + signed(q.J, 4) + '</span><span class="num"><i>E</i><sub>xc</sub><sup>LDA</sup> = ' + fixed(q.xc, 4) + '</span><span class="num">sum: ' + signed(q.J + q.xc, 4) + Eh + '</span>';
    });
    $('rDl').innerHTML = 'The exchange part alone: ' + fixed(h.pol.xLDA, 4) + Eh + ' for the whole cloud and 2 × ' + fixed(h.half.xLDA, 4) + ' = ' + fixed(2 * h.half.xLDA, 4) + Eh + ' for the two halves, which is ' +
      fixed(2 * h.half.xLDA / h.pol.xLDA, 2) + ' of it. With the LDA the divided electron is lower in energy by ' + fixed(whole.J + whole.xc - split.J - split.xc, 3) + Eh + ' (' +
      fixed((whole.J + whole.xc - split.J - split.xc) * KJ, 0) + '&nbsp;kJ&nbsp;mol<sup>−1</sup>); in reality both have the same energy.';
  },

  'stretched'() {
    const P = new Plot('cS7', { l: 86 }), RS = Array.from({ length: 34 }, (_, i) => (7 + i) / 10).concat(Array.from({ length: 24 }, (_, i) => 4.25 + 0.25 * i));
    const h2mol = R => ks.molecule([{ el: 'H', z: -R / 2 }, { el: 'H', z: R / 2 }], '6-31G');
    const scan = fun => ks.cached('s7scan|' + fun, () => { let D = null; return RS.map(R => { const c = new ks.Calc(h2mol(R), { functional: fun, nr: 50, na: 24, P: D || undefined }); c.run(); D = c.last.Pnew; return c.last.E; }); });
    const frame = () => { P.scale(0.7, 10, -1.2, -0.7); P.axes('', ''); xLabel(P, 'distance between the nuclei R (bohr)'); };
    frame(); P.message('calculating …'); P.present();
    later(() => {
      const cv = NAMES.map(scan), near = x => { let b = 0; for (let i = 1; i < RS.length; i++) if (Math.abs(RS[i] - x) < Math.abs(RS[b] - x)) b = i; return b; };
      function draw() {
        frame();
        P.hdash(-1, COL.ink2); P.text('two hydrogen atoms, exact', 9.9, -1.015, 'right', COL.ink, 'top');
        P.line(REF_R.length, i => REF_R[i], i => REF_E[i], COL.ink, 2.2);
        NAMES.forEach((m, s) => P.line(RS.length, i => RS[i], i => cv[s][i], METHOD[m].col, 3));
        P.hoverTag(x => { const i = near(x); return 'R = ' + fixed(RS[i], 2) + '   HF ' + fixed(cv[0][i], 3) + '   LDA ' + fixed(cv[1][i], 3) + '   PBE ' + fixed(cv[2][i], 3) + '   PBE0 ' + fixed(cv[3][i], 3); });
        P.present();
      }
      P.onDraw = draw; draw();
      const last = RS.length - 1, diff = (m, s) => cv[s][last] - TWO_H[m];
      $('tS7').innerHTML = '<thead><tr><th class="l">method</th><th><i>E</i> at 10 bohr</th><th>two H atoms</th><th>difference</th><th>in kJ mol<sup>−1</sup></th></tr></thead><tbody>' +
        NAMES.map((m, s) => '<tr><td class="l">' + METHOD[m].label + '</td><td>' + fixed(cv[s][last], 4) + '</td><td>' + fixed(TWO_H[m], 4) + '</td><td>' + signed(diff(m, s), 4) + '</td><td>' + signed(diff(m, s) * KJ, 0) + '</td></tr>').join('') +
        '<tr class="hl"><td class="l">nearly exact</td><td>' + fixed(REF_E[REF_E.length - 1], 4) + '</td><td>' + fixed(REF_2H, 4) + '</td><td>0.0000</td><td>0</td></tr></tbody>';
    });
  },
  'stretched-dft'() {
    const h = hydrogen(), J = 2 * h.J, row = (name, xc, cls) => '<tr' + (cls ? ' class="hl"' : '') + '><td class="l">' + name + '</td><td>' + fixed(xc, 4) + '</td><td>' + signed(J + xc, 4) + '</td><td>' + signed((J + xc) * KJ, 0) + '</td></tr>';
    $('tSd').innerHTML = '<thead><tr><th class="l">two hydrogen atoms far apart</th><th><i>E</i><sub>xc</sub></th><th>0.625 + <i>E</i><sub>xc</sub></th><th>in kJ mol<sup>−1</sup></th></tr></thead><tbody>' +
      row('exact exchange (Hartree–Fock)', -J / 2) + row('LDA', 2 * (h.unp.xLDA + h.unp.cLDA)) + row('PBE', 2 * (h.unp.xPBE + h.unp.cPBE)) + row('exact functional', -J, true) + '</tbody>';
  },

  'hybrid'() {
    const Pa = new Plot('cH7', { l: 86, b: 44 }), Pb = new Plot('cH7b', { l: 86 }), AS = Array.from({ length: 21 }, (_, i) => i / 20), IP = 0.903724;
    const he = a => ks.cached('s7hyb|' + a.toFixed(2), () => { const c = ks.scf(ks.molecule([{ el: 'He', z: 0 }], 'large'), { functional: 'hybrid', par: { a }, nr: 60 }); return { E: c.last.E, eps: c.last.eps[0] }; });
    const far = a => ks.cached('s7far|' + a.toFixed(2), () => { const c = new ks.Calc(ks.molecule([{ el: 'H', z: -5 }, { el: 'H', z: 5 }], '6-31G'), { functional: 'hybrid', par: { a }, nr: 50, na: 24 }); c.run(); return c.last.E + 1; });
    let sl;
    const frames = () => { Pa.scale(-0.04, 1.02, 0.5, 1); Pa.axes('', ''); Pb.scale(-0.04, 1.02, 0, 0.25); Pb.axes('', ''); xLabel(Pb, 'fraction of exact exchange a'); };
    function draw() {
      const a = sl.value();
      frames();
      Pa.hdash(IP, COL.ink2); Pa.line(AS.length, i => AS[i], i => -he(AS[i]).eps, COL.A, 3);
      Pa.dots(1, () => 0, () => -he(0).eps, 6, METHOD.PBE.col, '#fff'); Pa.dots(1, () => 0.25, () => -he(0.25).eps, 6, METHOD.PBE0.col, '#fff');
      Pa.text('PBE', 0.02, -he(0).eps + 0.04, 'left', COL.ink, 'bottom'); Pa.text('PBE0', 0.25, -he(0.25).eps + 0.04, 'center', COL.ink, 'bottom');
      Pa.onPresent = c => Pa.marker(c, a, -he(a).eps, 5.5, COL.ink); Pa.present();
      Pb.line(AS.length, i => AS[i], i => far(AS[i]), COL.B, 3);
      Pb.dots(1, () => 0, () => far(0), 6, METHOD.PBE.col, '#fff'); Pb.dots(1, () => 0.25, () => far(0.25), 6, METHOD.PBE0.col, '#fff');
      Pb.onPresent = c => Pb.marker(c, a, far(a), 5.5, COL.ink); Pb.present();
      $('mixA').style.width = (100 * a) + '%';
      $('rH7').innerHTML = 'With <i>a</i> = ' + fixed(a, 2) + ': helium, −ε = ' + fixed(-he(a).eps, 3) + Eh + ' (exact ' + fixed(IP, 3) + '); hydrogen molecule at 10 bohr, ' + fixed(far(a), 3) + Eh + ' or ' + fixed(far(a) * KJ, 0) +
        '&nbsp;kJ&nbsp;mol<sup>−1</sup> above two hydrogen atoms.';
    }
    sl = slider('sH7', 'vH7', v => fixed(v, 2), draw); sl.init();
    frames(); Pa.message('calculating …'); Pa.present(); Pb.present();
    later(() => { Pa.onDraw = Pb.onDraw = draw; draw(); });
  },
  'range-separation'() {
    const P = new Plot('cR7'), N = 241, xs = lin(0, 12, N);
    const F = [[METHOD.PBE0.col, () => 0.25], [COL.C, r => 0.25 * (1 - erf(0.11 * r))], [COL.A, r => 0.19 + 0.46 * erf(0.33 * r)], [COL.B, r => 0.167 + 0.833 * erf(0.30 * r)]];
    let sl;
    function draw() {
      const w = sl.value();
      P.scale(0, 12, 0, 1.05); P.axes('', ''); xLabel(P, 'distance r_12 between two electrons (bohr)');
      P.line(N, i => xs[i], i => erf(w * xs[i]), COL.ink, 2.2);
      for (const [col, f] of F) P.line(N, i => xs[i], i => f(xs[i]), col, 3);
      P.hoverTag(x => 'distance ' + fixed(x, 1) + '   PBE0 0.25   HSE06 ' + fixed(F[1][1](x), 2) + '   CAM-B3LYP ' + fixed(F[2][1](x), 2) + '   ωB97X-V ' + fixed(F[3][1](x), 2));
      P.present();
    }
    sl = slider('sR7', 'vR7', v => fixed(v, 2) + ' bohr<sup>−1</sup>; erf reaches 0.84 at 1/ω = ' + fixed(1 / v, 1) + ' bohr', draw); sl.init();
    P.onDraw = draw; draw();
  },

  'dispersion-correction'() {
    const P = new Plot('cD7', { l: 86 }), C6 = 64.3, N = 201, xs = lin(4, 12, N), RE = 7.10, DE = -0.45;
    const bare = R => -1000 * C6 / Math.pow(R, 6), damped = (R, R0) => -1000 * C6 / (Math.pow(R, 6) + Math.pow(R0, 6));
    let sl;
    function draw() {
      const R0 = sl.value();
      P.scale(4, 12, -1.6, 0.1); P.axes('', '', { zero: true }); xLabel(P, 'distance between the atoms R (bohr)');
      P.line(N, i => xs[i], i => bare(xs[i]), COL.ref, 2.4); P.line(N, i => xs[i], i => damped(xs[i], R0), COL.A, 3);
      P.dots(1, () => RE, () => DE, 5, COL.ink, '#fff');
      P.hoverTag(x => 'R = ' + fixed(x, 2) + '   not limited ' + fixed(bare(x), 3) + '   limited ' + fixed(damped(x, R0), 3));
      P.present();
      $('rD7').innerHTML = 'At 7.10 bohr, the distance of the minimum, −<i>C</i><sub>6</sub>/<i>R</i><sup>6</sup> is ' + fixed(bare(RE), 2) + '&nbsp;m<i>E</i><sub>h</sub>; the well is ' + fixed(-DE, 2) +
        '&nbsp;m<i>E</i><sub>h</sub> deep. With <i>R</i><sub>0</sub> = ' + fixed(R0, 1) + ' bohr the term is ' + fixed(damped(RE, R0), 2) + '&nbsp;m<i>E</i><sub>h</sub> there, and at short distances it approaches ' +
        fixed(damped(0, R0), 2) + '&nbsp;m<i>E</i><sub>h</sub> instead of growing without limit.';
    }
    sl = slider('sD7', 'vD7', v => fixed(v, 1) + ' bohr', draw); sl.init();
    P.onDraw = draw; draw();
  },

  'accuracy'() { DFT.wtmadChart('cA7', WTMAD); }
});
})();
