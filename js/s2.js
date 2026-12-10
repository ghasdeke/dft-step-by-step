/* Section 2: what the calculation takes over from Hartree–Fock theory. Figures of the pages, by page name. */
(function () {
'use strict';
const { $, COL, fixed, Plot, segmented, slider, matrixHtml, ks } = DFT;
const rgrid = (n, rmax) => Array.from({ length: n }, (_, i) => rmax * (i + 0.5) / n);
const key = (cls, html) => '<span class="key"><span class="sw ' + cls + '"></span><span>' + html + '</span></span>';
const EH = '&nbsp;<i>E</i><sub>h</sub>';
const sym = (s, i) => '<i>' + s + '</i><sub>' + i + '</sub>';
// the two basis functions of the helium atom (6-31G) at the distances rs from the nucleus
function basisAt(mol, rs) { const bg = ks.basisOnGrid(mol, ks.pointsOnLine(rs, rs.map(() => 0))); return [bg.f[0], bg.f[1]]; }
// a sum over the three different pairs of two basis functions, written out with its numbers: A11 B11 + 2 A12 B12 + A22 B22
const worked = (A, B, d) => fixed(A[0][0], 4) + ' × ' + fixed(B[0][0], d) + ' + 2 × ' + fixed(A[0][1], 4) + ' × ' + fixed(B[0][1], d) + ' + ' + fixed(A[1][1], 4) + ' × ' + fixed(B[1][1], d);
const paren = v => v < 0 ? '(' + fixed(v, 4) + ')' : fixed(v, 4);
const workedSigned = (A, B) => fixed(A[0][0], 4) + ' × ' + paren(B[0][0]) + ' + 2 × ' + fixed(A[0][1], 4) + ' × ' + paren(B[0][1]) + ' + ' + fixed(A[1][1], 4) + ' × ' + paren(B[1][1]);
const contract = (A, B) => A[0][0] * B[0][0] + 2 * A[0][1] * B[0][1] + A[1][1] * B[1][1];

DFT.figures({
  'basis'() {
    const RM = 4, N = 320, rs = rgrid(N, RM), c = ks.helium('LDA'), [f1, f2] = basisAt(c.mol, rs), P = new Plot('cB');
    const c1 = c.last.C[0][0], c2 = c.last.C[1][0];
    let mode = 'f';
    const at = x => Math.min(N - 1, Math.floor(x / RM * N));
    function draw() {
      P.scale(0, RM, 0, mode === 'f' ? 2 : 1.4);
      if (mode === 'f') {
        P.axes('distance from the nucleus r (bohr)', 'value of the basis function');
        P.line(N, i => rs[i], i => f1[i], COL.A, 3); P.line(N, i => rs[i], i => f2[i], COL.B, 3);
        $('kB').innerHTML = key('blue', 'χ<sub>1</sub> (a sum of three Gaussians)') + key('red', 'χ<sub>2</sub> (one Gaussian)');
        P.hoverTag(x => { const i = at(x); return 'r = ' + fixed(rs[i], 2) + '   χ₁ = ' + fixed(f1[i], 3) + '   χ₂ = ' + fixed(f2[i], 3); });
      } else {
        P.axes('distance from the nucleus r (bohr)', 'value of the function');
        P.line(N, i => rs[i], i => c1 * f1[i], COL.A, 2.4, [7, 5]); P.line(N, i => rs[i], i => c2 * f2[i], COL.B, 2.4, [7, 5]);
        P.line(N, i => rs[i], i => c1 * f1[i] + c2 * f2[i], COL.ink, 3);
        $('kB').innerHTML = key('dasha', fixed(c1, 3) + '&thinsp;χ<sub>1</sub>') + key('dashb', fixed(c2, 3) + '&thinsp;χ<sub>2</sub>') +
          key('black', 'φ = ' + fixed(c1, 3) + '&thinsp;χ<sub>1</sub> + ' + fixed(c2, 3) + '&thinsp;χ<sub>2</sub>');
        P.hoverTag(x => { const i = at(x); return 'r = ' + fixed(rs[i], 2) + '   φ = ' + fixed(c1 * f1[i] + c2 * f2[i], 3); });
      }
      P.present();
    }
    segmented('segB', v => { mode = v; draw(); });
    P.onDraw = draw; draw();
  },

  'density-matrix'() {
    const RM = 3, N = 300, rs = rgrid(N, RM), c = ks.helium('LDA'), l = c.last, [f1, f2] = basisAt(c.mol, rs), P = new Plot('cDM');
    const Pm = l.P, c1 = l.C[0][0], c2 = l.C[1][0];
    const a = i => Pm[0][0] * f1[i] * f1[i], b = i => 2 * Pm[0][1] * f1[i] * f2[i], d = i => Pm[1][1] * f2[i] * f2[i];
    function draw() {
      P.scale(0, RM, 0, 3.5); P.axes('distance from the nucleus r (bohr)', P.pw < 380 ? 'ρ' : 'ρ (electrons per bohr³)');
      P.line(N, i => rs[i], a, COL.A, 2.6); P.line(N, i => rs[i], b, COL.C, 2.6); P.line(N, i => rs[i], d, COL.B, 2.6);
      P.line(N, i => rs[i], i => a(i) + b(i) + d(i), COL.ink, 3);
      P.hoverTag(x => { const i = Math.min(N - 1, Math.floor(x / RM * N)); return 'r = ' + fixed(rs[i], 2) + '   ' + fixed(a(i), 3) + ' + ' + fixed(b(i), 3) + ' + ' + fixed(d(i), 3) + ' = ' + fixed(a(i) + b(i) + d(i), 3); });
      P.present();
    }
    P.onDraw = draw; draw();
    $('mDM').innerHTML = matrixHtml(Pm, 4, '<b>P</b>');
    $('rDM').innerHTML = 'With ' + sym('c', 1) + ' = ' + fixed(c1, 4) + ' and ' + sym('c', 2) + ' = ' + fixed(c2, 4) + ': ' + sym('P', 11) + ' = 2' + sym('c', 1) + '<sup>2</sup> = ' + fixed(Pm[0][0], 4) + ', ' +
      sym('P', 12) + ' = 2' + sym('c', 1) + sym('c', 2) + ' = ' + fixed(Pm[0][1], 4) + ', ' + sym('P', 22) + ' = 2' + sym('c', 2) + '<sup>2</sup> = ' + fixed(Pm[1][1], 4) + '.';
  },

  'overlap'() {
    const RM = 5, N = 320, rs = rgrid(N, RM), c = ks.helium('LDA'), [f1, f2] = basisAt(c.mol, rs), P = new Plot('cS'), S = c.ints.S, Pm = c.last.P;
    const w = i => 4 * Math.PI * rs[i] * rs[i], a = i => w(i) * f1[i] * f1[i], b = i => w(i) * f1[i] * f2[i], d = i => w(i) * f2[i] * f2[i];
    let top = 0; for (let i = 0; i < N; i++) top = Math.max(top, a(i), b(i), d(i));
    function draw() {
      P.scale(0, RM, 0, Math.ceil(top * 11) / 10); P.axes('distance from the nucleus r (bohr)', '4πr² × product');
      P.area(N, i => rs[i], b, 0, 'rgba(201,133,0,0.16)');
      P.line(N, i => rs[i], a, COL.A, 2.6); P.line(N, i => rs[i], d, COL.B, 2.6); P.line(N, i => rs[i], b, COL.C, 3);
      P.present();
    }
    P.onDraw = draw; draw();
    $('kS').innerHTML = key('blue', 'χ<sub>1</sub>χ<sub>1</sub>: area ' + sym('S', 11) + ' = ' + fixed(S[0][0], 4)) + key('c', 'χ<sub>1</sub>χ<sub>2</sub>: area ' + sym('S', 12) + ' = ' + fixed(S[0][1], 4)) +
      key('red', 'χ<sub>2</sub>χ<sub>2</sub>: area ' + sym('S', 22) + ' = ' + fixed(S[1][1], 4));
    $('mS').innerHTML = matrixHtml(S, 4, '<b>S</b>') + matrixHtml(Pm, 4, '<b>P</b>');
    $('rS').innerHTML = 'Number of electrons: <i>N</i> = ' + sym('P', 11) + sym('S', 11) + ' + 2' + sym('P', 12) + sym('S', 12) + ' + ' + sym('P', 22) + sym('S', 22) + ' = ' + worked(Pm, S, 4) +
      ' = ' + fixed(contract(Pm, S), 4) + '.';
  },

  'one-electron'() {
    const c = ks.helium('LDA'), I = c.ints, Pm = c.last.P;
    $('mOne').innerHTML = '<div class="mxrow">' + matrixHtml(I.T, 4, '<b>T</b>') + matrixHtml(I.V, 4, '<b>V</b><sup>ne</sup>') + '</div><div class="mxrow">' +
      matrixHtml(c.h, 4, '<b>h</b>') + matrixHtml(Pm, 4, '<b>P</b>') + '</div>';
    $('rOne').innerHTML = '<i>T</i><sub>s</sub> = ' + workedSigned(Pm, I.T) + ' = ' + fixed(contract(Pm, I.T), 4) + EH + '.<br><i>V</i><sub>ne</sub> = ' + workedSigned(Pm, I.V) + ' = ' +
      fixed(contract(Pm, I.V), 4) + EH + '.';
  },

  'two-electron'() {
    const I = ks.integrals(ks.molecule([{ el: 'He', z: 0 }], '6-31G')), ch = i => 'χ<sub>' + i + '</sub>';
    const rows = [[1, 1, 1, 1], [1, 1, 1, 2], [1, 1, 2, 2], [1, 2, 1, 2], [1, 2, 2, 2], [2, 2, 2, 2]].map(([a, b, d, e]) =>
      '<tr><td>(' + a + b + '|' + d + e + ')</td><td class="l">' + ch(a) + ch(b) + ' with ' + ch(d) + ch(e) + '</td><td>' + fixed(I.eri(a - 1, b - 1, d - 1, e - 1), 4) + '</td></tr>').join('');
    $('tEri').innerHTML = '<thead><tr><th>integral</th><th class="l">repulsion between the clouds</th><th>value (<i>E</i><sub>h</sub>)</th></tr></thead><tbody>' + rows + '</tbody>';
  },

  'coulomb'() {
    const c = ks.helium('LDA'), l = c.last, I = c.ints, Pm = l.P, e = [I.eri(0, 0, 0, 0), I.eri(0, 0, 0, 1), I.eri(0, 0, 1, 1)];
    $('mJ').innerHTML = matrixHtml(l.J, 4, '<b>J</b>') + matrixHtml(Pm, 4, '<b>P</b>');
    $('rJm').innerHTML = sym('J', 11) + ' = ' + sym('P', 11) + '&thinsp;(11|11) + 2' + sym('P', 12) + '&thinsp;(11|12) + ' + sym('P', 22) + '&thinsp;(11|22) = ' +
      fixed(Pm[0][0], 4) + ' × ' + fixed(e[0], 4) + ' + 2 × ' + fixed(Pm[0][1], 4) + ' × ' + fixed(e[1], 4) + ' + ' + fixed(Pm[1][1], 4) + ' × ' + fixed(e[2], 4) + ' = ' + fixed(l.J[0][0], 4) + EH +
      '.<br>Coulomb energy: <i>J</i> = ½&thinsp;(' + worked(Pm, l.J, 4) + ') = ' + fixed(l.eJ, 4) + EH + '.';
  },

  'hartree-potential'() {
    const RM = 4, N = 240, rs = rgrid(N, RM), c = ks.helium('LDA'), l = c.last, P = new Plot('cVH');
    const vh = rs.map(r => ks.hartreePotential(c.mol, l.P, r, 0)), vn = rs.map(r => -2 / r);
    function draw() {
      P.scale(0, RM, -6, 4); P.axes('distance from the nucleus r (bohr)', 'potential (hartree)', { zero: true });
      P.line(N, i => rs[i], i => vn[i], COL.ref, 2.4); P.line(N, i => rs[i], i => vh[i], COL.B, 3); P.line(N, i => rs[i], i => vn[i] + vh[i], COL.ink, 2.2);
      P.hoverTag(x => { const i = Math.min(N - 1, Math.floor(x / RM * N)); return 'r = ' + fixed(rs[i], 2) + '   nucleus ' + fixed(vn[i], 3) + '   electrons ' + fixed(vh[i], 3) + '   sum ' + fixed(vn[i] + vh[i], 3); });
      P.present();
    }
    P.onDraw = draw; draw();
  },

  'exchange-matrix'() {
    const l = ks.helium('HF').last;
    $('mK').innerHTML = matrixHtml(l.J, 4, '<b>J</b>') + matrixHtml(l.K, 4, '<b>K</b>');
    $('rK').innerHTML = 'Coulomb energy: <i>J</i> = ½&thinsp;∑&thinsp;' + sym('P', 'μν') + sym('J', 'μν') + ' = ' + fixed(l.eJ, 4) + EH + '. Exchange energy: <i>E</i><sub>x</sub> = −¼&thinsp;∑&thinsp;' +
      sym('P', 'μν') + sym('K', 'μν') + ' = ' + fixed(l.eK, 4) + EH + ', which is −<i>J</i>/2 as in section 1.';
  },

  'lowest-energy'() {
    const RM = 4, N = 240, rs = rgrid(N, RM), c0 = ks.helium('LDA'), mol = c0.mol, I = c0.ints;
    const calc = new ks.Calc(mol, { functional: 'LDA', ints: I, grid: c0.grid });
    const [f1, f2] = basisAt(mol, rs), Pa = new Plot('cPa'), Pb = new Plot('cPb');
    function state(w) {
      let c1 = 1 - w, c2 = w; const nrm = Math.sqrt(c1 * c1 + 2 * c1 * c2 * I.S[0][1] + c2 * c2); c1 /= nrm; c2 /= nrm;
      const P = [[2 * c1 * c1, 2 * c1 * c2], [2 * c1 * c2, 2 * c2 * c2]];
      return Object.assign({ c1, c2, P }, calc.build(P));
    }
    const NW = 200, curve = Array.from({ length: NW + 1 }, (_, i) => state(i / NW).E);
    let best = 0; for (let i = 1; i <= NW; i++) if (curve[i] < curve[best]) best = i;
    function draw(w) {
      const s = state(w), rho = i => s.P[0][0] * f1[i] * f1[i] + 2 * s.P[0][1] * f1[i] * f2[i] + s.P[1][1] * f2[i] * f2[i];
      const fr = i => 4 * Math.PI * rs[i] * rs[i] * rho(i);
      Pa.scale(0, RM, 0, 2.6); Pa.axes('distance from the nucleus r (bohr)', '4πr²ρ');
      Pa.area(N, i => rs[i], fr, 0, COL.fillA); Pa.line(N, i => rs[i], fr, COL.A, 3); Pa.present();
      Pb.scale(0, 1, -2.9, -1.9); Pb.axes('share of χ₂', 'energy (hartree)');
      Pb.line(NW + 1, i => i / NW, i => curve[i], COL.A, 3);
      Pb.onPresent = cx => Pb.marker(cx, w, s.E, 6.5, COL.ink);
      Pb.present();
      $('rP').innerHTML = sym('c', 1) + ' = ' + fixed(s.c1, 4) + ', ' + sym('c', 2) + ' = ' + fixed(s.c2, 4) + ': <i>T</i><sub>s</sub> + <i>V</i><sub>ne</sub> = ' + fixed(s.eT + s.eV, 4) + ', <i>J</i> = ' + fixed(s.eJ, 4) +
        ', <i>E</i><sub>xc</sub> = ' + fixed(s.eXC, 4) + ', together <i>E</i> = ' + fixed(s.E, 4) + EH + '. The lowest energy, ' + fixed(curve[best], 4) + EH + ', is reached at a share of ' + fixed(best / NW, 3) + '.';
    }
    const sl = slider('sW', 'vW', v => fixed(v, 3), draw);
    Pa.onDraw = Pb.onDraw = () => draw(sl.value()); draw(sl.init());
  }
});
})();
