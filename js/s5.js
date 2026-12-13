/* Section 5: the calculation step by step. Figures of the pages, by page name.
   The calculation that is followed is the helium atom with the LDA, the basis set 6-31G and 60 radial points. Its first
   record (history[0]) starts from P = 0, so that its matrix is h and its new density matrix is the first guess; the
   'first cycle' of the pages is history[1]. */
(function () {
'use strict';
const { $, PI, COL, METHOD, FONT, FS, HARTREE_KJ, fixed, sigHtml, Plot, barChart, symText, segmented, slider, matrixHtml, ks } = DFT;
const Eh = '&nbsp;<i>E</i><sub>h</sub>';
const NINE = [0, 9, 19, 24, 29, 34, 39, 49, 59];            // the grid points shown in the short tables
const G0 = 29;                                               // the grid point that is written out in full (point 30)
const EXACT = { E: -2.903724, IP: 0.903724 };      // non-relativistic, like all the calculations here
// energies of He+ from PySCF 2.13.1 (unrestricted calculations; see tools/pyscf_open_shell.py)
const HE_PLUS = { '6-31G': { HF: -1.9936178, LDA: -1.9363321, PBE: -1.9884240, PBE0: -1.9912053 }, large: { HF: -1.9999964, LDA: -1.9416999, PBE: -1.9937688, PBE0: -1.9967267 } };
const el = (a, b) => '<sub>' + (a + 1) + (b + 1) + '</sub>';
const num = (x, d) => (Math.abs(x) < 1e-3 && x !== 0) || Math.abs(x) >= 1e5 ? sigHtml(x, 3) : fixed(x, d);
const fac = (x, d) => Math.abs(x) < 1e-3 && x !== 0 ? '(' + sigHtml(x, 3) + ')' : x < 0 ? '(' + fixed(x, d) + ')' : fixed(x, d);   // a factor in a product
const signed = (x, d) => (x > 0 ? '+' : '') + fixed(x, d);
const rowsOf = n => n === '60' ? Array.from({ length: 60 }, (_, i) => i) : NINE;
const RM = 3.5, NR = 280, RS = Array.from({ length: NR }, (_, i) => RM * (i + 0.5) / NR);     // distances for the curves of the density
const radial = (c, P) => { const rho = ks.densityOnGrid(ks.basisOnGrid(c.mol, ks.pointsOnLine(RS, RS.map(() => 0))), P).rho; return i => 4 * PI * RS[i] * RS[i] * rho[i]; };
// the label of the x axis with the symbols of the text
const xlab = (P, s) => { const g = P.g; g.fillStyle = COL.ink; g.textBaseline = 'bottom'; symText(g, s, P.m.l + P.pw / 2, P.H - 4, 'center'); };
const cycleTicks = (P, n) => { const step = Math.max(1, Math.ceil(n / Math.max(3, Math.floor(P.pw / 46)))), t = []; for (let k = 1; k <= n; k += step) t.push({ v: k, label: String(k) }); return t; };
const FINAL = 'final value ';

DFT.figures({
  'prepared-once'() {
    const c = ks.helium('LDA'), I = c.ints, g = c.grid, f = c.bg.f, e = (a, b, d, k) => '(' + a + b + '|' + d + k + ') = ' + fixed(I.eri(a - 1, b - 1, d - 1, k - 1), 4);
    $('mEx').innerHTML = matrixHtml(I.S, 4, '<b>S</b>') + matrixHtml(c.h, 4, '<b>h</b>');
    $('nEx').innerHTML = 'Two-electron integrals: ' + [e(1, 1, 1, 1), e(1, 1, 1, 2), e(1, 1, 2, 2), e(1, 2, 1, 2), e(1, 2, 2, 2), e(2, 2, 2, 2)].join(', ') + '.';
    function table(n) {
      $('tEx').innerHTML = '<thead><tr><th>point <i>g</i></th><th><i>r</i><sub><i>g</i></sub></th><th><i>w</i><sub><i>g</i></sub></th><th>χ<sub>1</sub>(<i>r</i><sub><i>g</i></sub>)</th><th>χ<sub>2</sub>(<i>r</i><sub><i>g</i></sub>)</th></tr></thead><tbody>' +
        rowsOf(n).map(q => '<tr><td>' + (q + 1) + '</td><td>' + num(g.r[q], 4) + '</td><td>' + num(g.w[q], 4) + '</td><td>' + num(f[0][q], 4) + '</td><td>' + num(f[1][q], 4) + '</td></tr>').join('') + '</tbody>';
    }
    segmented('segEx', table); table('9');
  },

  'first-guess'() {
    const c = ks.helium('LDA'), G = c.history[0], H = c.history[1], P = new Plot('cG5'), y0 = radial(c, H.P), y1 = radial(c, c.last.P);
    const s = G.C[0][0] < 0 ? -1 : 1, c1 = s * G.C[0][0], c2 = s * G.C[1][0];
    $('mG5').innerHTML = matrixHtml(c.h, 4, '<b>h</b>') + '<span class="op">→</span><span>orbital of lower energy:<br><i>c</i><sub>1</sub> = ' + fixed(c1, 4) + ', <i>c</i><sub>2</sub> = ' + fixed(c2, 4) +
      '</span><span class="op">→</span>' + matrixHtml(H.P, 4, '<b>P</b>');
    $('rG5').innerHTML = '<i>P</i><sub>11</sub> = 2 × ' + fixed(c1, 4) + '<sup>2</sup> = ' + fixed(H.P[0][0], 4) + ', &ensp;<i>P</i><sub>12</sub> = 2 × ' + fixed(c1, 4) + ' × ' + fixed(c2, 4) + ' = ' + fixed(H.P[0][1], 4) +
      ', &ensp;<i>P</i><sub>22</sub> = 2 × ' + fixed(c2, 4) + '<sup>2</sup> = ' + fixed(H.P[1][1], 4) + '. Orbital energy of the guess: ' + fixed(G.eps[0], 4) + Eh + '.';
    function draw() {
      P.scale(0, RM, 0, 3.2); P.axes('', ''); xlab(P, 'r (bohr)');
      P.line(NR, i => RS[i], y1, COL.ref, 2.4); P.line(NR, i => RS[i], y0, COL.A, 3);
      P.hoverTag(x => { const i = Math.max(0, Math.min(NR - 1, Math.round(x / RM * NR - 0.5))); return 'r = ' + fixed(RS[i], 2) + ':   guess ' + fixed(y0(i), 3) + '   finished ' + fixed(y1(i), 3); });
      P.present();
    }
    P.onDraw = draw; draw();
  },

  'step-density'() {
    const c = ks.helium('LDA'), H = c.history[1], g = c.grid, f = c.bg.f, Pm = H.P, P = new Plot('cD5'), y0 = radial(c, Pm), rg = ks.densityOnGrid(c.bg, Pm).rho;
    let nel = 0, inside = 0; for (let q = 0; q < g.n; q++) { nel += g.w[q] * rg[q]; if (g.r[q] <= RM) inside++; }
    $('sD5').max = inside;
    $('mD5').innerHTML = matrixHtml(Pm, 4, '<b>P</b>') + '<span>the density matrix of the first guess</span>';
    const yq = q => 4 * PI * g.r[q] * g.r[q] * rg[q];
    let sl;
    function draw() {
      const q = sl.value() - 1, a = f[0][q], b = f[1][q];
      P.scale(0, RM, 0, 3.2); P.axes('', ''); xlab(P, 'r_g (bohr)');
      P.line(NR, i => RS[i], y0, COL.A, 1.6); P.dots(g.n, k => g.r[k], yq, 4.2, COL.A, '#fff');
      P.onPresent = cx => P.marker(cx, g.r[q], yq(q), 7, COL.B);
      P.present();
      $('rD5').innerHTML = 'Point <i>g</i> = ' + (q + 1) + ': &ensp;<i>r</i><sub><i>g</i></sub> = ' + num(g.r[q], 4) + ' bohr, &ensp;χ<sub>1</sub> = ' + num(a, 4) + ', &ensp;χ<sub>2</sub> = ' + num(b, 4) + '.<br>ρ<sub><i>g</i></sub> = ' +
        fixed(Pm[0][0], 4) + ' × ' + fac(a, 4) + '<sup>2</sup> + 2 × ' + fixed(Pm[0][1], 4) + ' × ' + fac(a, 4) + ' × ' + fac(b, 4) + ' + ' + fixed(Pm[1][1], 4) + ' × ' + fac(b, 4) + '<sup>2</sup><br>&ensp;&ensp;= ' +
        num(Pm[0][0] * a * a, 4) + ' + ' + num(2 * Pm[0][1] * a * b, 4) + ' + ' + num(Pm[1][1] * b * b, 4) + ' = ' + num(rg[q], 4) + ' electrons per bohr<sup>3</sup>.<br>Check over all 60 points: ∑ <i>w</i><sub><i>g</i></sub>ρ<sub><i>g</i></sub> = ' +
        fixed(nel, 6) + ' electrons.';
    }
    sl = slider('sD5', 'vD5', v => String(v), draw); sl.init();
    P.onDraw = draw; draw();
  },

  'step-xc'() {
    const c = ks.helium('LDA'), H = c.history[1], g = c.grid, xc = H.xc, q0 = G0, r = xc.rho[q0], x = ks.evalXC(ks.functional('LDAx'), r, 0), CX = 0.75 * Math.cbrt(3 / PI);
    $('rX5').innerHTML = 'Point <i>g</i> = ' + (q0 + 1) + ', ρ<sub><i>g</i></sub> = ' + fixed(r, 4) + '. Exchange part: <i>e</i><sub>x</sub> = −' + fixed(CX, 4) + ' × ' + fixed(r, 4) + '<sup>4/3</sup> = ' + fixed(x.e, 5) +
      ', derivative −(4/3) × ' + fixed(CX, 4) + ' × ' + fixed(r, 4) + '<sup>1/3</sup> = ' + fixed(x.vr, 4) + '. The correlation part adds ' + fixed(xc.e[q0] - x.e, 5) + ' and ' + fixed(xc.vr[q0] - x.vr, 4) +
      '.<br>Together: <i>e</i><sub><i>g</i></sub> = ' + fixed(xc.e[q0], 5) + ', &ensp;<i>v</i><sub><i>g</i></sub> = ' + fixed(xc.vr[q0], 4) + '.';
    function table(n) {
      $('tX5').innerHTML = '<thead><tr><th>point <i>g</i></th><th><i>r</i><sub><i>g</i></sub></th><th>ρ<sub><i>g</i></sub></th><th><i>e</i><sub><i>g</i></sub></th><th><i>v</i><sub><i>g</i></sub></th></tr></thead><tbody>' +
        rowsOf(n).map(q => '<tr' + (q === q0 ? ' class="hl"' : '') + '><td>' + (q + 1) + '</td><td>' + num(g.r[q], 4) + '</td><td>' + num(xc.rho[q], 4) + '</td><td>' + num(xc.e[q], 5) + '</td><td>' + num(xc.vr[q], 4) + '</td></tr>').join('') + '</tbody>';
    }
    segmented('segX5', table); table('9');
  },

  'step-vxc'() {
    const c = ks.helium('LDA'), H = c.history[1], g = c.grid, xc = H.xc, f = c.bg.f;
    let a = 0, b = 0, n = '9';
    function table() {
      const ab = '' + (a + 1) + (b + 1), prod = a === b ? 'χ<sub>' + (a + 1) + '</sub><sup>2</sup>' : 'χ<sub>' + (a + 1) + '</sub>χ<sub>' + (b + 1) + '</sub>', t = q => g.w[q] * xc.vr[q] * f[a][q] * f[b][q];
      let sum = 0; for (let q = 0; q < g.n; q++) sum += t(q);
      $('tV5').innerHTML = '<thead><tr><th>point <i>g</i></th><th><i>r</i><sub><i>g</i></sub></th><th><i>w</i><sub><i>g</i></sub></th><th><i>v</i><sub><i>g</i></sub></th><th>' + prod + '</th><th><i>w</i><sub><i>g</i></sub><i>v</i><sub><i>g</i></sub>' + prod + '</th></tr></thead><tbody>' +
        rowsOf(n).map(q => '<tr><td>' + (q + 1) + '</td><td>' + num(g.r[q], 4) + '</td><td>' + num(g.w[q], 4) + '</td><td>' + num(xc.vr[q], 4) + '</td><td>' + num(f[a][q] * f[b][q], 4) + '</td><td>' + num(t(q), 5) + '</td></tr>').join('') +
        '<tr class="hl"><td colspan="5" class="l">sum over all 60 points: <i>V</i><sub>' + ab + '</sub><sup>xc</sup></td><td>' + fixed(sum, 5) + '</td></tr></tbody>';
    }
    segmented('segV5', v => { [a, b] = v.split(',').map(Number); table(); }); segmented('segV5n', v => { n = v; table(); }); table();
    $('mV5').innerHTML = matrixHtml(xc.Vxc, 4, '<b>V</b><sup>xc</sup>');
  },

  'step-matrix'() {
    const c = ks.helium('LDA'), H = c.history[1], I = c.ints, P = H.P;
    $('mF5').innerHTML = matrixHtml(c.h, 4, '<b>h</b>') + '<span class="op">+</span>' + matrixHtml(H.J, 4, '<b>J</b>') + '<span class="op">+</span>' + matrixHtml(H.xc.Vxc, 4, '<b>V</b><sup>xc</sup>') +
      '<span class="op">=</span>' + matrixHtml(H.F, 4, '<b>F</b>');
    function show(v) {
      const [a, b] = v.split(',').map(Number), n = '' + (a + 1) + (b + 1), t = [[0, 0, 1], [0, 1, 2], [1, 1, 1]];
      $('rJ5').innerHTML = '<i>J</i><sub>' + n + '</sub> = ' + t.map(([k, l, m]) => (m === 2 ? '2' : '') + '<i>P</i>' + el(k, l) + ' (' + n + '|' + (k + 1) + (l + 1) + ')').join(' + ') + '<br>&ensp;&ensp;= ' +
        t.map(([k, l, m]) => (m === 2 ? '2 × ' : '') + fixed(P[k][l], 4) + ' × ' + fixed(I.eri(a, b, k, l), 4)).join(' + ') + ' = ' + fixed(H.J[a][b], 4) + Eh;
    }
    segmented('segJ5', show); show('0,0');
  },

  'step-energy'() {
    const c = ks.helium('LDA'), A = c.history[1], B = c.last, P = A.P, h = c.h;
    $('rE5').innerHTML = 'First cycle: ∑ <i>P</i><sub>μν</sub><i>h</i><sub>μν</sub> = <i>P</i><sub>11</sub><i>h</i><sub>11</sub> + 2<i>P</i><sub>12</sub><i>h</i><sub>12</sub> + <i>P</i><sub>22</sub><i>h</i><sub>22</sub><br>&ensp;&ensp;= ' +
      fixed(P[0][0], 4) + ' × ' + fac(h[0][0], 4) + ' + 2 × ' + fixed(P[0][1], 4) + ' × ' + fac(h[0][1], 4) + ' + ' + fixed(P[1][1], 4) + ' × ' + fac(h[1][1], 4) + ' = ' + fixed(A.eT + A.eV, 4) + Eh + '.';
    const row = (name, f, cls) => '<tr' + (cls ? ' class="' + cls + '"' : '') + '><td class="l">' + name + '</td><td>' + fixed(f(A), 4) + '</td><td>' + fixed(f(B), 4) + '</td></tr>';
    $('tE5').innerHTML = '<thead><tr><th class="l">term</th><th>first cycle</th><th>finished calculation</th></tr></thead><tbody>' +
      row('<i>T</i><sub>s</sub> + <i>V</i><sub>ne</sub> = ∑ <i>P</i><sub>μν</sub><i>h</i><sub>μν</sub>', r => r.eT + r.eV) +
      row('<i>J</i> = ½ ∑ <i>P</i><sub>μν</sub><i>J</i><sub>μν</sub>', r => r.eJ) +
      row('<i>E</i><sub>xc</sub> = ∑ <i>w</i><sub><i>g</i></sub><i>e</i><sub><i>g</i></sub>', r => r.eXC) +
      row('energy <i>E</i>, the sum of the three terms', r => r.E, 'hl') + '</tbody>';
  },

  'step-orbitals'() {
    const c = ks.helium('LDA'), H = c.history[1], F = H.F, S = c.ints.S, P = new Plot('cO5'), N = 200, e1 = H.eps[0], e2 = H.eps[1];
    const det = e => (F[0][0] - e) * (F[1][1] - e) - (F[0][1] - e * S[0][1]) * (F[0][1] - e * S[0][1]), X0 = e1 - 0.5, X1 = e2 + 0.5, xs = i => X0 + (X1 - X0) * i / (N - 1);
    let lo = 0; for (let i = 0; i < N; i++) lo = Math.min(lo, det(xs(i)));
    function draw() {
      P.scale(X0, X1, 1.15 * lo, -0.8 * lo); P.axes('', '', { zero: true }); xlab(P, 'ε');
      P.line(N, xs, i => det(xs(i)), COL.A, 3);
      P.dots(2, i => H.eps[i], () => 0, 6, COL.ink, '#fff');
      const g = P.g; g.font = FONT; g.fillStyle = COL.ink; g.textBaseline = 'bottom';          // the labels stand between the zeros, where the curve is below the line
      g.textAlign = 'left'; g.fillText('ε₁ = ' + fixed(e1, 4), P.X(e1) + 11, P.Y(0) - 7); g.textAlign = 'right'; g.fillText('ε₂ = ' + fixed(e2, 4), P.X(e2) - 11, P.Y(0) - 7);
      P.hoverTag(x => 'ε = ' + fixed(x, 3) + '   determinant ' + fixed(det(x), 4));
      P.present();
    }
    P.onDraw = draw; draw();
    const ratio = -(F[0][0] - e1) / (F[0][1] - e1 * S[0][1]), s = H.C[0][0] < 0 ? -1 : 1, c1 = s * H.C[0][0], c2 = s * H.C[1][0];
    $('rO5').innerHTML = 'For ε<sub>1</sub> = ' + fixed(e1, 4) + Eh + ' the first equation gives <i>c</i><sub>2</sub>/<i>c</i><sub>1</sub> = −' + fac(F[0][0] - e1, 4) + '/' + fac(F[0][1] - e1 * S[0][1], 4) + ' = ' + fixed(ratio, 4) +
      '. The normalization, <i>c</i><sub>1</sub><sup>2</sup> × (1 + 2 × ' + fixed(ratio, 4) + ' × ' + fixed(S[0][1], 4) + ' + ' + fixed(ratio, 4) + '<sup>2</sup>) = 1, then gives <i>c</i><sub>1</sub> = ' + fixed(c1, 4) +
      ' and <i>c</i><sub>2</sub> = ' + fixed(c2, 4) + '. The second orbital, with ε<sub>2</sub> = ' + fixed(e2, 4) + Eh + ', remains empty.';
    $('mO5').innerHTML = matrixHtml(H.P, 4, '<b>P</b> (start of the cycle)') + '<span class="op">→</span>' + matrixHtml(H.Pnew, 4, '<b>P</b> (new)');
  },

  'scf'() {
    const c0 = ks.helium('LDA'), Pf = c0.last.P[1][1], P = new Plot('cS5'), NMAX = 60;
    let calc;
    const fresh = () => { calc = new ks.Calc(c0.mol, { functional: 'LDA', ints: c0.ints, grid: c0.grid }); calc.step(); calc.step(); };   // the guess and the first cycle
    const finish = () => { while (!calc.converged && calc.history.length <= NMAX) calc.step(); };
    function draw() {
      const h = calc.history.slice(1), n = h.length, xmax = Math.max(10, n);
      P.scale(0.5, xmax + 0.5, 0, 0.8); P.axes('', '', { xTicks: cycleTicks(P, xmax) }); xlab(P, 'cycle');
      P.hdash(Pf, COL.ink);
      const g = P.g; g.font = FONT; g.fillStyle = COL.ink; g.textAlign = 'right'; g.textBaseline = 'top'; g.fillText(FINAL + fixed(Pf, 4), P.X(xmax + 0.5) - 8, P.Y(Pf) + 8);
      P.line(n, i => i + 1, i => h[i].P[1][1], COL.A, 2); P.dots(n, i => i + 1, i => h[i].P[1][1], 4.6, COL.A, '#fff');
      P.hoverTag(x => { const i = Math.round(x) - 1; return i < 0 || i >= n ? '' : 'cycle ' + (i + 1) + ':   P₂₂ = ' + fixed(h[i].P[1][1], 5) + '   distance from the final value ' + signed(h[i].P[1][1] - Pf, 5); });
      P.present();
      $('tS5').innerHTML = '<thead><tr><th>cycle</th><th><i>P</i><sub>22</sub> at the start</th><th><i>P</i><sub>22</sub> of the new orbital</th><th>energy <i>E</i></th><th>change of <i>E</i></th><th>largest change in <b>P</b></th></tr></thead><tbody>' +
        h.map((r, i) => '<tr><td>' + (i + 1) + '</td><td>' + fixed(r.P[1][1], 5) + '</td><td>' + fixed(r.Pnew[1][1], 5) + '</td><td>' + fixed(r.E, 6) + '</td><td>' + (i ? sigHtml(r.dE, 2) : '') + '</td><td>' + sigHtml(r.dP, 2) + '</td></tr>').join('') + '</tbody>';
      $('rS5').innerHTML = calc.converged ? 'Converged after ' + n + ' cycles: <i>E</i> = ' + fixed(calc.last.E, 8) + Eh + ', ε<sub>1</sub> = ' + fixed(calc.last.eps[0], 6) + Eh + '.' :
        n >= NMAX ? 'Not converged after ' + NMAX + ' cycles.' : 'Cycle ' + n + ': the density matrix of the new orbital still differs from the one with which the cycle began.';
      $('bNext').disabled = $('bRun').disabled = calc.converged || n >= NMAX;
    }
    $('bNext').addEventListener('click', () => { if (!calc.converged) calc.step(); draw(); });
    $('bRun').addEventListener('click', () => { finish(); draw(); });
    $('bReset').addEventListener('click', () => { fresh(); draw(); });
    fresh(); finish(); P.onDraw = draw; draw();
  },

  'scf-damping'() {
    const c0 = ks.helium('LDA'), Pf = c0.last.P[1][1], P = new Plot('cM5'), NS = 12, SHARES = [0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5];
    // all cycles of a calculation in which the share a of the old density matrix is mixed in
    const run = a => ks.cached('he-mix|' + a, () => { const c = new ks.Calc(c0.mol, { functional: 'LDA', ints: c0.ints, grid: c0.grid, damp: a }); c.step(); c.step(); while (!c.converged && c.history.length <= 300) c.step(); return c.history.slice(1); });
    const h0 = run(0), pct = a => fixed(100 * a, 0) + ' %';
    let sm;
    function draw() {
      const a = sm.value(), h = run(a), n0 = Math.min(NS, h0.length), n = Math.min(NS, h.length);
      P.scale(0.5, NS + 0.5, 0, 0.8); P.axes('', '', { xTicks: cycleTicks(P, NS) }); xlab(P, 'cycle');
      P.hdash(Pf, COL.ink);
      const g = P.g; g.font = FONT; g.fillStyle = COL.ink; g.textAlign = 'right'; g.textBaseline = 'top'; g.fillText(FINAL + fixed(Pf, 4), P.X(NS + 0.5) - 8, P.Y(Pf) + 8);
      P.line(n0, i => i + 1, i => h0[i].P[1][1], COL.ref, 2.4); P.dots(n0, i => i + 1, i => h0[i].P[1][1], 3.6, COL.ref, '#fff');
      P.line(n, i => i + 1, i => h[i].P[1][1], COL.A, 3); P.dots(n, i => i + 1, i => h[i].P[1][1], 4.6, COL.A, '#fff');
      P.hoverTag(x => { const i = Math.round(x) - 1; return i < 0 || i >= NS ? '' : 'cycle ' + (i + 1) + ':   without mixing ' + (i < h0.length ? fixed(h0[i].P[1][1], 4) : '–') + '   with ' + pct(a) + ' ' + (i < h.length ? fixed(h[i].P[1][1], 4) : '–'); });
      P.present();
      $('rM5').innerHTML = 'With a share of ' + pct(a) + ' of the old matrix the calculation converges after ' + h.length + ' cycles; without mixing it needs ' + h0.length + '.';
    }
    $('tM5').innerHTML = '<thead><tr><th class="l">share <i>a</i> of the old matrix</th>' + SHARES.map(a => '<th>' + pct(a) + '</th>').join('') + '</tr></thead><tbody><tr><td class="l">cycles needed</td>' +
      SHARES.map(a => '<td>' + run(a).length + '</td>').join('') + '</tr></tbody>';
    sm = slider('sMix', 'vMix', pct, draw); sm.init();
    P.onDraw = draw; draw();
  },

  'result'() {
    const P = new Plot('cR5', { t: 26, b: 44 }), names = ['HF', 'LDA', 'PBE', 'PBE0'];
    let basis = '6-31G';
    function draw() {
      const cs = names.map(m => ks.atom('He', m, basis)), err = cs.map(c => c.last.E - EXACT.E);
      P.scale(0, 4, -0.005, 0.09); P.axes('', '', { xTicks: names.map((m, i) => ({ v: i + 0.5, label: P.pw < 430 ? m : METHOD[m].label })), noGridX: true, zero: true });
      const g = P.g, half = Math.min(40, P.pw / 4 * 0.3);
      names.forEach((m, i) => { P.bar(i + 0.5, 0, err[i], half, METHOD[m].col); g.font = FONT; g.fillStyle = COL.ink; g.textAlign = 'center'; g.textBaseline = 'bottom'; g.fillText(fixed(err[i], 4), P.X(i + 0.5), P.Y(err[i]) - 4); });
      P.hoverTag(x => { const i = Math.floor(x); return i < 0 || i > 3 ? '' : METHOD[names[i]].label + ':   E = ' + fixed(cs[i].last.E, 4) + '   error ' + fixed(err[i], 4); });
      P.present();
      $('tR5').innerHTML = '<thead><tr><th class="l">method</th><th>energy <i>E</i> (<i>E</i><sub>h</sub>)</th><th>error (<i>E</i><sub>h</sub>)</th><th>error (kJ mol<sup>−1</sup>)</th></tr></thead><tbody>' +
        names.map((m, i) => '<tr><td class="l">' + METHOD[m].label + '</td><td>' + fixed(cs[i].last.E, 4) + '</td><td>' + fixed(err[i], 4) + '</td><td>' + fixed(err[i] * HARTREE_KJ, 0) + '</td></tr>').join('') +
        '<tr class="hl"><td class="l">exact</td><td>' + fixed(EXACT.E, 4) + '</td><td></td><td></td></tr></tbody>';
    }
    segmented('segR5', v => { basis = v; draw(); });
    P.onDraw = draw; draw();
  },

  'lda-error-helium'() {
    const lda = ks.atom('He', 'LDA', 'large'), hf = ks.atom('He', 'HF', 'large'), L = lda.last, R = hf.last, P = new Plot('cL5', { t: 26, b: 44 });
    const Ex = ks.xcOnGrid(ks.functional('LDAx'), lda.grid, lda.bg, L.P).Exc, Ec = L.eXC - Ex, ExR = R.eK, EcR = EXACT.E - R.E;
    const rows = [['exchange energy <i>E</i><sub>x</sub>', Ex, ExR], ['correlation energy <i>E</i><sub>c</sub>', Ec, EcR], ['<i>E</i><sub>x</sub> + <i>E</i><sub>c</sub>', Ex + Ec, ExR + EcR],
      ['other terms, <i>T</i><sub>s</sub> + <i>V</i><sub>ne</sub> + <i>J</i>', L.eT + L.eV + L.eJ, R.eT + R.eV + R.eJ], ['energy <i>E</i>', L.E, EXACT.E]];
    $('tL5').innerHTML = '<thead><tr><th class="l">part of the energy</th><th>LDA</th><th>reference</th><th>LDA − reference</th></tr></thead><tbody>' +
      rows.map((r, i) => '<tr' + (i === 4 ? ' class="hl"' : '') + '><td class="l">' + r[0] + '</td><td>' + fixed(r[1], 4) + '</td><td>' + fixed(r[2], 4) + '</td><td>' + signed(r[1] - r[2], 4) + '</td></tr>').join('') + '</tbody>';
    $('rL5').innerHTML = 'Exchange: ' + fixed(Ex, 3) + ' instead of ' + fixed(ExR, 3) + Eh + ', that is, ' + fixed(100 * (1 - Ex / ExR), 0) + ' per cent too small in magnitude. Correlation: ' + fixed(Ec, 3) + ' instead of ' + fixed(EcR, 3) + Eh +
      ', that is, ' + fixed(Ec / EcR, 1) + ' times too large.';
    const bars = [0, 1, 3, 4], labs = ['E_x', 'E_c', 'other terms', 'E'], cols = [COL.A, COL.A, COL.ref, COL.ink];
    function draw() {
      P.scale(0, 4, -0.1, 0.2); P.axes('', '', { xTicks: bars.map((_, i) => ({ v: i + 0.5, label: '' })), noGridX: true, zero: true });
      const g = P.g, half = Math.min(40, P.pw / 4 * 0.3);
      bars.forEach((k, i) => {
        const d = rows[k][1] - rows[k][2];
        P.bar(i + 0.5, 0, d, half, cols[i]); g.font = FONT; g.fillStyle = COL.ink; g.textAlign = 'center'; g.textBaseline = d >= 0 ? 'bottom' : 'top'; g.fillText(signed(d, 3), P.X(i + 0.5), P.Y(d) + (d >= 0 ? -4 : 5));
        g.textBaseline = 'top'; symText(g, labs[i], P.X(i + 0.5), P.H - P.m.b + 10, 'center');
      });
      P.present();
    }
    P.onDraw = draw; draw();
  },

  'orbital-energy-sum'() {
    const c = ks.helium('LDA'), A = c.history[1], B = c.last, tr = ks.trace2, pv = tr(B.P, B.xc.Vxc);
    const row = (name, a, la, b, lb, cls) => '<tr' + (cls ? ' class="' + cls + '"' : '') + '><td class="l">' + name + '</td><td>' + la + ' = ' + fixed(a, 4) + '</td><td>' + lb + ' = ' + fixed(b, 4) + '</td></tr>';
    $('tQ5').innerHTML = '<thead><tr><th class="l">part</th><th>in the energy <i>E</i></th><th>in the sum of the orbital energies</th></tr></thead><tbody>' +
      row('kinetic energy and attraction to the nucleus', B.eT + B.eV, '<i>T</i><sub>s</sub> + <i>V</i><sub>ne</sub>', B.eT + B.eV, '<i>T</i><sub>s</sub> + <i>V</i><sub>ne</sub>') +
      row('repulsion between the electrons', B.eJ, '<i>J</i>', 2 * B.eJ, '2<i>J</i>') +
      row('exchange and correlation', B.eXC, '<i>E</i><sub>xc</sub>', pv, '∫ <i>v</i><sub>xc</sub>ρ d<b class="v">r</b>') +
      row('sum', B.E, '<i>E</i>', B.eT + B.eV + 2 * B.eJ + pv, '∑ <i>P</i><sub>μν</sub><i>F</i><sub>μν</sub>', 'hl') + '</tbody>';
    $('rQ5').innerHTML = 'Check with the orbital energy of step 5: 2ε<sub>1</sub> = 2 × (' + fixed(B.eps[0], 4) + ') = ' + fixed(2 * B.eps[0], 4) + Eh + ', the sum of the right-hand column.<br>The two agree only in the finished calculation. ' +
      'In the first cycle, <b>F</b> belongs to the density matrix of the guess and ε<sub>1</sub> to the new orbital: there ∑ <i>P</i><sub>μν</sub><i>F</i><sub>μν</sub> = ' + fixed(tr(A.P, A.F), 4) + ' and 2ε<sub>1</sub> = ' + fixed(2 * A.eps[0], 4) + Eh + '.';
  },

  'ionization-energy'() {
    const P = new Plot('cI5', { t: 26, b: 44 }), names = ['HF', 'LDA', 'PBE', 'PBE0'], cs = names.map(m => ks.atom('He', m, 'large'));
    const ip = cs.map((c, i) => HE_PLUS.large[names[i]] - c.last.E), me = cs.map(c => -c.last.eps[0]);
    function draw() {
      const series = [{ values: ip, color: COL.A }, { values: me, color: COL.C }];
      barChart(P, names.map(m => P.pw < 430 ? m : METHOD[m].label), series, { y0: 0, y1: 1.1, labels: false });
      P.hdash(EXACT.IP, COL.ink);
      const g = P.g, slot = P.pw / 4, bw = Math.min(64, slot * 0.72 / 2);                 // the values, on white so that the dashed line does not cross them
      g.font = (slot < 150 ? Math.round(FS * 0.82) : FS) + 'px ' + DFT.FAM; g.textAlign = 'center'; g.textBaseline = 'bottom';
      series.forEach((sr, k) => sr.values.forEach((v, i) => {
        const t = fixed(v, 3), x = P.X(i + 0.5) + (k - 0.5) * (bw + 2), y = P.Y(v) - 4, w = g.measureText(t).width;
        g.fillStyle = '#fff'; g.fillRect(x - w / 2 - 2, y - FS - 1, w + 4, FS + 3); g.fillStyle = COL.ink; g.fillText(t, x, y);
      }));
      g.font = FONT;
      P.hoverTag(x => { const i = Math.floor(x); return i < 0 || i > 3 ? '' : METHOD[names[i]].label + ':   difference ' + fixed(ip[i], 4) + '   −ε₁ ' + fixed(me[i], 4) + '   exact ' + fixed(EXACT.IP, 4); });
      P.present();
    }
    P.onDraw = draw; draw();
    $('tI5').innerHTML = '<thead><tr><th class="l">method</th><th><i>E</i>(He)</th><th><i>E</i>(He<sup>+</sup>)</th><th><i>E</i>(He<sup>+</sup>) − <i>E</i>(He)</th><th>−ε<sub>1</sub></th></tr></thead><tbody>' +
      names.map((m, i) => '<tr><td class="l">' + METHOD[m].label + '</td><td>' + fixed(cs[i].last.E, 4) + '</td><td>' + fixed(HE_PLUS.large[m], 4) + '</td><td>' + fixed(ip[i], 4) + '</td><td>' + fixed(me[i], 4) + '</td></tr>').join('') +
      '<tr class="hl"><td class="l">exact</td><td>' + fixed(EXACT.E, 4) + '</td><td>' + fixed(-2, 4) + '</td><td>' + fixed(EXACT.IP, 4) + '</td><td></td></tr></tbody>';
  }
});
})();
