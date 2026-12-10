/* Section 6: a molecule, forces and geometry. Figures of the pages, by page name. */
(function () {
'use strict';
const { $, COL, METHOD, fixed, Plot, symText, segmented, slider, later, ks } = DFT;
const Eh = '&nbsp;<i>E</i><sub>h</sub>', NAMES = ['HF', 'LDA', 'PBE', 'PBE0'];
const RS = Array.from({ length: 34 }, (_, i) => Math.round(7 + i) / 10);        // 0.7, 0.8, ..., 4.0 bohr
// nearly exact curve: full CI in the basis set cc-pVQZ from PySCF 2.13.1 (tools/h2_reference_curve.py), R = 0.6, 0.7, ..., 4.0
const REF = [-0.7680646, -0.9207565, -1.0189865, -1.0826995, -1.1236771, -1.1492526, -1.1641785, -1.1716323, -1.1737958, -1.1722018, -1.1679482, -1.1618342,
  -1.1544486, -1.14623, -1.1375077, -1.1285306, -1.1194882, -1.1105248, -1.1017512, -1.0932515, -1.0850894, -1.0773121, -1.0699535, -1.0630366, -1.0565754,
  -1.0505759, -1.0450378, -1.0399548, -1.0353159, -1.0311054, -1.0273043, -1.0238906, -1.0208399, -1.0181267, -1.0157242];
const MU = 918.5758, CM = 219474.63;                         // reduced mass of H2 in electron masses; hartree in wavenumbers
const NN = 82.387;                                           // one hartree per bohr in nanonewton
// dE/dR from PySCF 2.13.1 (analytic gradients, tools/pyscf_reference.py)
const PYSCF = { 1: { HF: -0.3252299, LDA: -0.3539513, PBE: -0.3398549, PBE0: -0.3351478 }, 2: { HF: 0.1020675, LDA: 0.0820791, PBE: 0.0871688, PBE0: 0.0920473 },
  3: { HF: 0.0937153, LDA: 0.0742139, PBE: 0.0747350, PBE0: 0.0807835 } };
const h2mol = R => ks.molecule([{ el: 'H', z: -R / 2 }, { el: 'H', z: R / 2 }], '6-31G');
// energies (and dE/dR) of H2 at a list of distances; each calculation starts from the density matrix of the one before
function scan(fun, grad) {
  return ks.cached('scan|' + fun + '|' + (grad ? 1 : 0), () => {
    let P = null;
    return RS.map(R => { const c = new ks.Calc(h2mol(R), { functional: fun, nr: 40, na: 16, P: P || undefined }); c.run(); P = c.last.Pnew; return { R, E: c.last.E, g: grad ? ks.bondGradient(c).total : 0 }; });
  });
}
const grad = (fun, R) => ks.bondGradient(ks.h2(fun, R)).total;
// the minimum of the curve of a method: bond length, energy, force constant
function minimum(fun) {
  return ks.cached('min|' + fun, () => {
    let R = 1.4;
    for (let it = 0; it < 12; it++) { const g = grad(fun, R), k = (grad(fun, R + 0.01) - g) / 0.01; R -= g / k; if (Math.abs(g) < 1e-8) break; }
    return { R, E: ks.h2(fun, R).last.E, k: (grad(fun, R + 0.01) - grad(fun, R - 0.01)) / 0.02 };
  });
}
const iOf = x => Math.max(0, Math.min(RS.length - 1, Math.round((x - RS[0]) * 10)));
const signed = (x, d) => (x > 0 ? '+' : '') + fixed(x, d);
// the label of the x axis with the symbols of the text
const xlab = (P, s) => { const g = P.g; g.fillStyle = COL.ink; g.textBaseline = 'bottom'; symText(g, s, P.m.l + P.pw / 2, P.H - 4, 'center'); };
const energyFrame = P => { P.scale(0.7, 4, -1.2, -0.8); P.axes('', ''); xlab(P, 'R (bohr)'); };

DFT.figures({
  'h2'() {
    const he = ks.helium('LDA'), m = ks.h2('LDA', 1.4), pairs = n => n * (n + 1) / 2;
    const row = (name, a, b) => '<tr><td class="l">' + name + '</td><td>' + a + '</td><td>' + b + '</td></tr>';
    $('tM6').innerHTML = '<thead><tr><th class="l"></th><th>helium atom</th><th>hydrogen molecule</th></tr></thead><tbody>' +
      row('basis functions', he.mol.n, m.mol.n) + row('rows and columns of the matrices', he.mol.n + ' × ' + he.mol.n, m.mol.n + ' × ' + m.mol.n) +
      row('different two-electron integrals', pairs(pairs(he.mol.n)), pairs(pairs(m.mol.n))) + row('grid points', he.grid.n, m.grid.n) +
      row('repulsion between the nuclei, <i>V</i><sub>nn</sub>', 'none', '1/<i>R</i> = ' + fixed(m.last.vnn, 4) + Eh) +
      row('cycles until convergence', he.history.length - 1, m.history.length - 1) + row('energy <i>E</i>', fixed(he.last.E, 4) + Eh, fixed(m.last.E, 4) + Eh) + '</tbody>';
  },

  'h2-curve'() {
    const P = new Plot('cC6', { l: 86 });
    energyFrame(P); P.message('calculating …'); P.present();
    later(() => {
      const cv = scan('LDA', false);
      let sl;
      function draw() {
        const R = sl.value(), c = ks.h2('LDA', R), E = c.last.E;
        energyFrame(P); P.line(RS.length, i => RS[i], i => cv[i].E, COL.A, 3);
        P.onPresent = cx => P.marker(cx, R, E, 6, COL.ink);
        P.present();
        $('rC6').innerHTML = '<i>R</i> = ' + fixed(R, 2) + ' bohr (' + fixed(R * DFT.BOHR * 100, 1) + ' pm): <i>E</i> = ' + fixed(E, 4) + Eh + ' after ' + (c.history.length - 1) +
          ' cycles. It contains the repulsion between the nuclei, <i>V</i><sub>nn</sub> = 1/<i>R</i> = ' + fixed(1 / R, 4) + Eh + '.';
      }
      sl = slider('sC6', 'vC6', v => fixed(v, 2) + ' bohr', draw); sl.init();
      P.onDraw = draw; draw();
    });
  },

  'h2-methods'() {
    const P = new Plot('cH2', { l: 86 });
    energyFrame(P); P.message('calculating …'); P.present();
    later(() => {
      const cv = NAMES.map(m => scan(m, false));
      function draw() {
        energyFrame(P);
        P.line(RS.length, i => RS[i], i => REF[i + 1], COL.ink, 2.2);
        NAMES.forEach((m, s) => P.line(RS.length, i => RS[i], i => cv[s][i].E, METHOD[m].col, 3));
        P.hoverTag(x => { const i = iOf(x); return 'R = ' + fixed(RS[i], 1) + '   HF ' + fixed(cv[0][i].E, 4) + '   LDA ' + fixed(cv[1][i].E, 4) + '   PBE ' + fixed(cv[2][i].E, 4) + '   PBE0 ' + fixed(cv[3][i].E, 4) + '   exact ' + fixed(REF[i + 1], 4); });
        P.present();
      }
      P.onDraw = draw; draw();
      $('tH2').innerHTML = '<thead><tr><th class="l">method</th><th>bond length (bohr)</th><th>energy at the minimum (<i>E</i><sub>h</sub>)</th></tr></thead><tbody>' +
        NAMES.map(m => { const q = minimum(m); return '<tr><td class="l">' + METHOD[m].label + '</td><td>' + fixed(q.R, 3) + '</td><td>' + fixed(q.E, 4) + '</td></tr>'; }).join('') +
        '<tr class="hl"><td class="l">exact</td><td>1.401</td><td>−1.1745</td></tr></tbody>';
    });
  },

  'force'() {
    const P = new Plot('cF6', { l: 86 });
    energyFrame(P); P.message('calculating …'); P.present();
    later(() => {
      const cv = scan('PBE', false);
      let sl;
      function draw() {
        const R = sl.value(), c = ks.h2('PBE', R), E0 = c.last.E, g0 = ks.bondGradient(c).total;
        energyFrame(P);
        P.line(RS.length, i => RS[i], i => cv[i].E, COL.A, 3); P.line(2, i => R + (i ? 0.5 : -0.5), i => E0 + g0 * (i ? 0.5 : -0.5), COL.ink, 2);
        P.onPresent = cx => P.marker(cx, R, E0, 5.5, COL.ink);
        P.present();
        $('rF6').innerHTML = 'At <i>R</i> = ' + fixed(R, 2) + ' bohr the slope is d<i>E</i>/d<i>R</i> = ' + signed(g0, 4) + Eh + ' per bohr. ' + (Math.abs(g0) < 2e-3 ? 'It is nearly zero: this distance is close to the bond length, and almost no force acts.' :
          'The force, −d<i>E</i>/d<i>R</i> = ' + signed(-g0, 4) + Eh + ' per bohr (' + fixed(Math.abs(g0) * NN, 1) + ' nN), ' + (g0 > 0 ? 'shortens the bond: the nuclei are pulled together.' : 'stretches the bond: the nuclei are pushed apart.'));
      }
      sl = slider('sF6', 'vF6', v => fixed(v, 2) + ' bohr', draw); sl.init();
      P.onDraw = draw; draw();
    });
  },

  'force-constant'() {
    const P = new Plot('cK6', { l: 86 }), frame = () => { P.scale(0.7, 4, -0.4, 0.15); P.axes('', '', { zero: true }); xlab(P, 'R (bohr)'); };
    frame(); P.message('calculating …'); P.present();
    later(() => {
      const cv = NAMES.map(m => scan(m, true));
      function draw() {
        frame();
        NAMES.forEach((m, s) => P.line(RS.length, i => RS[i], i => cv[s][i].g, METHOD[m].col, 3));
        P.hoverTag(x => { const i = iOf(x); return 'R = ' + fixed(RS[i], 1) + '   HF ' + fixed(cv[0][i].g, 4) + '   LDA ' + fixed(cv[1][i].g, 4) + '   PBE ' + fixed(cv[2][i].g, 4) + '   PBE0 ' + fixed(cv[3][i].g, 4); });
        P.present();
      }
      P.onDraw = draw; draw();
      const wn = k => Math.sqrt(k / MU) * CM;
      $('tK6').innerHTML = '<thead><tr><th class="l">method</th><th>bond length <i>R</i><sub>e</sub> (bohr)</th><th>force constant <i>k</i> (<i>E</i><sub>h</sub> bohr<sup>−2</sup>)</th><th>harmonic wavenumber (cm<sup>−1</sup>)</th></tr></thead><tbody>' +
        NAMES.map(m => { const q = minimum(m); return '<tr><td class="l nw">' + METHOD[m].label + '</td><td>' + fixed(q.R, 3) + '</td><td>' + fixed(q.k, 3) + '</td><td>' + fixed(wn(q.k), 0) + '</td></tr>'; }).join('') +
        '<tr class="hl"><td class="l">experiment</td><td>1.401</td><td>0.369</td><td>4401</td></tr></tbody>';
      const q = minimum('PBE');
      $('rK6').innerHTML = 'The wavenumber for PBE. The reduced mass of the hydrogen molecule is μ = ' + fixed(MU, 1) + ' electron masses, half the mass of a hydrogen atom. The energy of one quantum of the vibration is <i>h</i>ν = (<i>h</i>/2π)(<i>k</i>/μ)<sup>1/2</sup>. ' +
        'In atomic units <i>h</i>/2π = 1, so that <i>h</i>ν = (' + fixed(q.k, 4) + '/' + fixed(MU, 1) + ')<sup>1/2</sup> = ' + fixed(Math.sqrt(q.k / MU), 5) + Eh + '. An energy of 1' + Eh + ' corresponds to the wavenumber 219&nbsp;475&nbsp;cm<sup>−1</sup>, which gives ' + fixed(wn(q.k), 0) + '&nbsp;cm<sup>−1</sup>.';
    });
  },

  'two-gradients'() {
    const ZM = 3, N = 301, zs = Array.from({ length: N }, (_, i) => -ZM + 2 * ZM * i / (N - 1)), Pa = new Plot('cTa'), Pb = new Plot('cTb', { l: 86 });
    const cv = scan('PBE', false);
    let sz, sR;
    function draw() {
      const R = sR.value(), z0 = sz.value(), c = ks.h2('PBE', R), d = ks.alongLine(c, zs.map(() => 0), zs), at = ks.alongLine(c, [0], [z0]), r0 = at.rho[0], s0 = at.gz[0];
      const E0 = c.last.E, g0 = ks.bondGradient(c).total;
      Pa.scale(-ZM, ZM, 0, 0.6); Pa.axes('', ''); xlab(Pa, 'z (bohr)');
      for (const a of c.mol.atoms) Pa.vdash(a.z, COL.axis);
      Pa.line(N, i => zs[i], i => d.rho[i], COL.A, 3); Pa.line(2, i => z0 + (i ? 0.6 : -0.6), i => r0 + s0 * (i ? 0.6 : -0.6), COL.ink, 2);
      Pa.onPresent = cx => Pa.marker(cx, z0, r0, 5.5, COL.ink);
      Pa.present();
      Pb.scale(0.7, 4, -1.2, -0.8); Pb.axes('', ''); xlab(Pb, 'R (bohr)');
      Pb.line(RS.length, i => RS[i], i => cv[i].E, COL.A, 3); Pb.line(2, i => R + (i ? 0.45 : -0.45), i => E0 + g0 * (i ? 0.45 : -0.45), COL.ink, 2);
      Pb.onPresent = cx => Pb.marker(cx, R, E0, 5.5, COL.ink);
      Pb.present();
      $('rT6').innerHTML = 'Gradient of the density at <i>z</i> = ' + fixed(z0, 2) + ' bohr on the axis: ∂ρ/∂<i>z</i> = ' + fixed(s0, 4) + ' electrons per bohr<sup>4</sup> (ρ = ' + fixed(r0, 4) +
        ' electrons per bohr<sup>3</sup>).<br>Gradient of the energy at <i>R</i> = ' + fixed(R, 2) + ' bohr: d<i>E</i>/d<i>R</i> = ' + fixed(g0, 4) + Eh + ' per bohr (<i>E</i> = ' + fixed(E0, 4) + Eh + ').';
    }
    sz = slider('sTz', 'vTz', v => fixed(v, 2) + ' bohr', draw); sR = slider('sTR', 'vTR', v => fixed(v, 2) + ' bohr', draw);
    sz.init(); sR.init(); Pa.onDraw = Pb.onDraw = draw; draw();
  },

  'optimization'() {
    const P = new Plot('cO6', { l: 86 }), TOL = 3e-4, MAXSTEP = 0.5, K0 = 0.5, KMIN = 0.05;
    let fun = 'PBE', steps = [], done = false, sl;
    const point = R => ({ R, E: ks.h2(fun, R).last.E, g: grad(fun, R) });
    // the force constant and the step for the last geometry: est is the estimate from the last two gradients, k the value that is used
    function plan() {
      const n = steps.length, a = steps[n - 1];
      done = Math.abs(a.g) < TOL;
      if (n > 1) { const b = steps[n - 2]; a.est = (a.g - b.g) / (a.R - b.R); a.k = a.est > KMIN ? a.est : KMIN; } else { a.est = null; a.k = K0; }
      a.raw = -a.g / a.k; a.dR = done ? null : Math.max(-MAXSTEP, Math.min(MAXSTEP, a.raw));
    }
    function start() { steps = [point(sl.value())]; plan(); }
    function next() {
      if (done || steps.length > 40) return;
      const a = steps[steps.length - 1];
      steps.push(point(Math.max(0.5, a.R + a.dR))); plan();
    }
    function draw() {
      const cv = scan(fun, false), n = steps.length;
      energyFrame(P);
      P.line(RS.length, i => RS[i], i => cv[i].E, COL.band, 2.4);
      P.line(n, i => steps[i].R, i => steps[i].E, COL.ink, 1.3); P.dots(n, i => steps[i].R, i => steps[i].E, 5, METHOD[fun].col, '#fff');
      P.onPresent = cx => P.marker(cx, steps[n - 1].R, steps[n - 1].E, 6.5, COL.ink);
      P.present();
      $('tO6').innerHTML = '<thead><tr><th>geometry</th><th><i>R</i> (bohr)</th><th>d<i>E</i>/d<i>R</i> (<i>E</i><sub>h</sub> bohr<sup>−1</sup>)</th><th><i>k</i> from the last two gradients</th><th><i>k</i> used</th><th>step Δ<i>R</i> (bohr)</th></tr></thead><tbody>' +
        steps.map((s, i) => '<tr><td>' + (i + 1) + '</td><td>' + fixed(s.R, 4) + '</td><td>' + fixed(s.g, 5) + '</td><td>' + (s.dR === null ? '' : s.est === null ? 'guess' : fixed(s.est, 3)) + '</td><td>' + (s.dR === null ? '' : fixed(s.k, 3)) + '</td><td>' +
          (s.dR === null ? 'none' : fixed(s.dR, 3) + (Math.abs(s.raw) > MAXSTEP ? ' (limited)' : '')) + '</td></tr>').join('') + '</tbody>';
      $('rO6').innerHTML = done ? 'Converged at the ' + n + (n === 1 ? 'st' : n === 2 ? 'nd' : n === 3 ? 'rd' : 'th') + ' geometry: <i>R</i> = ' + fixed(steps[n - 1].R, 3) + ' bohr (' + fixed(steps[n - 1].R * DFT.BOHR * 100, 1) +
        ' pm), <i>E</i> = ' + fixed(steps[n - 1].E, 4) + Eh + '. This took ' + n + ' complete calculations with their gradients.' : 'At geometry ' + n + ' the gradient is still larger than the threshold. The next step is Δ<i>R</i> = −(' + fixed(steps[n - 1].g, 5) + ')/' + fixed(steps[n - 1].k, 3) + ' = ' +
        fixed(steps[n - 1].raw, 3) + ' bohr' + (Math.abs(steps[n - 1].raw) > MAXSTEP ? ', limited to ' + fixed(steps[n - 1].dR, 1) + ' bohr.' : '.');
      $('bO6n').disabled = $('bO6r').disabled = done;
    }
    sl = slider('sO6', 'vO6', v => fixed(v, 2) + ' bohr', () => { start(); draw(); }); sl.init();
    segmented('segO6', v => { fun = v; start(); draw(); });
    $('bO6n').addEventListener('click', () => { next(); draw(); });
    $('bO6r').addEventListener('click', () => { while (!done && steps.length <= 40) next(); draw(); });
    start(); P.onDraw = draw; draw();
  },

  'gradient-orbitals'() {
    const P = new Plot('cD6', { l: 86 }), R = 2, NT = 46, T0 = 0.3, T1 = 0.75, ts = i => T0 + (T1 - T0) * i / (NT - 1), DS = [0.4, 0.2, 0.1];
    // the energy for an orbital with the share t of the wide basis functions (functions 2 and 4), normalized at the distance of the calculation c
    const Eof = (c, t) => { const v = [1 - t, t, 1 - t, t], S = c.ints.S; let s = 0; for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) s += v[i] * S[i][j] * v[j]; return c.build(v.map(a => v.map(b => 2 * a * b / s))).E; };
    const share = c => { const C = c.last.C; return C[1][0] / (C[0][0] + C[1][0]); };
    const curve = d => ks.cached('h2-share|' + d, () => { const c = ks.h2('PBE', R + d); return Array.from({ length: NT }, (_, i) => Eof(c, ts(i))); });
    const frame = () => { P.scale(T0, T1, -1.14, -1.04); P.axes('', ''); xlab(P, 'share of the wide basis functions'); };
    frame(); P.message('calculating …'); P.present();
    later(() => {
      const c1 = ks.h2('PBE', R), t1 = share(c1), E1 = c1.last.E, y1 = curve(0);
      const info = d => { const c2 = ks.h2('PBE', R + d); return { d, t2: share(c2), E2: c2.last.E, keep: Eof(c2, t1) }; };
      let d = 0.2;
      function draw() {
        const q = info(d), y2 = curve(d);
        frame();
        P.vdash(t1, COL.band);
        P.line(NT, ts, i => y2[i], COL.C, 3); P.line(NT, ts, i => y1[i], COL.A, 3);
        P.dots(1, () => t1, () => E1, 5.5, COL.ink, '#fff'); P.dots(1, () => q.t2, () => q.E2, 5.5, COL.ink, '#fff');
        P.dots(1, () => t1, () => q.keep, 6, '#fff', COL.ink);
        P.present();
        $('rD6').innerHTML = 'From <i>R</i> = ' + fixed(R, 1) + ' to ' + fixed(R + d, 1) + ' bohr the share at the minimum changes from ' + fixed(t1, 3) + ' to ' + fixed(q.t2, 3) + ', and the energy at the minimum by ' + signed(q.E2 - E1, 5) + Eh +
          '. With the share of <i>R</i> kept, the energy at <i>R</i> + δ is higher than at its minimum by only ' + fixed(q.keep - q.E2, 5) + Eh + '.';
      }
      $('tD6').innerHTML = '<thead><tr><th>step δ (bohr)</th><th>change of the energy at the minimum (<i>E</i><sub>h</sub>)</th><th>cost of keeping the share of <i>R</i> (<i>E</i><sub>h</sub>)</th></tr></thead><tbody>' +
        DS.map(x => { const q = info(x); return '<tr><td>' + fixed(x, 1) + '</td><td>' + signed(q.E2 - E1, 6) + '</td><td>' + fixed(q.keep - q.E2, 6) + '</td></tr>'; }).join('') + '</tbody>';
      segmented('segD6', v => { d = Number(v); draw(); });
      P.onDraw = draw; draw();
    });
  },

  'gradient-parts'() {
    let fun = 'PBE', R = 2;
    function show() {
      const c = ks.h2(fun, R), g = ks.bondGradient(c), d = 2e-4, num = (ks.h2(fun, R + d).last.E - ks.h2(fun, R - d).last.E) / (2 * d);
      const row = (name, v, cls) => '<tr' + (cls ? ' class="' + cls + '"' : '') + '><td class="l">' + name + '</td><td>' + signed(v, 5) + '</td></tr>';
      $('tA6').innerHTML = '<thead><tr><th class="l">term of the energy and what changes in it</th><th>contribution to d<i>E</i>/d<i>R</i></th></tr></thead><tbody>' +
        row('<i>V</i><sub>nn</sub>: the repulsion between the nuclei, −1/<i>R</i><sup>2</sup>', g.nn) +
        row('∑ <i>P</i><sub>μν</sub><i>h</i><sub>μν</sub>: the nuclei that attract the density move', g.hf) +
        row('∑ <i>P</i><sub>μν</sub><i>h</i><sub>μν</sub>: the basis functions move', g.h) +
        row('Coulomb energy: the two-electron integrals change', g.J) +
        (c.fun.ax > 0 ? row('Hartree–Fock exchange energy: the two-electron integrals change', g.K) : '') +
        (c.dft ? row('<i>E</i><sub>xc</sub>: the basis functions at the grid points and the grid move', g.xc) : '') +
        row('normalization: −ε<sub>1</sub> ∑ <i>P</i><sub>μν</sub> d<i>S</i><sub>μν</sub>/d<i>R</i>', g.S) +
        row('sum', g.total, 'hl') + row('from two complete calculations at <i>R</i> ± 0.0002 bohr', num) + row('analytic gradient of the program PySCF', PYSCF[R][fun]) + '</tbody>';
      $('rA6').innerHTML = 'The first two rows, the forces of classical physics, give ' + signed(g.nn + g.hf, 4) + ' together. The other rows, which are due to the moving basis functions and to the normalization, add ' + signed(g.total - g.nn - g.hf, 4) +
        '. The orbital energy in the last term is ε<sub>1</sub> = ' + fixed(c.last.eps[0], 4) + Eh + '.';
    }
    segmented('segA6', v => { fun = v; show(); }); segmented('segA6R', v => { R = Number(v); show(); });
    show();
  }
});
})();
