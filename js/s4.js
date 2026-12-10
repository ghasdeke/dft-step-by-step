/* Section 4: the functional derivative. Figures of the pages, by page name. */
(function () {
'use strict';
const { $, PI, COL, fixed, sig, Plot, segmented, slider, ks } = DFT;
const X_ONLY = ks.functional('LDAx'), C43 = 4 / 3 * ks.CX;    // (4/3) C_x = (3/pi)^(1/3) = 0.9847
const ex = rho => -ks.CX * Math.pow(rho, 4 / 3), dex = rho => -C43 * Math.cbrt(rho);
const Eh = '&nbsp;<i>E</i><sub>h</sub>', B3 = '&nbsp;bohr<sup>3</sup>';
const sub = (s, i) => '<i>' + s + '</i><sub>' + i + '</sub>';
const PAIRS = [[0, 0], [0, 1], [1, 1]];

// the helium atom (LDA) on a grid of n radii: radii, weights (with the factor 4 pi) and densities at the radii
function atomGrid(n) {
  const c = ks.helium('LDA'), g = ks.radialBecke(n, 1), r = Array.from(g.r), w = r.map((_, i) => 4 * PI * g.w[i]);
  return { n, r, w, rho: Array.from(ks.radialProfile(c, r).rho) };
}
// A spherical atom on a fine grid of equally spaced radii, for curves and for the tests with added density.
// fun: the functional. v: the functional derivative de/drho - div(2 de/dsigma grad rho); vr: its first term alone
function fineAtom(c, fun, N, RM) {
  const h = RM / N, rs = Array.from({ length: N }, (_, i) => (i + 0.5) * h), d = ks.radialProfile(c, rs);
  const rho = Array.from(d.rho), dr = Array.from(d.gx), wt = rs.map(r => 4 * PI * r * r * h);
  const vr = new Float64Array(N), q = new Float64Array(N), v = new Float64Array(N);
  for (let i = 0; i < N; i++) { const o = ks.evalXC(fun, rho[i], dr[i] * dr[i]); vr[i] = o.vr; q[i] = rs[i] * rs[i] * 2 * o.vs * dr[i]; }
  for (let i = 0; i < N; i++) { const a = Math.max(0, i - 1), b = Math.min(N - 1, i + 1); v[i] = vr[i] - (q[b] - q[a]) / ((b - a) * h) / (rs[i] * rs[i]); }
  // the energy of the density rho + eps g, where g is a shell (see below)
  const energy = (eps, sh) => { let s = 0; for (let i = 0; i < N; i++) { const p = dr[i] + (sh ? eps * sh.dg[i] : 0); s += wt[i] * ks.evalXC(fun, rho[i] + (sh ? eps * sh.g[i] : 0), p * p).e; } return s; };
  // one electron in a thin spherical shell at r0: a Gaussian in r of width s, and its derivative
  const shell = (r0, s) => {
    const g = rs.map(r => Math.exp(-(r - r0) * (r - r0) / (2 * s * s))); let t = 0; for (let i = 0; i < N; i++) t += wt[i] * g[i];
    return { g: g.map(x => x / t), dg: g.map((x, i) => -(rs[i] - r0) / (s * s) * x / t) };
  };
  const mean = (f, sh) => { let s = 0; for (let i = 0; i < N; i++) s += wt[i] * f[i] * sh.g[i]; return s; };     // integral of f times the shell
  const at = r => Math.max(0, Math.min(N - 1, Math.round(r / h - 0.5)));
  return { N, h, rs, rho, dr, wt, vr, v, energy, shell, mean, at };
}
// the density matrix P with the elements ab and ba each changed by s / 2 (for a = b: the element changed by s)
function shifted(P, a, b, s) { const Q = P.map(r => r.slice()); Q[a][b] += s / 2; Q[b][a] += s / 2; return Q; }
// the derivative of f(P) with respect to the element ab of a symmetric matrix, from two values of f
function fromTwo(f, P, a, b) { const h = 1e-4; return (f(shifted(P, a, b, h)) - f(shifted(P, a, b, -h))) / (2 * h); }
const elem = (s, a, b, sup) => '<i>' + s + '</i><sub>' + (a + 1) + (b + 1) + '</sub>' + (sup ? '<sup>' + sup + '</sup>' : '');

DFT.figures({
  'many-variables'() {
    const G = atomGrid(12), n = G.n, Pa = new Plot('cMa', { b: 40 }), Pw = new Plot('cMw', { t: 10, b: 36 }), Pb = new Plot('cMb');
    const E0 = G.rho.reduce((s, v, i) => s + G.w[i] * ex(v), 0), xt = G.r.map((_, i) => ({ v: i + 1, label: String(i + 1) }));
    const top = 1.55 * Math.max(...G.rho), low = 1.9 * Math.min(...G.rho.map((v, i) => G.w[i] * ex(v)));
    const lw = G.w.map(Math.log10), w0 = Math.floor(Math.min(...lw)) - 0.4, w1 = Math.ceil(Math.max(...lw));
    const wt = [-8, -4, 0, 4, 8].filter(v => v > w0 && v <= w1).map(v => ({ v, label: v === 0 ? '1' : '10^' + String(v).replace('-', '−') }));
    let sk, sf;
    function draw() {
      const k = sk.value() - 1, f = sf.value(), rho = G.rho.map((v, i) => i === k ? v * f : v), t = rho.map((v, i) => G.w[i] * ex(v));
      const E = t.reduce((a, b) => a + b, 0), half = Math.min(22, Pa.pw / n * 0.34), q = k + 1;
      Pa.scale(0.3, n + 0.7, 0, top); Pa.axes('', '', { xTicks: xt, noGridX: true });
      for (let i = 0; i < n; i++) Pa.bar(i + 1, 0, rho[i], half, i === k ? COL.A : COL.band);
      if (f !== 1) { const g = Pa.g, y = Math.round(Pa.Y(G.rho[k])) + 0.5; g.strokeStyle = COL.ink; g.lineWidth = 1.3; g.setLineDash([4, 3]); g.beginPath(); g.moveTo(Pa.X(k + 1) - half - 5, y); g.lineTo(Pa.X(k + 1) + half + 5, y); g.stroke(); g.setLineDash([]); }
      Pa.hoverTag(x => { const i = Math.round(x) - 1; return i < 0 || i >= n ? '' : 'point ' + (i + 1) + ':   r = ' + sig(G.r[i], 3) + ' bohr   ρ = ' + sig(rho[i], 3); });
      Pa.present();
      Pw.scale(0.3, n + 0.7, w0, w1); Pw.axes('', '', { xTicks: xt, noGridX: true, yTicks: wt });
      for (let i = 0; i < n; i++) Pw.bar(i + 1, w0, lw[i], half, i === k ? COL.A : COL.band);
      Pw.hoverTag(x => { const i = Math.round(x) - 1; return i < 0 || i >= n ? '' : 'point ' + (i + 1) + ':   r = ' + sig(G.r[i], 3) + ' bohr   weight ' + sig(G.w[i], 3) + ' bohr³'; });
      Pw.present();
      Pb.scale(0.3, n + 0.7, low, 0); Pb.axes('grid point', '', { xTicks: xt, noGridX: true });
      for (let i = 0; i < n; i++) Pb.bar(i + 1, 0, t[i], half, i === k ? COL.A : COL.band);
      Pb.hoverTag(x => { const i = Math.round(x) - 1; return i < 0 || i >= n ? '' : 'point ' + (i + 1) + ':   e(ρ) = ' + sig(ex(rho[i]), 3) + '   term ' + fixed(t[i], 4) + ' hartree'; });
      Pb.present();
      $('rM4').innerHTML = 'Point ' + q + ' lies at <i>r</i> = ' + sig(G.r[k], 3) + ' bohr from the nucleus and has the weight ' + sub('w', q) + ' = ' + sig(G.w[k], 3) + B3 +
        '. In the helium atom the density there is ρ<sub>' + q + '</sub> = ' + sig(G.rho[k], 3) + ', the term of the point is ' + fixed(G.w[k] * ex(G.rho[k]), 4) + Eh + ', and the sum is <i>E</i><sub>x</sub> = ' + fixed(E0, 4) + Eh +
        '. With ρ<sub>' + q + '</sub> = ' + sig(rho[k], 3) + ' the term is ' + fixed(t[k], 4) + Eh + ' and the sum ' + fixed(E, 4) + Eh + ', a change of ' + fixed(E - E0, 4) + Eh + '.';
    }
    sk = slider('sMk', 'vMk', v => String(v), draw); sf = slider('sMf', 'vMf', v => fixed(v, 2), draw);
    sk.init(); sf.init(); Pa.onDraw = Pw.onDraw = Pb.onDraw = draw; draw();
  },

  'partial-derivative'() {
    const G = atomGrid(12), P = new Plot('cPD', { l: 92 }), E0 = G.rho.reduce((s, v, i) => s + G.w[i] * ex(v), 0), N = 200;
    let sk, sp;
    function draw() {
      const k = sk.value() - 1, r0 = G.rho[k], w = G.w[k], d = r0 * sp.value() / 100, slope = w * dex(r0), q = k + 1;
      const Ef = x => E0 + w * (ex(x) - ex(r0)), Et = x => E0 + slope * (x - r0), xs = i => 2 * r0 * i / (N - 1);
      const lo = Math.min(Ef(2 * r0), Et(2 * r0)), hi = Et(0), pad = 0.06 * (hi - lo);
      P.scale(0, 2 * r0, lo - pad, hi + pad); P.axes('density at the point k (electrons per cubic bohr)', 'Eₓ (hartree)');
      P.vdash(r0, COL.ink2);
      P.line(2, i => i * 2 * r0, i => Et(i * 2 * r0), COL.ink, 1.8); P.line(N, xs, i => Ef(xs(i)), COL.A, 3);
      P.onPresent = c => {
        P.marker(c, r0 + d, Et(r0 + d), 5.5, '#fff', COL.ink); P.marker(c, r0 + d, Ef(r0 + d), 6, COL.A);
        const x = P.hoverX(); if (x !== null) { P.vline(c, x, COL.ink2); P.tag(c, 'ρ = ' + sig(x, 3) + '   Eₓ = ' + fixed(Ef(x), 4) + '   tangent ' + fixed(Et(x), 4)); }
      };
      P.present();
      $('rPD').innerHTML = 'Point ' + q + ' at <i>r</i> = ' + sig(G.r[k], 3) + ' bohr: ∂<i>E</i><sub>x</sub>/∂ρ<sub>' + q + '</sub> = ' + sub('w', q) + '<i>e</i>′(ρ<sub>' + q + '</sub>) = ' +
        sig(w, 4) + B3 + ' × (' + fixed(dex(r0), 4) + Eh + ') = ' + fixed(slope, 4) + Eh + B3 + '. For Δρ<sub>' + q + '</sub> = ' + sig(d, 3) + ' electrons per cubic bohr the derivative predicts Δ<i>E</i><sub>x</sub> = ' + fixed(slope * d, 4) + Eh +
        ' (ring); the sum itself changes by ' + fixed(Ef(r0 + d) - E0, 4) + Eh + ' (dot).';
    }
    sk = slider('sPk', 'vPk', v => String(v), draw); sp = slider('sPd', 'vPd', v => (v > 0 ? '+' : '') + String(v).replace('-', '−') + ' %', draw);
    sk.init(); sp.init(); P.onDraw = draw; draw();
  },

  'functional-derivative'() {
    const sets = [12, 24, 48].map(atomGrid), cols = [COL.A, COL.B, COL.C], rad = [5.5, 4.6, 3.8], c = ks.helium('LDA');
    const Pa = new Plot('cFDa', { b: 44 }), Pb = new Plot('cFDb'), X0 = -2, X1 = 1.5, N = 300;
    const lr = i => X0 + (X1 - X0) * i / (N - 1), rs = Array.from({ length: N }, (_, i) => Math.pow(10, lr(i))), vx = Array.from(ks.radialProfile(c, rs).rho).map(dex);
    let low = 0; for (const G of sets) for (let i = 0; i < G.n; i++) low = Math.min(low, G.w[i] * dex(G.rho[i]));
    const xt = [{ v: -2, label: '0.01' }, { v: -1, label: '0.1' }, { v: 0, label: '1' }, { v: 1, label: '10' }];
    function draw() {
      Pa.scale(X0, X1, 1.12 * low, 0); Pa.axes('', 'hartree bohr³', { xTicks: xt });
      sets.forEach((G, s) => Pa.dots(G.n, i => Math.log10(G.r[i]), i => G.w[i] * dex(G.rho[i]), rad[s], cols[s], '#fff'));
      Pa.present();
      Pb.scale(X0, X1, -1.7, 0); Pb.axes('distance from the nucleus r (bohr)', 'hartree', { xTicks: xt });
      Pb.line(N, lr, i => vx[i], COL.ref, 2.4);
      sets.forEach((G, s) => Pb.dots(G.n, i => Math.log10(G.r[i]), i => dex(G.rho[i]), rad[s], cols[s], '#fff'));
      Pb.hoverTag(x => { const i = Math.max(0, Math.min(N - 1, Math.round((x - X0) / (X1 - X0) * (N - 1)))); return 'r = ' + sig(rs[i], 2) + ' bohr   vₓ = ' + fixed(vx[i], 3); });
      Pb.present();
    }
    Pa.onDraw = Pb.onDraw = draw; draw();
  },

  'bump'() {
    const RM = 4, c = ks.helium('LDA'), F = fineAtom(c, X_ONLY, 4000, 10), M = F.at(RM) + 1, E0 = F.energy(0), Pa = new Plot('cBa', { b: 44 }), Pb = new Plot('cBb');
    let eps = 0.1, sr;
    function draw() {
      const r0 = sr.value(), sh = F.shell(r0, 0.08), dE = F.energy(eps, sh) - E0, lin = eps * F.mean(F.v, sh), v0 = F.v[F.at(r0)];
      Pa.scale(0, RM, 0, 3.4); Pa.axes('', '4πr²ρ');
      Pa.line(M, i => F.rs[i], i => F.wt[i] / F.h * (F.rho[i] + eps * sh.g[i]), COL.A, 3); Pa.line(M, i => F.rs[i], i => F.wt[i] / F.h * F.rho[i], COL.ref, 2.2);
      Pa.present();
      Pb.scale(0, RM, -1.6, 0); Pb.axes('distance from the nucleus r (bohr)', 'hartree');
      Pb.vdash(r0, COL.ink2); Pb.line(M, i => F.rs[i], i => F.v[i], COL.A, 3);
      Pb.onPresent = cx => {
        Pb.marker(cx, r0, dE / eps, 6, COL.ink);
        const x = Pb.hoverX(); if (x !== null) { Pb.vline(cx, x, COL.ink2); Pb.tag(cx, 'r = ' + fixed(x, 2) + '   vₓ = ' + fixed(F.v[F.at(x)], 3)); }
      };
      Pb.present();
      $('rB4').innerHTML = 'Δ<i>n</i> = ' + sig(eps, 1) + ' electrons are added around <i>r</i><sub>0</sub> = ' + fixed(r0, 2) + ' bohr, where <i>v</i><sub>x</sub> = ' + fixed(v0, 4) + Eh +
        '. Prediction, ∫ <i>v</i><sub>x</sub> δρ d<b class="v">r</b>: ' + sig(lin, 4) + Eh + '. Change of the energy itself, Δ<i>E</i><sub>x</sub>: ' + sig(dE, 4) + Eh +
        ', that is ' + fixed(dE / eps, 4) + Eh + ' per added electron. The prediction differs from the change by ' + sig(100 * Math.abs(lin / dE - 1), 2) + '&nbsp;%.';
    }
    sr = slider('sBr', 'vBr', v => fixed(v, 2) + ' bohr', draw); sr.init();
    segmented('segBe', v => { eps = Number(v); draw(); });
    Pa.onDraw = Pb.onDraw = draw; draw();
  },

  'to-the-matrix'() {
    const RM = 4, N = 320, rs = Array.from({ length: N }, (_, i) => RM * (i + 0.5) / N), P = new Plot('cVM'), cols = [COL.A, COL.C, COL.B];
    const c = ks.helium('LDA'), l = c.last, d = ks.radialProfile(c, rs), f = d.bg.f;
    const vxc = rs.map((_, i) => ks.evalXC(c.fun, d.rho[i], d.sig[i]).vr);
    const curve = PAIRS.map(([a, b]) => rs.map((r, i) => 4 * PI * r * r * vxc[i] * f[a][i] * f[b][i]));
    let lo = 0; for (const cv of curve) for (const v of cv) lo = Math.min(lo, v);
    function draw() {
      P.scale(0, RM, Math.floor(lo * 5 - 0.5) / 5, 0.1); P.axes('distance from the nucleus r (bohr)', 'hartree per bohr', { zero: true });
      curve.forEach((cv, s) => P.line(N, i => rs[i], i => cv[i], cols[s], 3));
      P.hoverTag(x => { const i = Math.min(N - 1, Math.floor(x / RM * N)); return 'r = ' + fixed(rs[i], 2) + '   11: ' + fixed(curve[0][i], 3) + '   12: ' + fixed(curve[1][i], 3) + '   22: ' + fixed(curve[2][i], 3); });
      P.present();
    }
    const Exc = Q => ks.xcOnGrid(c.fun, c.grid, c.bg, Q).Exc;
    $('tVM').innerHTML = '<thead><tr><th>element</th><th>sum over the grid</th><th>from two energies</th></tr></thead><tbody>' + PAIRS.map(([a, b]) =>
      '<tr><td>' + elem('V', a, b, 'xc') + '</td><td>' + fixed(l.xc.Vxc[a][b], 6) + '</td><td>' + fixed(fromTwo(Exc, l.P, a, b), 6) + '</td></tr>').join('') + '</tbody>';
    $('rVM').innerHTML = 'Values in hartree. The last column is [<i>E</i><sub>xc</sub>(<i>P</i><sub>μν</sub> + 0.0001) − <i>E</i><sub>xc</sub>(<i>P</i><sub>μν</sub> − 0.0001)] / 0.0002, ' +
      'with all other elements of the density matrix kept. For the element 12 the two equal elements ' + sub('P', 12) + ' and ' + sub('P', 21) + ' each receive half of the change.';
    P.onDraw = draw; draw();
  },

  'energy-derivative'() {
    const c0 = ks.helium('LDA'), l = c0.last, calc = new ks.Calc(c0.mol, { functional: 'LDA', ints: c0.ints, grid: c0.grid }), E = Q => calc.build(Q).E;
    $('tED').innerHTML = '<thead><tr><th>element</th><th><i>h</i><sub>μν</sub></th><th><i>J</i><sub>μν</sub></th><th><i>V</i><sub>μν</sub><sup>xc</sup></th><th>sum, <i>F</i><sub>μν</sub></th><th>from two energies</th></tr></thead><tbody>' +
      PAIRS.map(([a, b]) => '<tr><td>' + (a + 1) + (b + 1) + '</td><td>' + fixed(c0.h[a][b], 5) + '</td><td>' + fixed(l.J[a][b], 5) + '</td><td>' + fixed(l.xc.Vxc[a][b], 5) + '</td><td>' + fixed(l.F[a][b], 5) +
        '</td><td>' + fixed(fromTwo(E, l.P, a, b), 5) + '</td></tr>').join('') + '</tbody>';
    $('rED').innerHTML = 'Values in hartree. The last column is the derivative ∂<i>E</i>/∂<i>P</i><sub>μν</sub> calculated as [<i>E</i>(<i>P</i><sub>μν</sub> + 0.0001) − <i>E</i>(<i>P</i><sub>μν</sub> − 0.0001)] / 0.0002, with all other elements of the density matrix kept ' +
      '(for the element 12, ' + sub('P', 12) + ' and ' + sub('P', 21) + ' each receive half of the change). The energy of the atom is <i>E</i> = ' + fixed(l.E, 5) + Eh + '.';
  },

  'lowest-condition'() {
    const c0 = ks.helium('LDA'), l = c0.last, S = c0.ints.S, calc = new ks.Calc(c0.mol, { functional: 'LDA', ints: c0.ints, grid: c0.grid }), P = new Plot('cLC', { l: 86 });
    // the orbital with the share s of the second basis function: coefficients (1 - s, s), normalized; dc: their derivatives with respect to s
    function state(s) {
      const u = [1 - s, s], du = [-1, 1], n2 = u[0] * u[0] + 2 * u[0] * u[1] * S[0][1] + u[1] * u[1], n = Math.sqrt(n2);
      const dn = (du[0] * (S[0][0] * u[0] + S[0][1] * u[1]) + du[1] * (S[1][0] * u[0] + S[1][1] * u[1])) / n;
      const cf = u.map(x => x / n), dc = u.map((x, i) => du[i] / n - x * dn / n2);
      const b = calc.build([[2 * cf[0] * cf[0], 2 * cf[0] * cf[1]], [2 * cf[0] * cf[1], 2 * cf[1] * cf[1]]]);
      const Fc = [0, 1].map(i => b.F[i][0] * cf[0] + b.F[i][1] * cf[1]), Sc = [0, 1].map(i => S[i][0] * cf[0] + S[i][1] * cf[1]);
      return { s, c: cf, E: b.E, Fc, Sc, slope: 4 * (dc[0] * Fc[0] + dc[1] * Fc[1]) };
    }
    const NW = 200, curve = Array.from({ length: NW + 1 }, (_, i) => state(i / NW).E);
    const y0 = Math.floor(Math.min(...curve) * 10 - 0.5) / 10, y1 = Math.ceil(Math.max(...curve) * 10) / 10;
    const sMin = l.C[1][0] / (l.C[0][0] + l.C[1][0]);
    let s = 0.3, sl;
    function draw() {
      const st = state(s), a = Math.max(0, s - 0.22), b = Math.min(1, s + 0.22), r = [0, 1].map(i => st.Fc[i] / st.Sc[i]);
      const two = (state(s + 1e-4).E - state(s - 1e-4).E) / 2e-4, same = Math.abs(r[0] - r[1]) < 5e-4;
      P.scale(0, 1, y0, y1); P.axes('share of χ₂ in the orbital', 'energy (hartree)');
      P.line(NW + 1, i => i / NW, i => curve[i], COL.A, 3);
      P.line(2, i => i ? b : a, i => st.E + st.slope * ((i ? b : a) - s), COL.ink, 2);
      P.onPresent = cx => {
        P.marker(cx, s, st.E, 6.5, COL.ink);
        const x = P.hoverX(); if (x !== null) { P.vline(cx, x, COL.ink2); P.tag(cx, 'share ' + fixed(x, 3) + '   E = ' + fixed(curve[Math.round(x * NW)], 4)); }
      };
      P.present();
      $('tLC').innerHTML = '<thead><tr><th>μ</th><th><i>c</i><sub>μ</sub></th><th>(<b>F</b>&thinsp;<b>c</b>)<sub>μ</sub></th><th>(<b>S</b>&thinsp;<b>c</b>)<sub>μ</sub></th><th>ratio (<b>F</b>&thinsp;<b>c</b>)<sub>μ</sub> / (<b>S</b>&thinsp;<b>c</b>)<sub>μ</sub></th></tr></thead><tbody>' +
        [0, 1].map(i => '<tr' + (same ? ' class="hl"' : '') + '><td>' + (i + 1) + '</td><td>' + fixed(st.c[i], 4) + '</td><td>' + fixed(st.Fc[i], 4) + '</td><td>' + fixed(st.Sc[i], 4) + '</td><td>' + fixed(r[i], 4) + '</td></tr>').join('') + '</tbody>';
      $('rLC').innerHTML = 'Share ' + fixed(s, 3) + ': <i>E</i> = ' + fixed(st.E, 5) + Eh + '. Slope of the curve calculated from <b>F</b>: ' + fixed(st.slope, 4) + Eh + '; from two energies: ' + fixed(two, 4) + Eh + '. ' +
        (same ? 'The two ratios agree and the slope is zero: this is the orbital of lowest energy. The common ratio, ' + fixed(r[0], 4) + Eh + ', is its orbital energy ε.'
          : 'The two ratios differ: <b>F</b>&thinsp;<b>c</b> is not a multiple of <b>S</b>&thinsp;<b>c</b>, and the energy can still be lowered.');
    }
    sl = slider('sLC', 'vLC', v => fixed(v, 3), v => { s = v; draw(); }); sl.init();
    $('bLC').addEventListener('click', () => { s = sMin; sl.set(sMin); $('vLC').innerHTML = fixed(sMin, 3); draw(); });
    P.onDraw = draw; draw();
  },

  'ks-potential'() {
    const RM = 3.5, N = 280, rs = Array.from({ length: N }, (_, i) => RM * (i + 0.5) / N), c = ks.helium('LDA'), l = c.last, P = new Plot('cVP');
    const vn = rs.map(r => -2 / r), vh = rs.map(r => ks.hartreePotential(c.mol, l.P, r, 0)), rho = ks.radialProfile(c, rs).rho, vxc = rs.map((_, i) => ks.evalXC(c.fun, rho[i], 0).vr);
    function draw() {
      P.scale(0, RM, -6, 3); P.axes('distance from the nucleus r (bohr)', 'potential (hartree)', { zero: true });
      P.line(N, i => rs[i], i => vn[i], COL.ref, 2.4); P.line(N, i => rs[i], i => vh[i], COL.B, 3); P.line(N, i => rs[i], i => vxc[i], COL.A, 3);
      P.line(N, i => rs[i], i => vn[i] + vh[i] + vxc[i], COL.ink, 2.2);
      P.hoverTag(x => { const i = Math.min(N - 1, Math.floor(x / RM * N)); return 'r = ' + fixed(rs[i], 2) + '   nuclei ' + fixed(vn[i], 2) + '   Hartree ' + fixed(vh[i], 2) + '   xc ' + fixed(vxc[i], 2) + '   sum ' + fixed(vn[i] + vh[i] + vxc[i], 2); });
      P.present();
    }
    P.onDraw = draw; draw();
    const a = -2, b = ks.hartreePotential(c.mol, l.P, 1, 0), x = ks.evalXC(c.fun, ks.radialProfile(c, [1]).rho[0], 0).vr;
    $('rVP').innerHTML = 'At <i>r</i> = 1 bohr: <i>v</i><sub>ne</sub> = ' + fixed(a, 3) + ', <i>v</i><sub>H</sub> = ' + fixed(b, 3) + ', <i>v</i><sub>xc</sub> = ' + fixed(x, 3) +
      ', and their sum <i>v</i><sub>KS</sub> = ' + fixed(a + b + x, 3) + Eh + '. At this distance the Hartree potential cancels most of the attraction to the nucleus (together ' + fixed(a + b, 3) + Eh + '), so that <i>v</i><sub>xc</sub> makes up the larger part of the sum.';
  },

  'gradient-derivative'() {
    const c = ks.helium('PBE'), F = fineAtom(c, c.fun, 4000, 10), sh = F.shell(1, 0.08), eps = 0.1, X0 = 0.6, X1 = 1.4, i0 = F.at(X0), M = F.at(X1) - i0 + 1;
    const Pa = new Plot('cGa', { b: 44 }), Pb = new Plot('cGb'), x = i => F.rs[i0 + i];
    function draw() {
      Pa.scale(X0, X1, 0, Math.ceil(F.rho[i0] * 20) / 20); Pa.axes('', 'ρ');
      Pa.line(M, x, i => F.rho[i0 + i] + eps * sh.g[i0 + i], COL.A, 3); Pa.line(M, x, i => F.rho[i0 + i], COL.ref, 2.4); Pa.present();
      Pb.scale(X0, X1, Math.floor(F.dr[i0] * 5) / 5, 0.2); Pb.axes('distance from the nucleus r (bohr)', 'dρ/dr', { zero: true });
      Pb.line(M, x, i => F.dr[i0 + i] + eps * sh.dg[i0 + i], COL.A, 3); Pb.line(M, x, i => F.dr[i0 + i], COL.ref, 2.4); Pb.present();
    }
    Pa.onDraw = Pb.onDraw = draw; draw();
  },

  'gradient-test'() {
    const RM = 3, c = ks.helium('PBE'), F = fineAtom(c, c.fun, 5000, 10), M = F.at(RM) + 1, P = new Plot('cGD');
    let lo = 0; for (let i = F.at(0.03); i < M; i++) lo = Math.min(lo, F.v[i], F.vr[i]);
    lo = Math.floor(lo * 2 - 0.2) / 2;
    let sr;
    function draw() {
      const r0 = sr.value(), sh = F.shell(r0, 0.05), e = 1e-5, num = (F.energy(e, sh) - F.energy(-e, sh)) / (2 * e), full = F.mean(F.v, sh), first = F.mean(F.vr, sh);
      P.scale(0, RM, lo, 0.4); P.axes('distance from the nucleus r (bohr)', 'hartree', { zero: true });
      P.vdash(r0, COL.ink2);
      P.line(M, i => F.rs[i], i => F.vr[i], COL.C, 2.4, [7, 5]); P.line(M, i => F.rs[i], i => F.v[i], COL.C, 3);
      P.onPresent = cx => {
        P.marker(cx, r0, num, 6.5, '#fff', COL.ink);
        const x = P.hoverX(); if (x !== null) { const i = F.at(x); P.vline(cx, x, COL.ink2); P.tag(cx, 'r = ' + fixed(x, 2) + '   both terms ' + fixed(F.v[i], 3) + '   first term ' + fixed(F.vr[i], 3)); }
      };
      P.present();
      $('rGD').innerHTML = 'A thin shell at <i>r</i><sub>0</sub> = ' + fixed(r0, 2) + ' bohr. Change of <i>E</i><sub>xc</sub> per added electron, from two energies: ' + fixed(num, 4) + Eh +
        '. The formula with both terms: ' + fixed(full, 4) + Eh + '; the first term alone: ' + fixed(first, 4) + Eh + '.';
    }
    sr = slider('sGr', 'vGr', v => fixed(v, 2) + ' bohr', draw); sr.init();
    P.onDraw = draw; draw();
  },

  'functional-delivers'() {
    const c = ks.helium('PBE'), l = c.last, d = ks.radialProfile(c, [1]), rho = d.rho[0], sg = d.sig[0], o = ks.evalXC(c.fun, rho, sg);
    $('rFD').innerHTML = 'An example: in the helium atom at 1 bohr from the nucleus, ρ = ' + fixed(rho, 4) + ' and σ = ' + fixed(sg, 4) + '. The functional PBE turns them into <i>e</i> = ' +
      fixed(o.e, 4) + ', ∂<i>e</i>/∂ρ = ' + fixed(o.vr, 4) + ' and ∂<i>e</i>/∂σ = ' + fixed(o.vs, 4) + ' (atomic units).';
    const Exc = Q => ks.xcOnGrid(c.fun, c.grid, c.bg, Q).Exc;
    $('tFD').innerHTML = '<thead><tr><th>element</th><th>sum over the grid</th><th>from two energies</th></tr></thead><tbody>' + PAIRS.map(([a, b]) =>
      '<tr><td>' + elem('V', a, b, 'xc') + '</td><td>' + fixed(l.xc.Vxc[a][b], 6) + '</td><td>' + fixed(fromTwo(Exc, l.P, a, b), 6) + '</td></tr>').join('') + '</tbody>';
  }
});
})();
