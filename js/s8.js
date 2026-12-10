/* Section 8: implementing a functional; functionals learned from data. Figures of the pages, by page name. */
(function () {
'use strict';
const { $, COL, fixed, sig, sigHtml, Plot, logTicks, segmented, slider, ks } = DFT;
const PI = Math.PI, KF = rho => Math.cbrt(3 * PI * PI * rho);

// ---------------------------------------------------------------- the exchange functional of PBE, line by line as on the pages
const KAPPA = 0.804, MU = 0.2195149727645171, CX = 0.75 * Math.cbrt(3 / PI);
const FX = s => 1 + KAPPA - KAPPA / (1 + MU * s * s / KAPPA);              // the enhancement factor as a function of s
function pbeLines(rho, sg) {
  const kf = KF(rho), den = 4 * kf * kf * rho * rho, s2 = sg / den, u = 1 + MU * s2 / KAPPA;         // line 1
  const F = 1 + KAPPA - KAPPA / u, dF = MU / (u * u), ddF = -2 * MU * MU / (KAPPA * u * u * u);      // line 2 (and the second derivative of F)
  const ex = -CX * Math.pow(rho, 4 / 3), e = ex * F;                                                   // line 3
  const t1 = 4 / 3 * e / rho, t2 = -8 / 3 * ex * dF * s2 / rho;                                        // the two terms of line 4
  return { kf, s2, F, dF, ex, e, t1, t2, vr: t1 + t2, vs: ex * dF / den,                              // lines 4 and 5
    d2: ex / (rho * rho) * (4 / 9 * F + 24 / 9 * dF * s2 + 64 / 9 * ddF * s2 * s2) };                 // the second derivative with respect to rho
}
const sigmaOf = (rho, s) => Math.pow(2 * KF(rho) * rho * s, 2);

// ---------------------------------------------------------------- a small neural network with one input
// y = c + v1 g(w1 x + b1) + v2 g(w2 x + b2) + ...; the parameters as one list p = [c, w1, b1, v1, w2, b2, v2, ...]
const G = z => 1 / (1 + Math.exp(-z));
const net = (p, x) => { let y = p[0]; for (let j = 1; j < p.length; j += 3) y += p[j + 2] * G(p[j] * x + p[j + 1]); return y; };
const netSlope = (p, x) => { let y = 0; for (let j = 1; j < p.length; j += 3) { const h = G(p[j] * x + p[j + 1]); y += p[j + 2] * p[j] * h * (1 - h); } return y; };
// the reference data of the example: the enhancement factor of PBE at s = 0, 0.1, ..., 3
const SREF = Array.from({ length: 31 }, (_, k) => k / 10), FREF = SREF.map(FX);
// D, the sum of the squared deviations from the reference data, and its derivatives with respect to all parameters
function deviation(p) {
  const n = p.length, grad = new Array(n).fill(0); let D = 0;
  for (let k = 0; k < SREF.length; k++) {
    const h = []; let y = p[0];
    for (let j = 1; j < n; j += 3) { const v = G(p[j] * SREF[k] + p[j + 1]); h.push(v); y += p[j + 2] * v; }
    const r = y - FREF[k]; D += r * r; grad[0] += 2 * r;
    for (let j = 1, i = 0; j < n; j += 3, i++) { const q = 2 * r * p[j + 2] * h[i] * (1 - h[i]); grad[j] += q * SREF[k]; grad[j + 1] += q; grad[j + 2] += 2 * r * h[i]; }
  }
  return { D, grad };
}
function largest(p, x1) { let d = 0; for (let k = 0; k <= 600; k++) { const s = x1 * k / 600; d = Math.max(d, Math.abs(net(p, s) - FX(s))); } return d; }
// the parameters for which D is smallest, for one, two and three steps
const FIT = {
  1: [0.8964, 1.47305, -1.97431, 0.72536],
  2: [0.964408, 1.62536, -3.16503, 0.439822, 3.07865, -2.849, 0.232973],
  3: [0.982291, 1.72643, -3.8981, 0.330267, 2.97149, -3.69074, 0.241313, 5.14487, -3.31217, 0.0899402]
};
const PNAMES = ['<i>c</i>', '<i>w</i><sub>1</sub>', '<i>b</i><sub>1</sub>', '<i>v</i><sub>1</sub>', '<i>w</i><sub>2</sub>', '<i>b</i><sub>2</sub>', '<i>v</i><sub>2</sub>',
  '<i>w</i><sub>3</sub>', '<i>b</i><sub>3</sub>', '<i>v</i><sub>3</sub>'];
function netFormula(p) {
  let t = '<i>y</i> = ' + fixed(p[0], 4);
  for (let j = 1; j < p.length; j += 3) t += ' + ' + fixed(p[j + 2], 4) + '&nbsp;<i>g</i>(' + fixed(p[j], 3) + '&nbsp;<i>s</i> ' + (p[j + 1] < 0 ? '−' : '+') + ' ' + fixed(Math.abs(p[j + 1]), 3) + ')';
  return t;
}

const FXH = '<i>F</i><sub>x</sub>', DFXH = '<i>F</i>′<sub>x</sub>', EXH = '<i>e</i><sub>x</sub><sup>LDA</sup>';

DFT.figures({
  'pbe-routine'() {
    let sr, ss;
    const row = (a, b, c) => '<tr><td class="l">' + a + '</td><td class="l">' + b + '</td><td>' + c + '</td></tr>';
    function show() {
      const rho = Math.pow(10, sr.value()), sg = sigmaOf(rho, ss.value()), L = pbeLines(rho, sg), o = ks.evalXC(ks.functional('PBEx'), rho, sg);
      $('tI8').innerHTML = '<thead><tr><th class="l">line</th><th class="l">quantity</th><th>value</th></tr></thead><tbody>' +
        row('input', 'ρ', sigHtml(rho, 4)) + row('input', 'σ = |∇ρ|<sup>2</sup>', sigHtml(sg, 4)) +
        row('1', '<i>k</i><sub>F</sub>', sigHtml(L.kf, 4)) + row('1', '<i>s</i><sup>2</sup>', fixed(L.s2, 4)) +
        row('2', FXH, sigHtml(L.F, 5)) + row('2', DFXH, sigHtml(L.dF, 5)) +
        row('3', EXH, sigHtml(L.ex, 5)) + row('3', '<i>e</i>', sigHtml(o.e, 5)) +
        row('4', '∂<i>e</i>/∂ρ', sigHtml(o.vr, 5)) + row('5', '∂<i>e</i>/∂σ', sigHtml(o.vs, 5)) + '</tbody>';
      $('rI8').innerHTML = 'Energy per electron at this point: <i>e</i>/ρ = ' + sigHtml(o.e / rho, 4) + '&nbsp;<i>E</i><sub>h</sub>. ' +
        'For the helium atom of section 5 the routine is called 60 times in every cycle, once for each grid point; for a molecule of 50 atoms it is called of the order of a million times in every cycle.';
    }
    sr = slider('sI8r', 'vI8r', v => sigHtml(Math.pow(10, v), 3) + ' electrons per bohr<sup>3</sup>', show); ss = slider('sI8s', 'vI8s', v => fixed(v, 2), show);
    sr.init(); ss.init(); show();
  },

  'pbe-derivative-rho'() {
    const rho = Math.pow(10, -0.5), L = pbeLines(rho, sigmaOf(rho, 1));
    const row = (a, b, c) => '<tr><td class="l">' + a + '</td><td class="l">' + b + '</td><td>' + c + '</td></tr>';
    $('tR8').innerHTML = '<thead><tr><th class="l">term</th><th class="l">what changes</th><th>value</th></tr></thead><tbody>' +
      row('(4/3) <i>e</i>/ρ', EXH + ', directly', fixed(L.t1, 4)) +
      row('−(8/3) ' + EXH + ' ' + DFXH + ' <i>s</i><sup>2</sup>/ρ', FXH + ', by way of <i>s</i><sup>2</sup>', '+' + fixed(L.t2, 4)) +
      row('sum: ∂<i>e</i>/∂ρ', '', fixed(L.vr, 4)) + '</tbody>';
  },

  'autodiff-example'() {
    let ss;
    const row = (a, b, c, d) => '<tr><td class="l">' + a + '</td><td>' + b + '</td><td class="l">' + c + '</td><td>' + d + '</td></tr>';
    function show() {
      const s = ss.value(), x = s * s, a = MU * x / KAPPA, da = MU / KAPPA, b = 1 + a, db = da, c = KAPPA / b, dc = -KAPPA * db / (b * b), F = 1 + KAPPA - c, dF = -dc;
      $('tA8').innerHTML = '<thead><tr><th class="l">operation</th><th>value</th><th class="l">rule for the derivative</th><th>derivative</th></tr></thead><tbody>' +
        row('input: <i>s</i><sup>2</sup>', fixed(x, 5), 'the input itself', '1') +
        row('<i>a</i> = μ<i>s</i><sup>2</sup>/κ', fixed(a, 5), '<i>a</i>′ = μ/κ', fixed(da, 5)) +
        row('<i>b</i> = 1 + <i>a</i>', fixed(b, 5), '<i>b</i>′ = <i>a</i>′', fixed(db, 5)) +
        row('<i>c</i> = κ/<i>b</i>', fixed(c, 5), '<i>c</i>′ = −κ<i>b</i>′/<i>b</i><sup>2</sup>', fixed(dc, 5)) +
        row(FXH + ' = 1 + κ − <i>c</i>', fixed(F, 5), DFXH + ' = −<i>c</i>′', fixed(dF, 5)) + '</tbody>';
      $('rA8').innerHTML = 'For comparison, the formula of line 2: ' + DFXH + ' = μ/(1 + μ<i>s</i><sup>2</sup>/κ)<sup>2</sup> = ' + fixed(MU / Math.pow(1 + MU * x / KAPPA, 2), 5) + '.';
    }
    ss = slider('sA8', 'vA8', v => fixed(v, 2) + ', so that <i>s</i><sup>2</sup> = ' + fixed(v * v, 4), show);
    ss.init(); show();
  },

  'routine-test'() {
    let name = 'PBEx', sr, ss;
    const rel = (a, b) => (a === 0 && b === 0) || !isFinite(a / b) ? '–' : (Math.abs(b / a - 1) < 1e-15 ? 'less than 10<sup>−15</sup>' : sigHtml(Math.abs(b / a - 1), 1));
    function show() {
      const rho = Math.pow(10, sr.value()), unit = sigmaOf(rho, 1), sg = unit * ss.value() * ss.value(), f = ks.functional(name), e = (r, g) => ks.evalXC(f, r, g).e;
      const o = ks.evalXC(f, rho, sg), h = 1e-5, dr = (e(rho * (1 + h), sg) - e(rho * (1 - h), sg)) / (2 * rho * h);
      const ds = Math.max(sg, unit) * h, dsg = sg - ds > 0 ? (e(rho, sg + ds) - e(rho, sg - ds)) / (2 * ds) : (-3 * o.e + 4 * e(rho, sg + ds) - e(rho, sg + 2 * ds)) / (2 * ds);
      const row = (a, b, c, d) => '<tr><td class="l">' + a + '</td><td>' + b + '</td><td>' + c + '</td><td>' + d + '</td></tr>';
      $('tT8').innerHTML = '<thead><tr><th class="l"></th><th>from the<br>routine</th><th>from two<br>values of <i>e</i></th><th>relative<br>difference</th></tr></thead><tbody>' +
        row('∂<i>e</i>/∂ρ', sigHtml(o.vr, 8), sigHtml(dr, 8), rel(o.vr, dr)) +
        row('∂<i>e</i>/∂σ', sigHtml(o.vs, 8), sigHtml(Math.abs(dsg) < 1e-300 ? 0 : dsg, 8), rel(o.vs, dsg)) + '</tbody>';
      $('rT8').innerHTML = 'The routine was called for ρ = ' + sigHtml(rho, 3) + ' and σ = ' + sigHtml(sg, 3) + ', where it returns <i>e</i> = ' + sigHtml(o.e, 6) + '.';
    }
    sr = slider('sT8r', 'vT8r', v => sigHtml(Math.pow(10, v), 3) + ' electrons per bohr<sup>3</sup>', show); ss = slider('sT8s', 'vT8s', v => fixed(v, 2), show);
    sr.init(); ss.init(); segmented('segT8', v => { name = v; show(); });
    show();
  },

  'finite-differences'() {
    const P = new Plot('cD8', { l: 86 }), rho = 0.3, sg = sigmaOf(rho, 1), f = ks.functional('PBEx'), e = r => ks.evalXC(f, r, sg).e, L = pbeLines(rho, sg), e0 = e(rho);
    const K = Array.from({ length: 49 }, (_, i) => -13 + i * 0.25), lg = x => Math.log10(Math.min(1e3, Math.max(1e-17, Math.abs(x))));
    const E1 = K.map(k => { const h = rho * Math.pow(10, k); return lg((e(rho + h) - e(rho - h)) / (2 * h) / L.vr - 1); });
    const E2 = K.map(k => { const h = rho * Math.pow(10, k); const v = lg((e(rho + h) - 2 * e0 + e(rho - h)) / (h * h) / L.d2 - 1); return v > -0.01 ? NaN : v; });   // errors of 100 per cent and more are not drawn
    function draw() {
      P.scale(-13.3, -0.7, -13, 0.6);
      P.axes('step h divided by ρ', 'relative error', { xTicks: logTicks(-13, -1, P.pw < 380 ? 4 : 2), yTicks: logTicks(-12, 0, 3) });
      P.line(K.length, i => K[i], i => E2[i], COL.B, 2); P.dots(K.length, i => K[i], i => E2[i], 3.2, COL.B);
      P.line(K.length, i => K[i], i => E1[i], COL.A, 2); P.dots(K.length, i => K[i], i => E1[i], 3.2, COL.A);
      P.hoverTag(x => { const i = Math.max(0, Math.min(K.length - 1, Math.round((x + 13) * 4))); return 'step ' + sig(Math.pow(10, K[i]), 2) + '   first ' + sig(Math.pow(10, E1[i]), 2) + '   second ' + (isFinite(E2[i]) ? sig(Math.pow(10, E2[i]), 2) : 'above 1'); });
      P.present();
    }
    const best = E => { let i = -1; for (let k = 0; k < K.length; k++) if (isFinite(E[k]) && (i < 0 || E[k] < E[i])) i = k; return i; };
    const b1 = best(E1), b2 = best(E2);
    $('rD8').innerHTML = 'Smallest error of the first derivative: ' + sigHtml(Math.pow(10, E1[b1]), 1) + ', with a step of ' + sigHtml(Math.pow(10, K[b1]), 1) + ' ρ. ' +
      'Smallest error of the second derivative: ' + sigHtml(Math.pow(10, E2[b2]), 1) + ', with a step of ' + sigHtml(Math.pow(10, K[b2]), 1) + ' ρ.';
    P.onDraw = draw; draw();
  },

  'fitted-to-learned'() {
    const P = new Plot('cF8', { l: 16, r: 16, t: 8 }), lg = Math.log10;
    const rows = [['B88 (1988)', 1], ['B3LYP (1993)', 3], ['B97 (1997)', 10], ['ωB97M-V (2016)', 12], ['Skala-1.1 (2026)', 385217]];
    function draw() {
      const n = rows.length, g = P.g, labels = ['1', '10', '100', '1000', '10^4', '10^5', '10^6'];
      P.scale(-0.4, 6.3, 0, n);
      P.axes('number of fitted parameters (logarithmic scale)', '', { noY: true, xTicks: labels.map((label, k) => ({ v: k, label })) });
      rows.forEach((r, i) => {
        const ym = P.Y(n - i - 0.5) + DFT.FS * 0.55, x = P.X(lg(r[1])), text = r[0] + ': ' + r[1].toLocaleString('en-GB');
        g.beginPath(); g.arc(x, ym, 6, 0, 2 * PI); g.fillStyle = COL.A; g.fill();
        g.font = DFT.FONT; g.fillStyle = COL.ink; g.textBaseline = 'bottom'; g.textAlign = 'left';
        const w = g.measureText(text).width;
        g.fillText(text, Math.max(P.m.l + 2, Math.min(P.W - P.m.r - w - 2, x - w / 2)), ym - 10);
      });
      P.present();
    }
    P.onDraw = draw; draw();
  },

  'neural-network'() {
    const P = new Plot('cN8'), N = 151, xs = Array.from({ length: N }, (_, i) => 3 * i / (N - 1));
    let n = '2';
    function draw() {
      const p = FIT[n];
      P.scale(0, 3, 0, 1.8); P.axes('reduced gradient s', '');
      P.line(2, i => 3 * i, () => p[0], COL.ink, 1.4, [5, 4]);
      for (let j = 1; j < p.length; j += 3) P.line(N, i => xs[i], i => p[j + 2] * G(p[j] * xs[i] + p[j + 1]), COL.D, 1.8);
      P.line(N, i => xs[i], i => FX(xs[i]), COL.C, 6); P.line(N, i => xs[i], i => net(p, xs[i]), COL.A, 2);
      P.hoverTag(x => 's = ' + fixed(x, 2) + '   PBE ' + fixed(FX(x), 4) + '   network ' + fixed(net(p, x), 4));
      P.present();
    }
    function show() {
      const p = FIT[n];
      $('rN8').innerHTML = netFormula(p) + '.<br>' + p.length + ' parameters; largest deviation from ' + FXH + ' between <i>s</i> = 0 and <i>s</i> = 3: ' + fixed(largest(p, 3), 4) + '.';
      draw();
    }
    segmented('segN8', v => { n = v; show(); });
    P.onDraw = draw; show();
  },

  'training-example'() {
    const P = new Plot('cT8'), N = 121, xs = Array.from({ length: N }, (_, i) => 3 * i / (N - 1)), ETA = 0.01, START = [1, 2, -3, 0, 3, -3, 0];
    let p = START.slice(), steps = 0;
    function draw() {
      P.scale(0, 3, 0.9, 1.7); P.axes('reduced gradient s', '');
      P.dots(SREF.length, i => SREF[i], i => FREF[i], 4, COL.C); P.line(N, i => xs[i], i => net(p, xs[i]), COL.A, 2.4);
      P.hoverTag(x => 's = ' + fixed(x, 2) + '   PBE ' + fixed(FX(x), 4) + '   network ' + fixed(net(p, x), 4));
      P.present();
    }
    function show() {
      const r = deviation(p);
      $('tP8').innerHTML = '<thead><tr><th class="l">parameter</th><th>value</th><th>∂<i>D</i>/∂<i>p</i></th><th>change in the next step</th></tr></thead><tbody>' +
        p.map((v, i) => '<tr><td class="l">' + PNAMES[i] + '</td><td>' + fixed(v, 4) + '</td><td>' + sigHtml(r.grad[i], 3) + '</td><td>' + sigHtml(-ETA * r.grad[i] || 0, 3) + '</td></tr>').join('') + '</tbody>';
      $('rP8').innerHTML = 'Steps carried out: ' + steps.toLocaleString('en-GB') + '. <i>D</i> = ' + sigHtml(r.D, 3) + '; largest deviation of the network from ' + FXH + ' between <i>s</i> = 0 and <i>s</i> = 3: ' + fixed(largest(p, 3), 4) + '.';
      draw();
    }
    $('bT8').addEventListener('click', ev => {
      const b = ev.target.closest('button'); if (!b) return;
      const n = Number(b.dataset.n);
      if (n === 0) { p = START.slice(); steps = 0; }
      else { for (let k = 0; k < n; k++) { const g = deviation(p).grad; for (let i = 0; i < p.length; i++) p[i] -= ETA * g[i]; } steps += n; }
      show();
    });
    P.onDraw = draw; show();
  },

  'training-difficulties'() {
    const P = new Plot('cX8'), N = 241, xs = Array.from({ length: N }, (_, i) => 6 * i / (N - 1)), p = FIT[2];
    function draw() {
      P.scale(0, 6, 0.9, 1.9); P.axes('reduced gradient s', 'enhancement factor');
      P.area(2, i => 3 * i, () => 1.9, 0.9, 'rgba(18, 68, 184, 0.08)');
      P.line(N, i => xs[i], i => FX(xs[i]), COL.C, 3); P.line(N, i => xs[i], i => net(p, xs[i]), COL.A, 2.4);
      P.text('range of the data', 1.5, 1.84, 'center', COL.ink, 'middle');
      P.hoverTag(x => 's = ' + fixed(x, 2) + '   PBE ' + fixed(FX(x), 4) + '   network ' + fixed(net(p, x), 4));
      P.present();
    }
    $('rX8').innerHTML = 'At <i>s</i> = 0 the slope of ' + FXH + ' is 0 and that of the network is ' + fixed(netSlope(p, 0), 3) + '. ' +
      'At <i>s</i> = 6, ' + FXH + ' = ' + fixed(FX(6), 3) + ' and the network gives ' + fixed(net(p, 6), 3) + '.';
    P.onDraw = draw; draw();
  },

  'skala-bound'() {
    const P = new Plot('cS8'), N = 121, zs = Array.from({ length: N }, (_, i) => -12 + 24 * i / (N - 1));
    function draw() {
      P.scale(-12, 12, -0.2, 2.2); P.axes('number z delivered by the network', 'factor f = 2g(z/2)');
      P.hdash(0, COL.ink2); P.hdash(2, COL.ink2);
      P.line(N, i => zs[i], i => 2 * G(zs[i] / 2), COL.A, 3);
      P.hoverTag(z => 'z = ' + fixed(z, 1) + '   f = ' + fixed(2 * G(z / 2), 3));
      P.present();
    }
    P.onDraw = draw; draw();
  },

  'skala-results'() { DFT.wtmadChart('cK8', DFT.WTMAD.concat([['DM21', 3.97, 4], ['Skala-1.1', 2.80, COL.A]])); },

  'learned-smoothness'() {
    const P = new Plot('cR8', { l: 92 }), N = 301, xs = Array.from({ length: N }, (_, i) => 3 * i / (N - 1));
    function draw() {
      P.scale(0, 3, -0.006, 0.006); P.axes('reduced gradient s', 'network − PBE', { zero: true });
      P.line(N, i => xs[i], i => net(FIT[2], xs[i]) - FX(xs[i]), COL.A, 2.4); P.line(N, i => xs[i], i => net(FIT[3], xs[i]) - FX(xs[i]), COL.B, 2.4);
      P.hoverTag(x => 's = ' + fixed(x, 2) + '   two steps ' + fixed(net(FIT[2], x) - FX(x), 4) + '   three steps ' + fixed(net(FIT[3], x) - FX(x), 4));
      P.present();
    }
    P.onDraw = draw; draw();
  }
});
})();
