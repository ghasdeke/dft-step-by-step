/* Section 3: the exchange–correlation energy and the grid. Figures of the pages, by page name. */
(function () {
'use strict';
const { $, PI, COL, fixed, sig, sigHtml, Plot, fitCanvas, segmented, slider, logTicks, ks } = DFT;
const rgrid = (n, rmax) => Array.from({ length: n }, (_, i) => rmax * (i + 0.5) / n);
const EH = '&nbsp;<i>E</i><sub>h</sub>';
// the integrand of the LDA exchange energy of an atom, e_x at the given distances from the nucleus
const exAt = (c, radii) => Array.from(ks.radialProfile(c, Array.from(radii)).rho, v => ks.evalXC(X_ONLY, v, 0).e);
const X_ONLY = ks.functional('LDAx'), C_ONLY = { ax: 0, parts: [[ks.cVWN, 1]], gga: false };

// ---------------------------------------------------------------- Lebedev points and weights (the weights add up to 1)
function lebedev(n) {
  const pts = [], add = (x, y, z, w) => pts.push([x, y, z, w]);
  const a1 = w => { for (const s of [1, -1]) { add(s, 0, 0, w); add(0, s, 0, w); add(0, 0, s, w); } };
  const a2 = w => { const c = Math.SQRT1_2; for (const s of [1, -1]) for (const t of [1, -1]) { add(0, s * c, t * c, w); add(s * c, 0, t * c, w); add(s * c, t * c, 0, w); } };
  const a3 = w => { const c = 1 / Math.sqrt(3); for (const s of [1, -1]) for (const t of [1, -1]) for (const u of [1, -1]) add(s * c, t * c, u * c, w); };
  const b = (l, w) => { const m = Math.sqrt(1 - 2 * l * l); for (const s of [1, -1]) for (const t of [1, -1]) for (const u of [1, -1]) { add(s * l, t * l, u * m, w); add(s * l, t * m, u * l, w); add(s * m, t * l, u * l, w); } };
  if (n === 6) a1(1 / 6);
  if (n === 14) { a1(1 / 15); a3(3 / 40); }
  if (n === 26) { a1(1 / 21); a2(4 / 105); a3(9 / 280); }
  if (n === 50) { a1(4 / 315); a2(64 / 2835); a3(27 / 1280); b(1 / Math.sqrt(11), 14641 / 725760); }
  return pts;
}
DFT.lebedev = lebedev;
const LEB_DEGREE = { 6: 3, 14: 5, 26: 7, 50: 11 };
// polynomials and their exact mean values over the sphere
const POLY = [['x²', 2, p => p[0] * p[0], 1 / 3], ['x⁴', 4, p => Math.pow(p[0], 4), 1 / 5], ['x²y²', 4, p => p[0] * p[0] * p[1] * p[1], 1 / 15],
  ['x⁶', 6, p => Math.pow(p[0], 6), 1 / 7], ['x²y²z²', 6, p => Math.pow(p[0] * p[1] * p[2], 2), 1 / 105], ['x⁸', 8, p => Math.pow(p[0], 8), 1 / 9],
  ['x¹⁰', 10, p => Math.pow(p[0], 10), 1 / 11], ['x¹²', 12, p => Math.pow(p[0], 12), 1 / 13]];
DFT.lebedevTest = n => POLY.map(([name, deg, f, exact]) => { let s = 0; for (const p of lebedev(n)) s += p[3] * f(p); return { name, deg, exact, value: s }; });

DFT.figures({
  'xc-integral'() {
    const RM = 3, N = 300, rs = rgrid(N, RM), c = ks.helium('LDA'), rho = ks.radialProfile(c, rs).rho, P = new Plot('cXC');
    const ex = rs.map((r, i) => 4 * PI * r * r * ks.evalXC(X_ONLY, rho[i], 0).e), ec = rs.map((r, i) => 4 * PI * r * r * ks.evalXC(C_ONLY, rho[i], 0).e);
    function draw() {
      P.scale(0, RM, -1.6, 0); P.axes('distance from the nucleus r (bohr)', P.pw < 380 ? '4πr²e' : '4πr²e (hartree per bohr)');
      P.line(N, i => rs[i], i => ex[i] + ec[i], COL.ink, 2.2); P.line(N, i => rs[i], i => ex[i], COL.A, 3); P.line(N, i => rs[i], i => ec[i], COL.B, 3);
      P.hoverTag(x => { const i = Math.min(N - 1, Math.floor(x / RM * N)); return 'r = ' + fixed(rs[i], 2) + '   exchange ' + fixed(ex[i], 3) + '   correlation ' + fixed(ec[i], 3); });
      P.present();
    }
    P.onDraw = draw; draw();
    const Ex = ks.xcOnGrid(X_ONLY, c.grid, c.bg, c.last.P).Exc, Ec = ks.xcOnGrid(C_ONLY, c.grid, c.bg, c.last.P).Exc;
    $('rXC').innerHTML = 'Areas: exchange ' + fixed(Ex, 4) + EH + ', correlation ' + fixed(Ec, 4) + EH + ', together <i>E</i><sub>xc</sub> = ' + fixed(Ex + Ec, 4) + EH + '.';
  },

  'quadrature'() {
    const RM = 6, N = 360, rs = rgrid(N, RM), c = ks.helium('LDA'), P = new Plot('cQs');
    const f = radii => exAt(c, radii).map((e, i) => 4 * PI * radii[i] * radii[i] * e);      // the integrand with the factor 4 pi r^2
    const curve = f(rs), fine = ks.radialBecke(300, 1), fe = exAt(c, fine.r);
    let ref = 0; for (let i = 0; i < 300; i++) ref += 4 * PI * fine.w[i] * fe[i];
    function draw(n) {
      const h = RM / n, r = rgrid(n, RM), v = f(r), g = P.g; let s = 0;
      P.scale(0, RM, -1.6, 0.12); P.axes('distance from the nucleus r (bohr)', P.pw < 380 ? '4πr²eₓ' : '4πr²eₓ (hartree per bohr)');
      g.save(); P.clip(g); g.fillStyle = COL.fillA; g.strokeStyle = COL.A; g.lineWidth = 1;
      for (let i = 0; i < n; i++) {
        const x0 = P.X(r[i] - h / 2), x1 = P.X(r[i] + h / 2), y0 = P.Y(0), y1 = P.Y(v[i]);
        g.fillRect(x0, y0, x1 - x0, y1 - y0); g.strokeRect(x0 + 0.5, y0, x1 - x0 - 1, y1 - y0); s += h * v[i];
      }
      g.restore();
      P.line(N, i => rs[i], i => curve[i], COL.ref, 2.4); P.dots(n, i => r[i], i => v[i], 4, COL.A);
      P.present();
      $('rQs').innerHTML = n + ' points, Δ<i>r</i> = ' + fixed(h, 3) + '&nbsp;bohr: the rectangles add up to ' + fixed(s, 4) + EH + '. Value of the integral: ' + fixed(ref, 4) + EH + '; error of the sum: ' +
        sigHtml(Math.abs(s - ref), 2) + EH + '.';
    }
    const sl = slider('sQn', 'vQn', v => String(v), draw);
    P.onDraw = () => draw(sl.value()); draw(sl.init());
  },

  'radial-grid'() {
    const RM = 6, N = 360, rs = rgrid(N, RM), c = ks.helium('LDA'), TOP = 1.5, YX = 1.05;
    const curve = exAt(c, rs).map((e, i) => 4 * PI * rs[i] * rs[i] * e);
    const sum = (kind, n) => { const g = kind === 'u' ? ks.radialUniform(n, RM) : ks.radialBecke(n, 1), e = exAt(c, g.r); let s = 0; for (let i = 0; i < n; i++) s += 4 * PI * g.w[i] * e[i]; return { s, g, e }; };
    const ref = sum('b', 300).s, NMAX = 60, err = { u: [], b: [] };
    for (let n = 4; n <= NMAX; n++) for (const k of ['u', 'b']) err[k].push(Math.log10(Math.max(1e-16, Math.abs(sum(k, n).s - ref))));
    const Pa = new Plot('cQa'), Pb = new Plot('cQb');
    let kind = 'b';
    function draw(n) {
      const q = sum(kind, n), col = kind === 'u' ? COL.B : COL.A, val = i => 4 * PI * q.g.r[i] * q.g.r[i] * q.e[i];
      Pa.scale(0, RM, -1.6, kind === 'b' ? TOP : 0.12);
      Pa.axes('distance from the nucleus r (bohr)', '4πr²eₓ', { yTicks: [-1.5, -1, -0.5, 0].map(v => ({ v, label: v === 0 ? '0' : fixed(v, 1) })), noGridY: kind === 'b' });
      const g = Pa.g; g.save(); Pa.clip(g);
      if (kind === 'b') {
        // the t axis from -1 to 1 above the plot of the integrand; every point t is joined to its radius r = (1 + t) / (1 - t)
        const xa = Pa.X(0) + 14, xb = Pa.X(RM) - 14, yx = Pa.Y(YX), y0 = Pa.Y(0), px = x => xa + (x + 1) / 2 * (xb - xa);
        g.strokeStyle = COL.grid; g.lineWidth = 1; g.beginPath();
        for (const v of [-1.5, -1, -0.5, 0]) { const y = Math.round(Pa.Y(v)) + 0.5; g.moveTo(Pa.X(0), y); g.lineTo(Pa.X(RM), y); }
        g.stroke();
        g.strokeStyle = 'rgba(18,68,184,0.45)'; g.lineWidth = 1; g.beginPath();
        for (let i = 0; i < n; i++) { const r = q.g.r[i], x = (r - 1) / (r + 1); g.moveTo(px(x), yx); g.lineTo(Pa.X(r), y0); }
        g.stroke();
        g.strokeStyle = COL.axis; g.lineWidth = 1.3; g.beginPath(); g.moveTo(xa, yx); g.lineTo(xb, yx);
        for (const x of [-1, 0, 1]) { g.moveTo(px(x), yx); g.lineTo(px(x), yx - 6); }
        g.stroke();
        g.fillStyle = col; for (let i = 0; i < n; i++) { const r = q.g.r[i]; g.beginPath(); g.arc(px((r - 1) / (r + 1)), yx, 3.4, 0, 2 * PI); g.fill(); }
        g.font = DFT.FONT; g.fillStyle = COL.ink; g.textBaseline = 'bottom';
        g.textAlign = 'left'; g.fillText('t = −1', xa, yx - 9); g.textAlign = 'center'; g.fillText('0', px(0), yx - 9); g.textAlign = 'right'; g.fillText('t = 1', xb, yx - 9);
      }
      g.strokeStyle = col; g.lineWidth = 1.2; g.beginPath();
      for (let i = 0; i < n; i++) if (q.g.r[i] <= RM) { const x = Pa.X(q.g.r[i]); g.moveTo(x, Pa.Y(0)); g.lineTo(x, Pa.Y(val(i))); }
      g.stroke(); g.restore();
      Pa.line(N, i => rs[i], i => curve[i], COL.ref, 2.2);
      Pa.dots(n, i => q.g.r[i], val, 4.2, col);
      Pa.present();
      Pb.scale(4, NMAX, -13, 0); Pb.axes('number of points', 'error (hartree)', { yTicks: logTicks(-12, 0, 3) });
      Pb.line(err.u.length, i => i + 4, i => err.u[i], COL.B, 2.6); Pb.line(err.b.length, i => i + 4, i => err.b[i], COL.A, 3);
      Pb.onPresent = cx => Pb.marker(cx, n, err[kind][n - 4], 6, COL.ink);
      Pb.present();
      let inside = 0; for (let i = 0; i < n; i++) if (q.g.r[i] <= RM) inside++;
      $('rQ').innerHTML = 'Sum over ' + n + ' points: ' + fixed(q.s, 6) + EH + '; value of the integral: ' + fixed(ref, 6) + EH + '; error ' + sigHtml(Math.abs(q.s - ref), 2) + EH + '.' +
        (kind === 'b' ? ' Of the ' + n + ' radii, ' + inside + ' lie within 6 bohr; the outermost is at ' + sig(q.g.r[n - 1], 2) + ' bohr.' : '');
    }
    const sl = slider('sQ', 'vQ', v => String(v), n => draw(n));
    segmented('segQ', v => { kind = v; draw(sl.value()); });
    Pa.onDraw = Pb.onDraw = () => draw(sl.value()); draw(sl.init());
  },

  'sphere'() {
    const cv = $('cL'); let n = 26, yaw = 0.5, pitch = 0.35, drag = null;
    function rot(p) {
      const cy = Math.cos(yaw), sy = Math.sin(yaw), cp = Math.cos(pitch), sp = Math.sin(pitch);
      const x = cy * p[0] + sy * p[2], z = -sy * p[0] + cy * p[2];
      return [x, cp * p[1] - sp * z, sp * p[1] + cp * z];
    }
    function draw() {
      const { c, W, H } = fitCanvas(cv), R = Math.min(W, H) * 0.44, cx = W / 2, cy = H / 2;
      c.clearRect(0, 0, W, H);
      c.beginPath(); c.arc(cx, cy, R, 0, 2 * PI); c.fillStyle = '#f4f5f7'; c.fill(); c.strokeStyle = COL.axis; c.lineWidth = 1.3; c.stroke();
      const circle = (f, col) => { c.beginPath(); let pen = false; for (let i = 0; i <= 120; i++) { const q = rot(f(2 * PI * i / 120)); if (q[2] < 0) { pen = false; continue; } const X = cx + R * q[0], Y = cy - R * q[1]; if (pen) c.lineTo(X, Y); else c.moveTo(X, Y); pen = true; } c.strokeStyle = col; c.lineWidth = 1; c.stroke(); };
      for (const f of [t => [Math.cos(t), Math.sin(t), 0], t => [Math.cos(t), 0, Math.sin(t)], t => [0, Math.cos(t), Math.sin(t)]]) circle(f, COL.band);
      const pts = lebedev(n).map(rot).sort((a, b) => a[2] - b[2]);
      for (const q of pts) {
        c.beginPath(); c.arc(cx + R * q[0], cy - R * q[1], q[2] >= 0 ? 6 : 4, 0, 2 * PI);
        c.fillStyle = q[2] >= 0 ? COL.A : '#b9c4dd'; c.fill();
        if (q[2] >= 0) { c.strokeStyle = '#fff'; c.lineWidth = 1.5; c.stroke(); }
      }
    }
    function table() {
      const deg = LEB_DEGREE[n];
      $('tL').innerHTML = '<thead><tr><th>polynomial</th><th>exact</th><th>' + n + ' points</th></tr></thead><tbody>' +
        DFT.lebedevTest(n).map(t => '<tr' + (Math.abs(t.value - t.exact) < 1e-12 ? '' : ' class="hl"') + '><td>' + t.name + '</td><td>' + fixed(t.exact, 5) + '</td><td>' + fixed(t.value, 5) + '</td></tr>').join('') + '</tbody>';
      $('rL').innerHTML = 'The set of ' + n + ' points is exact for all polynomials up to degree ' + deg + '. Rows with a result that is not exact are shaded.';
    }
    cv.style.touchAction = 'none'; cv.style.cursor = 'grab';
    cv.addEventListener('pointerdown', e => { drag = { x: e.clientX, y: e.clientY }; cv.setPointerCapture(e.pointerId); });
    cv.addEventListener('pointermove', e => { if (!drag) return; yaw += (e.clientX - drag.x) * 0.01; pitch = Math.max(-1.5, Math.min(1.5, pitch + (e.clientY - drag.y) * 0.01)); drag = { x: e.clientX, y: e.clientY }; draw(); });
    cv.addEventListener('pointerup', () => { drag = null; });
    segmented('segL', v => { n = Number(v); draw(); table(); });
    if (window.ResizeObserver) new ResizeObserver(draw).observe(cv);
    draw(); table();
  },

  'becke'() {
    const ZM = 3, N = 401, zs = Array.from({ length: N }, (_, i) => -ZM + 2 * ZM * i / (N - 1)), c = ks.h2('LDA', 1.4), atoms = c.mol.atoms;
    const rho = ks.alongLine(c, zs.map(() => 0), zs).rho, pA = zs.map(z => ks.beckeWeight(atoms, 0, 0, z, 3)), P = new Plot('cW');
    function draw() {
      P.scale(-ZM, ZM, 0, 0.5); P.axes('position along the axis z (bohr)', P.pw < 380 ? 'ρ' : 'ρ (electrons per bohr³)');
      P.line(N, i => zs[i], i => rho[i], COL.ref, 2.2); P.line(N, i => zs[i], i => pA[i] * rho[i], COL.A, 3); P.line(N, i => zs[i], i => (1 - pA[i]) * rho[i], COL.B, 3);
      for (const a of atoms) P.vdash(a.z, COL.ink2);
      P.hoverTag(x => { const i = Math.round((x + ZM) / (2 * ZM) * (N - 1)); return 'z = ' + fixed(zs[i], 2) + '   ρ = ' + fixed(rho[i], 3) + '   parts ' + fixed(pA[i] * rho[i], 3) + ' + ' + fixed((1 - pA[i]) * rho[i], 3); });
      P.present();
    }
    P.onDraw = draw; draw();
  },

  'becke-shares'() {
    const ZM = 3, N = 601, zs = Array.from({ length: N }, (_, i) => -ZM + 2 * ZM * i / (N - 1)), c = ks.h2('LDA', 1.4), atoms = c.mol.atoms;
    const rho = ks.alongLine(c, zs.map(() => 0), zs).rho, Pa = new Plot('cSh', { b: 44 }), Pb = new Plot('cShD');
    function draw(k) {
      const pA = zs.map(z => ks.beckeWeight(atoms, 0, 0, z, k)), at = x => Math.round((x + ZM) / (2 * ZM) * (N - 1));
      Pa.scale(-ZM, ZM, 0, 1.08); Pa.axes('', 'share', { yTicks: [0, 0.5, 1].map(v => ({ v, label: String(v) })) });
      Pa.line(N, i => zs[i], i => pA[i], COL.A, 3); Pa.line(N, i => zs[i], i => 1 - pA[i], COL.B, 3);
      for (const a of atoms) Pa.vdash(a.z, COL.ink2);
      Pa.hoverTag(x => { const i = at(x); return 'z = ' + fixed(zs[i], 2) + '   ' + fixed(pA[i], 3) + ' + ' + fixed(1 - pA[i], 3) + ' = 1'; });
      Pa.present();
      Pb.scale(-ZM, ZM, 0, 0.5); Pb.axes('position along the axis z (bohr)', 'density ρ');
      Pb.line(N, i => zs[i], i => rho[i], COL.ref, 2.2); Pb.line(N, i => zs[i], i => pA[i] * rho[i], COL.A, 3); Pb.line(N, i => zs[i], i => (1 - pA[i]) * rho[i], COL.B, 3);
      for (const a of atoms) Pb.vdash(a.z, COL.ink2);
      Pb.hoverTag(x => { const i = at(x); return 'z = ' + fixed(zs[i], 2) + '   ρ = ' + fixed(rho[i], 3) + '   parts ' + fixed(pA[i] * rho[i], 3) + ' + ' + fixed((1 - pA[i]) * rho[i], 3); });
      Pb.present();
      $('rSh').innerHTML = (k === 0 ? 'Without <i>q</i>' : k + (k === 1 ? ' application' : ' applications') + ' of <i>q</i>') +
        ': at the point halfway between the centre of the molecule and nucleus B (<i>u</i> = 0.5), <i>p</i><sub>A</sub> = ' + (k > 3 ? sigHtml(ks.beckeStep(0.5, k), 1) : fixed(ks.beckeStep(0.5, k), 3)) + '.';
    }
    const sl = slider('sK', 'vK', v => String(v), k => draw(k));
    Pa.onDraw = Pb.onDraw = () => draw(sl.value()); draw(sl.init());
  },

  'molecular-grid'() {
    const c = ks.h2('LDA', 1.4), mol = c.mol, Pm = c.last.P, fun = c.fun, P = new Plot('cG', { l: 62, r: 14, t: 10, b: 58 });
    let nr = 20, na = 10;
    function draw() {
      const g = ks.makeGrid(mol, nr, na), xc = ks.xcOnGrid(fun, g, ks.basisOnGrid(mol, g), Pm), half = 4 * P.ph / P.pw;
      P.scale(-4, 4, -half, half); P.axes('position along the axis z (bohr)', 'distance from the axis (bohr)', { noGridX: true, noGridY: true });
      const cx = P.g; cx.save(); P.clip(cx);
      for (let q = 0; q < g.n; q++) {
        const r = 0.9 + 2.6 * Math.sqrt(g.w[q] / g.wq[q]);
        cx.fillStyle = g.atom[q] === 0 ? COL.A : COL.B;
        for (const s of [1, -1]) { cx.beginPath(); cx.arc(P.X(g.z[q]), P.Y(s * g.x[q]), r, 0, 2 * PI); cx.fill(); }
      }
      cx.fillStyle = COL.ink; for (const a of mol.atoms) { cx.beginPath(); cx.arc(P.X(a.z), P.Y(0), 4.5, 0, 2 * PI); cx.fill(); }
      cx.restore(); P.present();
      $('rG').innerHTML = nr + ' radii × ' + na + ' directions for each of the two atoms: ' + g.n + ' points. With them, <i>E</i><sub>xc</sub> = ∑&thinsp;<i>w</i><sub><i>g</i></sub>&thinsp;<i>e</i>(ρ<sub><i>g</i></sub>) = ' +
        fixed(xc.Exc, 5) + EH + '.';
    }
    segmented('segG', v => { [nr, na] = v.split(',').map(Number); draw(); });
    P.onDraw = draw; draw();
  },

  'grid-size'() {
    const c = ks.h2('LDA', 1.4), mol = c.mol, Pm = c.last.P, fun = c.fun;
    const run = (nr, na) => { const g = ks.makeGrid(mol, nr, na); return Object.assign({ n: g.n }, ks.xcOnGrid(fun, g, ks.basisOnGrid(mol, g), Pm)); };
    const ref = run(120, 60).Exc;
    $('tGS').innerHTML = '<thead><tr><th>radii × directions</th><th>points</th><th>electrons, ∑&thinsp;<i>w</i><sub><i>g</i></sub>ρ<sub><i>g</i></sub></th><th><i>E</i><sub>xc</sub> (<i>E</i><sub>h</sub>)</th>' +
      '<th>error of <i>E</i><sub>xc</sub> (<i>E</i><sub>h</sub>)</th></tr></thead><tbody>' +
      [[10, 6], [20, 10], [40, 20], [80, 40]].map(([nr, na]) => { const x = run(nr, na);
        return '<tr><td>' + nr + ' × ' + na + '</td><td>' + x.n + '</td><td>' + fixed(x.nel, 6) + '</td><td>' + fixed(x.Exc, 6) + '</td><td>' + sigHtml(Math.abs(x.Exc - ref), 2) + '</td></tr>'; }).join('') + '</tbody>';
  }
});
})();
