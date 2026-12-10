/* Section 1: from Hartree–Fock theory to density functional theory. Figures of the pages, by page name. */
(function () {
'use strict';
const { $, COL, METHOD, FS, FAM, FONT, HARTREE_KJ, BOHR, fixed, Plot, barChart, arrow, symText, segmented, slider, matrixHtml, ks, draw } = DFT;
const EXACT_HE = -2.903724;                                // non-relativistic energy of the helium atom
const HF_LIMIT_HE = -2.861680;                             // Hartree–Fock energy of the helium atom with a complete basis set
// the hydrogen molecule at 1.4 bohr: Hartree–Fock energy with the basis set cc-pV5Z (PySCF, tools/ on the cluster:
// -1.133608; full CI in the same basis set: -1.174223) and the exact non-relativistic energy (Kolos and Wolniewicz)
const H2_HF = -1.133608, H2_EXACT = -1.174476;
const EH = '&nbsp;<i>E</i><sub>h</sub>';
const V = '<b class="v">r</b>';

const rgrid = (n, rmax) => Array.from({ length: n }, (_, i) => rmax * (i + 0.5) / n);
const signed = (v, d) => (v > 0 ? '+' : v < 0 ? '−' : '') + fixed(Math.abs(v), d);
const h2 = R => ks.h2('PBE', R);

DFT.figures({
  'first-calculation'() {
    const cv = $('cCloud'), P = new Plot('cCurve', { l: 78, r: 16, t: 12, b: 58 }), found = new Map();
    let R = 2.6, cur = null;
    function calc(r) {
      R = Number(r.toFixed(2));
      const t0 = performance.now(); cur = h2(R);
      if (!found.has(R)) { found.set(R, cur.last.E); cur.ms = performance.now() - t0; }
    }
    function curve() {
      const pts = [...found]; let lo = pts[0];
      for (const p of pts) if (p[1] < lo[1]) lo = p;
      P.scale(0.8, 4, -1.18, -0.96); P.axes('distance between the nuclei (bohr)', 'energy (hartree)');
      P.dots(pts.length, i => pts[i][0], i => pts[i][1], 3.6, COL.A);
      P.onPresent = c => P.marker(c, R, cur.last.E, 6.5, COL.A, '#000');
      P.present();
      $('rFirst').innerHTML = 'Distance ' + fixed(R, 2) + '&nbsp;bohr (' + fixed(R * BOHR * 100, 0) + '&nbsp;pm): energy ' + fixed(cur.last.E, 4) + EH + ', found in ' +
        cur.it + ' cycles and ' + (cur.ms < 10 ? fixed(cur.ms, 1) : fixed(cur.ms, 0)) + '&nbsp;ms.' +
        (pts.length > 2 ? ' Lowest energy so far: ' + fixed(lo[1], 4) + EH + ' at ' + fixed(lo[0], 2) + '&nbsp;bohr.' : '');
    }
    const cloud = () => draw.density(cv, cur, { z0: -5, z1: 5, bar: true });
    const s = slider('sR1', 'vR1', v => fixed(v, 2) + '&nbsp;bohr', v => { calc(v); cloud(); curve(); });
    calc(s.init()); cloud(); curve();
    draw.watch(cv, cloud); P.onDraw = curve;
  },

  'in-and-out'() {
    const c = h2(1.4), l = c.last;
    $('ioE').innerHTML = fixed(l.E, 4) + EH;
    $('ioN').innerHTML = fixed(l.xc.nel, 4) + ' electrons';
    $('ioO').innerHTML = '<i>ε</i><sub>1</sub> = ' + fixed(l.eps[0], 4) + EH;
  },

  'orbitals'() {
    const Z = 5, N = 400, c = h2(1.4), l = c.last, Pa = new Plot('cOrb', { b: 44 }), Pb = new Plot('cOrb2');
    const zs = Array.from({ length: N }, (_, i) => -Z + 2 * Z * i / (N - 1)), al = ks.alongLine(c, zs.map(() => 0), zs);
    const phi = zs.map((_, q) => { let s = 0; for (let i = 0; i < c.mol.n; i++) s += l.C[i][0] * al.bg.f[i][q]; return s; });
    function paint() {
      Pa.scale(-Z, Z, 0, 0.6); Pa.axes('', 'φ');
      for (const a of c.mol.atoms) Pa.vdash(a.z, COL.ink2);
      Pa.line(N, i => zs[i], i => phi[i], COL.A, 3);
      Pa.hoverTag(x => 'φ = ' + fixed(valueAt(x), 3) + ' at ' + fixed(x, 2) + ' bohr'); Pa.present();
      Pb.scale(-Z, Z, 0, 0.3); Pb.axes('position along the axis through the nuclei (bohr)', '|φ|²');
      for (const a of c.mol.atoms) Pb.vdash(a.z, COL.ink2);
      Pb.area(N, i => zs[i], i => phi[i] * phi[i], 0, COL.fillA); Pb.line(N, i => zs[i], i => phi[i] * phi[i], COL.A, 3);
      Pb.hoverTag(x => '|φ|² = ' + fixed(Math.pow(valueAt(x), 2), 3) + ' at ' + fixed(x, 2) + ' bohr'); Pb.present();
    }
    const valueAt = x => { const i = Math.min(N - 1, Math.max(0, Math.round((x + Z) / (2 * Z) * (N - 1)))); return phi[i]; };
    Pa.onDraw = Pb.onDraw = paint; paint();
    $('rOrb').innerHTML = 'Integrated over all space, |φ|<sup>2</sup> gives ' + fixed(l.xc.nel / 2, 4) + '.';
  },

  'density'() {
    const Z = 5, N = 400, c = h2(1.4), cv = $('cRho'), P = new Plot('cRhoLine', { l: 78, r: 20, t: 12, b: 58 });
    const zs = Array.from({ length: N }, (_, i) => -Z + 2 * Z * i / (N - 1)), line = draw.rhoAt(c, zs.map(() => 0), zs);
    let view = null;
    const cloud = () => { view = draw.density(cv, c, { z0: -Z, z1: Z, bar: true }); };
    function paint() {
      P.scale(-Z, Z, 0, 0.5); P.axes('position along the axis through the nuclei (bohr)', P.pw < 380 ? 'ρ' : 'ρ (electrons per bohr³)');
      P.area(N, i => zs[i], i => line[i], 0, COL.fillA); P.line(N, i => zs[i], i => line[i], COL.A, 3);
      P.hoverTag(x => 'ρ = ' + fixed(draw.rhoAt(c, [0], [x])[0], 3) + ' at ' + fixed(x, 2) + ' bohr');
      P.present();
    }
    const base = 'Integrated over all space, this density gives ' + fixed(c.last.xc.nel, 4) + ' electrons.';
    const say = t => { $('rRho').innerHTML = base + (t ? ' ' + t : ''); };
    cv.addEventListener('pointermove', e => {
      const r = cv.getBoundingClientRect(), p = view.at(e.clientX - r.left, e.clientY - r.top);
      say('Density at the pointer: ' + fixed(draw.rhoAt(c, [Math.abs(p.x)], [p.z])[0], 3) + ' electrons per cubic bohr.');
    });
    cv.addEventListener('pointerleave', () => say(''));
    cloud(); paint(); say('');
    draw.watch(cv, cloud); P.onDraw = paint;
  },

  'energy-parts'() {
    const l = ks.h2('HF', 1.4).last;
    $('epT').innerHTML = signed(l.eT, 3) + EH; $('epV').innerHTML = signed(l.eV, 3) + EH;
    $('epEE').innerHTML = signed(l.eJ + l.eK, 3) + EH; $('epNN').innerHTML = signed(l.vnn, 3) + EH;
    $('rEP').innerHTML = 'Sum of the four contributions: <i>E</i> = ' + signed(l.E, 3) + EH + '.';
  },

  'kinetic-attraction'() {
    const c = ks.helium('HF'), l = c.last, RM = 3, N = 300, rs = rgrid(N, RM), pr = ks.radialProfile(c, rs);
    const P = new Plot('cTV', { l: 78, r: 16, t: 14, b: 58 }), Zn = c.mol.atoms[0].Z;
    const fT = i => 4 * Math.PI * rs[i] * rs[i] * pr.tau[i], fV = i => -4 * Math.PI * rs[i] * Zn * pr.rho[i];
    let lo = 0, hi = 0, iT = 0, iV = 0;
    for (let i = 0; i < N; i++) { if (fV(i) < lo) { lo = fV(i); iV = i; } if (fT(i) > hi) { hi = fT(i); iT = i; } }
    function paint() {
      P.scale(0, RM, Math.floor(lo * 1.08), Math.ceil(hi * 1.5));
      P.axes('distance from the nucleus r (bohr)', P.pw < 380 ? '' : 'integrand × 4πr²', { zero: true });
      P.area(N, i => rs[i], fV, 0, COL.fillA); P.line(N, i => rs[i], fV, COL.A, 3);
      P.area(N, i => rs[i], fT, 0, 'rgba(201,133,0,0.22)'); P.line(N, i => rs[i], fT, COL.C, 3);
      const g = P.g; g.fillStyle = COL.ink; g.textBaseline = 'middle';
      symText(g, 'T = ' + signed(l.eT, 3), P.X(rs[iT]) + 46, P.Y(hi * 0.9), 'left');
      symText(g, 'V_ne = ' + signed(l.eV, 3), P.X(rs[iV]) + 60, P.Y(lo * 0.55), 'left');
      P.present();
    }
    P.onDraw = paint; paint();
    $('rTV').innerHTML = 'Areas: <i>T</i> = ' + signed(l.eT, 4) + EH + ' and <i>V</i><sub>ne</sub> = ' + signed(l.eV, 4) + EH + '.';
  },

  'coulomb-energy'() {
    const c = ks.helium('HF'), l = c.last, cv = $('cJ'), p1 = { z: -0.5, x: 0.28 };
    let p2 = { z: 0.85, x: -0.4 }, view = null;
    const rho = p => draw.rhoAt(c, [Math.abs(p.x)], [p.z])[0];
    function paint() {
      view = draw.density(cv, c, { z0: -2.4, z1: 2.4, max: 2, bar: true });
      const g = cv.getContext('2d'), X = p => (p.z - view.z0) * view.s, Y = p => (view.half - p.x) * view.s;
      g.save();
      g.strokeStyle = '#000'; g.lineWidth = 1.4; g.setLineDash([5, 4]); g.beginPath(); g.moveTo(X(p1), Y(p1)); g.lineTo(X(p2), Y(p2)); g.stroke(); g.setLineDash([]);
      for (const [p, name] of [[p1, 'r'], [p2, 'r′']]) {
        g.fillStyle = '#fff'; g.strokeStyle = '#000'; g.lineWidth = 2; g.beginPath(); g.rect(X(p) - 6, Y(p) - 6, 12, 12); g.fill(); g.stroke();
        g.font = 'bold ' + FS + 'px ' + FAM; g.textAlign = 'left'; g.textBaseline = 'bottom';
        g.lineWidth = 4; g.strokeStyle = 'rgba(255,255,255,0.9)'; g.strokeText(name, X(p) + 9, Y(p) - 5);
        g.fillStyle = '#000'; g.fillText(name, X(p) + 9, Y(p) - 5);
      }
      g.restore();
      const a = rho(p1), b = rho(p2), d = Math.hypot(p1.z - p2.z, p1.x - p2.x);
      $('rJ').innerHTML = 'Density at ' + V + ': ' + fixed(a, 3) + '; at ' + V + '′: ' + fixed(b, 3) + ' electrons per cubic bohr. Distance |' + V + ' − ' + V + '′| = ' + fixed(d, 2) +
        '&nbsp;bohr. Product of the densities divided by the distance: ' + fixed(a * b / d, 3) + '. Summed over all pairs of volumes, with the factor ½: <i>J</i> = ' + fixed(l.eJ, 3) + EH + '.';
    }
    const move = e => {
      const r = cv.getBoundingClientRect(), p = view.at(e.clientX - r.left, e.clientY - r.top);
      if (Math.hypot(p.z - p1.z, p.x - p1.x) < 0.08) return;       // the two volumes are kept apart
      p2 = { z: p.z, x: p.x }; paint();
    };
    cv.addEventListener('pointermove', move); cv.addEventListener('pointerdown', move);
    paint(); draw.watch(cv, paint);
  },

  'self-repulsion'() {
    const l = ks.helium('HF').last, q = l.eJ / 4;
    for (const el of document.querySelectorAll('[data-q]')) el.textContent = fixed(q, 3);
    $('rSR').innerHTML = 'Sum of the four contributions: <i>J</i> = ' + fixed(l.eJ, 3) + EH + '. Of this, ' + fixed(2 * q, 3) + EH +
      ' is the repulsion between the two electrons (<i>J</i><sub>↑↓</sub> + <i>J</i><sub>↓↑</sub>), and ' + fixed(2 * q, 3) + EH + ' is self-repulsion (<i>J</i><sub>↑↑</sub> + <i>J</i><sub>↓↓</sub>).';
  },

  'coulomb-exchange'() {
    const l = ks.helium('HF').last, q = l.eJ / 4;
    for (const el of document.querySelectorAll('[data-q]')) { const f = Number(el.dataset.q); el.textContent = f === 0 ? '0' : signed(f * q, 3); }
    $('rJX').innerHTML = '<i>J</i> = ' + signed(l.eJ, 3) + EH + ', <i>E</i><sub>x</sub> = ' + signed(l.eK, 3) + EH + '; their sum, ' + signed(l.eJ + l.eK, 3) + EH +
      ', is the repulsion between the two electrons in Hartree–Fock theory.';
  },

  'hartree-fock'() {
    const l = ks.helium('HF').last, P = new Plot('cHF', { l: 78, r: 16, t: 14, b: 44 });
    const vals = [l.eT, l.eV, l.eJ, l.eK], names = ['T', 'V_ne', 'J', 'E_x'];
    function paint() {
      P.scale(0, 4.9, -4.9, 3.9);
      P.axes('', 'energy (hartree)', { xTicks: names.map((c, i) => ({ v: i + 0.5, label: '' })), noGridX: true, zero: true });
      const g = P.g, half = Math.min(30, P.pw / 4.9 * 0.3); let run = 0;
      g.fillStyle = COL.ink; g.textBaseline = 'top';
      names.forEach((c, i) => symText(g, c, P.X(i + 0.5), P.H - P.m.b + 10, 'center'));
      vals.forEach((v, i) => {
        const a = run, b = run + v; run = b;
        P.bar(i + 0.5, a, b, half, COL.B);
        if (i < 3) { g.save(); g.strokeStyle = COL.ink2; g.lineWidth = 1.2; g.setLineDash([4, 3]); g.beginPath(); g.moveTo(P.X(i + 0.5) + half, P.Y(b)); g.lineTo(P.X(i + 1.5) - half, P.Y(b)); g.stroke(); g.restore(); }
        g.font = FONT; g.fillStyle = COL.ink; g.textAlign = 'center'; g.textBaseline = v > 0 ? 'bottom' : 'top';
        g.fillText(signed(v, 3), P.X(i + 0.5), v > 0 ? P.Y(b) - 4 : P.Y(b) + 5);
      });
      g.save(); g.strokeStyle = COL.ink; g.lineWidth = 1.2; g.setLineDash([4, 3]); g.beginPath(); g.moveTo(P.X(3.5) + half, P.Y(run)); g.lineTo(P.X(4.02), P.Y(run)); g.stroke(); g.restore();
      g.fillStyle = COL.ink; g.textBaseline = 'middle';
      symText(g, P.pw < 380 ? signed(run, 3) : 'E_HF = ' + signed(run, 3), P.X(4.06), P.Y(run), 'left');
      P.present();
    }
    P.onDraw = paint; paint();
    $('rHF').innerHTML = '<i>E</i><sub>HF</sub> = ' + signed(l.E, 4) + EH + ' with the basis set 6-31G. With a very large basis set the Hartree–Fock energy of the helium atom is ' + signed(HF_LIMIT_HE, 4) + EH + '.';
  },

  'correlation'() {
    const P = new Plot('cCorr', { l: 78, r: 16, t: 14, b: 44 }), kj = e => fixed(e * HARTREE_KJ, 0);
    const bond = -1 - H2_EXACT, bondHF = -1 - H2_HF, ec = H2_EXACT - H2_HF;
    function paint() {
      P.scale(0, 3, -1.2, -0.972);
      P.axes('', 'energy (hartree)', { xTicks: [{ v: 0.5, label: 'two H atoms' }, { v: 1.5, label: P.pw < 380 ? 'H₂, HF' : 'H₂, Hartree–Fock' }, { v: 2.5, label: 'H₂, exact' }], noGridX: true });
      const g = P.g, level = (i, e, col) => { g.strokeStyle = col; g.lineWidth = 4; g.beginPath(); g.moveTo(P.X(i + 0.14), P.Y(e)); g.lineTo(P.X(i + 0.86), P.Y(e)); g.stroke(); };
      const num = (str, x, e, dy, base) => { g.font = FS + 'px ' + FAM; g.fillStyle = COL.ink; g.textAlign = 'center'; g.textBaseline = base; g.fillText(str, P.X(x), P.Y(e) + dy); };
      const atoms = (x, e, gap, line) => {                 // a small drawing: two hydrogen atoms, apart or joined by a bond
        const px = P.X(x), py = P.Y(e) - 16;
        if (line) { g.strokeStyle = '#000'; g.lineWidth = 2; g.beginPath(); g.moveTo(px - gap, py); g.lineTo(px + gap, py); g.stroke(); }
        for (const s of [-1, 1]) { g.beginPath(); g.arc(px + s * gap, py, 5, 0, 2 * Math.PI); g.fillStyle = '#000'; g.fill(); }
      };
      P.hdash(-1, COL.ink2, 0.86, 3); P.hdash(H2_HF, COL.B, 1.86, 3);
      level(0, -1, COL.ink); level(1, H2_HF, COL.B); level(2, H2_EXACT, COL.ink);
      atoms(0.5, -1, 22, false); atoms(1.22, H2_HF, 8, true); atoms(2.22, H2_EXACT, 8, true);
      num(fixed(-1, 4), 0.5, -1, 8, 'top'); num(fixed(H2_HF, 4), 1.5, H2_HF, 8, 'top'); num(fixed(H2_EXACT, 4), 2.5, H2_EXACT, 8, 'top');
      const tip = 3;
      arrow(g, P.X(1.5), P.Y(-1) + 2, P.X(1.5), P.Y(H2_HF) - tip, COL.ink, 2);
      arrow(g, P.X(2.34), P.Y(-1) + 2, P.X(2.34), P.Y(H2_EXACT) - tip, COL.ink, 2);
      arrow(g, P.X(2.7), P.Y(H2_HF) + 2, P.X(2.7), P.Y(H2_EXACT) - tip, COL.A, 2.4);
      g.font = FS + 'px ' + FAM; g.fillStyle = COL.ink; g.textBaseline = 'middle'; g.textAlign = 'left';
      g.fillText(kj(bondHF), P.X(1.5) + 9, P.Y(-1 - bondHF * 0.42));
      g.fillText(kj(bond), P.X(2.34) + 9, P.Y(-1 - bondHF * 0.42));
      g.fillText(kj(-ec), P.X(2.7) + 9, P.Y((H2_HF + H2_EXACT) / 2));
      P.present();
    }
    P.onDraw = paint; paint();
    $('rCorr').innerHTML = 'Bond energy: ' + kj(bondHF) + '&nbsp;kJ&nbsp;mol<sup>−1</sup> in Hartree–Fock theory, ' + kj(bond) + '&nbsp;kJ&nbsp;mol<sup>−1</sup> exactly. Correlation energy (blue arrow): <i>E</i><sub>c</sub> = ' +
      signed(ec, 4) + EH + ' = ' + signed(ec * HARTREE_KJ, 0) + '&nbsp;kJ&nbsp;mol<sup>−1</sup>.';
  },

  'terms-compared'() {
    const hf = ks.helium('HF').last, P = new Plot('cKS', { l: 78, r: 16, t: 26, b: 44 });
    let name = 'LDA';
    function paint() {
      const k = ks.helium(name).last, col = METHOD[name].col;
      barChart(P, ['', '', '', ''], [{ values: [hf.eT, hf.eV, hf.eJ, hf.eK], color: COL.B },
        { values: [k.eT, k.eV, k.eJ, k.eK + k.eXC], color: col }], { y0: -7.6, y1: 3.6, yl: 'energy (hartree)', d: 2 });
      const g = P.g; g.fillStyle = COL.ink; g.textBaseline = 'top';
      ['T / T_s', 'V_ne', 'J', 'E_x / E_xc'].forEach((c, i) => symText(g, c, P.X(i + 0.5), P.H - P.m.b + 10, 'center'));
      P.present();
      $('kBox').style.background = col; $('kName').textContent = 'DFT, ' + name;
      $('rKS').innerHTML = 'Total energy: Hartree–Fock ' + fixed(hf.E, 4) + ', ' + name + ' ' + fixed(k.E, 4) + ', exact ' + fixed(EXACT_HE, 4) + EH + '.' +
        (name === 'PBE0' ? ' PBE0 is a hybrid functional: a quarter of its exchange energy is calculated from the orbitals as in Hartree–Fock theory (section 7).' : '');
    }
    segmented('segF', v => { name = v; paint(); });
    P.onDraw = paint; paint();
  },

  'functional'() {
    $('fnE').innerHTML = fixed(h2(1.4).last.eXC, 4);
  },

  'lda-first'() {
    const RM = 4, N = 320, rs = rgrid(N, RM), Pa = new Plot('cFa', { b: 44 }), Pb = new Plot('cFb');
    const rad = ks.radialBecke(200, 1);
    const rho = (z, r) => 2 * z * z * z / Math.PI * Math.exp(-2 * z * r);
    function paint(z) {
      Pa.scale(0, RM, 0, 2.6); Pa.axes('', '4πr²ρ');
      const fa = i => 4 * Math.PI * rs[i] * rs[i] * rho(z, rs[i]);
      Pa.area(N, i => rs[i], fa, 0, COL.fillA); Pa.line(N, i => rs[i], fa, COL.A, 3); Pa.present();
      const fx = i => -ks.CX * 4 * Math.PI * rs[i] * rs[i] * Math.pow(rho(z, rs[i]), 4 / 3);
      Pb.scale(0, RM, -1.6, 0); Pb.axes('distance from the nucleus r (bohr)', 'integrand');
      Pb.area(N, i => rs[i], fx, 0, COL.fillA); Pb.line(N, i => rs[i], fx, COL.A, 3); Pb.present();
      let e = 0, n = 0;
      for (let i = 0; i < rad.r.length; i++) { const d = rho(z, rad.r[i]), w = 4 * Math.PI * rad.w[i]; n += w * d; e -= ks.CX * w * Math.pow(d, 4 / 3); }
      $('rFun').innerHTML = 'For ζ = ' + fixed(z, 2) + ': ' + fixed(n, 4) + ' electrons, <i>E</i><sub>x</sub><sup>LDA</sup>[ρ] = ' + fixed(e, 4) + EH + '.' +
        (Math.abs(z - 1.69) < 0.006 ? ' This ζ, 27/16, is the value that the variation method gives for a helium atom with an orbital of this form.' : '');
    }
    const s = slider('sZ', 'vZ', v => fixed(v, 2), paint);
    Pa.onDraw = Pb.onDraw = () => paint(s.value()); paint(s.init());
  },

  'vxc-matrix'() {
    function show(name) {
      const c = ks.helium(name), l = c.last, half = l.K ? l.K.map(r => r.map(v => -0.5 * v)) : null;
      const third = name === 'HF' ? matrixHtml(half, 4, '−½<b>K</b>') : matrixHtml(l.xc.Vxc, 4, '<b>V</b><sup>xc</sup>');
      $('mKS').innerHTML = '<div class="mxrow">' + matrixHtml(c.h, 4, '<b>h</b>') + matrixHtml(l.J, 4, '<b>J</b>') + '</div><div class="mxrow">' + third + matrixHtml(l.F, 4, '<b>F</b>') + '</div>';
      $('rM').innerHTML = 'Orbital energies from <b>F</b>&thinsp;<b>C</b> = <b>S</b>&thinsp;<b>C</b>&thinsp;<b>ε</b>: ' + fixed(l.eps[0], 4) + ' (occupied) and ' + fixed(l.eps[1], 4) +
        EH + '. Energy: ' + fixed(l.E, 5) + EH + '.';
    }
    segmented('segM', show); show('LDA');
  }
});
})();
