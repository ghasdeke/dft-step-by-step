/* Density functional theory step by step: drawings that several pages share.
   DFT.draw.density: the electron density of an atom or a molecule as a picture (shading and contour lines).
   DFT.draw.rhoAt:   the density at given points.
   DFT.draw.watch:   redraw a picture when its canvas changes width. */
(function () {
'use strict';
const { fitCanvas, FS, FAM } = DFT;
const LEVELS = [0.3, 0.1, 0.03, 0.01];              // contour lines, in electrons per cubic bohr

// the density of a converged calculation at the points (x, z); x is the distance from the axis of the molecule
function rhoAt(calc, xs, zs) {
  const mol = calc.mol, P = calc.last.P, n = mol.n, m = xs.length, f = [], rho = new Float64Array(m);
  for (let i = 0; i < n; i++) {
    const a = new Float64Array(m), b = mol.fn[i];
    for (let q = 0; q < m; q++) {
      const dz = zs[q] - b.z, d2 = xs[q] * xs[q] + dz * dz; let v = 0;
      for (const p of b.prim) v += p.c * Math.exp(-p.a * d2);
      a[q] = v;
    }
    f.push(a);
  }
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    const p = (i === j ? 1 : 2) * P[i][j]; if (p === 0) continue;
    const fi = f[i], fj = f[j]; for (let q = 0; q < m; q++) rho[q] += p * fi[q] * fj[q];
  }
  return rho;
}

// The density in a plane that contains the axis of the molecule: blue shading (the darker, the higher the density),
// contour lines at LEVELS and black dots for the nuclei. opt: z0, z1 (the range along the axis in bohr; the height
// follows from the shape of the canvas, with the same scale), max (the density drawn in the darkest blue), bar (a
// scale bar of one bohr). Returns the scale and a function that gives the position (z, x) of a pixel.
function density(cv, calc, opt) {
  opt = opt || {};
  const { c, W, H } = fitCanvas(cv), z0 = opt.z0, z1 = opt.z1, s = W / (z1 - z0), half = H / 2 / s;
  const nx = Math.max(60, Math.round(W / 3)), ny = Math.max(30, Math.round(H / 3)), m = nx * ny, xs = new Float64Array(m), zs = new Float64Array(m);
  for (let j = 0, q = 0; j < ny; j++) for (let i = 0; i < nx; i++, q++) { zs[q] = z0 + (z1 - z0) * i / (nx - 1); xs[q] = half - 2 * half * j / (ny - 1); }
  const rho = rhoAt(calc, xs, zs), top = opt.max || 0.4;
  // the shading: a small picture with one pixel for each point of the mesh, enlarged smoothly
  const small = document.createElement('canvas'); small.width = nx; small.height = ny;
  const g = small.getContext('2d'), img = g.createImageData(nx, ny), d = img.data;
  for (let q = 0; q < m; q++) {
    const t = Math.pow(Math.min(1, rho[q] / top), 0.45), k = 4 * q;
    d[k] = 255 - t * (255 - 18); d[k + 1] = 255 - t * (255 - 68); d[k + 2] = 255 - t * (255 - 184); d[k + 3] = 255;
  }
  g.putImageData(img, 0, 0);
  const sx = W / (nx - 1), sy = H / (ny - 1);
  c.fillStyle = '#fff'; c.fillRect(0, 0, W, H);
  c.imageSmoothingEnabled = true; c.imageSmoothingQuality = 'high';
  c.drawImage(small, 0, 0, nx, ny, -sx / 2, -sy / 2, nx * sx, ny * sy);
  // the contour lines: in every cell of the mesh, the points where a level is crossed are joined
  c.strokeStyle = 'rgba(6, 30, 96, 0.5)'; c.lineWidth = 1; c.beginPath();
  for (const L of LEVELS) for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) {
    const q = j * nx + i, a = rho[q] - L, b = rho[q + 1] - L, e = rho[q + nx + 1] - L, f = rho[q + nx] - L;
    const pa = a > 0, pb = b > 0, pe = e > 0, pf = f > 0;
    if (pa === pb && pb === pe && pe === pf) continue;
    const pts = [];
    if (pa !== pb) pts.push(i + a / (a - b), j);
    if (pb !== pe) pts.push(i + 1, j + b / (b - e));
    if (pf !== pe) pts.push(i + f / (f - e), j + 1);
    if (pa !== pf) pts.push(i, j + a / (a - f));
    for (let k = 0; k + 3 < pts.length; k += 4) { c.moveTo(pts[k] * sx, pts[k + 1] * sy); c.lineTo(pts[k + 2] * sx, pts[k + 3] * sy); }
  }
  c.stroke();
  for (const a of calc.mol.atoms) {
    c.beginPath(); c.arc((a.z - z0) * s, H / 2, 3.4, 0, 2 * Math.PI); c.fillStyle = '#000'; c.fill(); c.lineWidth = 1.5; c.strokeStyle = '#fff'; c.stroke();
  }
  if (opt.bar) {
    const x = 12, y = H - 12;
    c.strokeStyle = '#000'; c.lineWidth = 1.5; c.beginPath(); c.moveTo(x, y); c.lineTo(x + s, y); c.moveTo(x, y - 4); c.lineTo(x, y + 4); c.moveTo(x + s, y - 4); c.lineTo(x + s, y + 4); c.stroke();
    c.font = (FS - 2) + 'px ' + FAM; c.fillStyle = '#000'; c.textAlign = 'left'; c.textBaseline = 'bottom'; c.fillText('1 bohr', x + s + 7, y + 6);
  }
  return { s, half, z0, z1, W, H, at: (px, py) => ({ z: z0 + px / s, x: half - py / s }) };
}

// redraw a picture when the width of its canvas changes
function watch(cv, f) {
  if (!window.ResizeObserver) return;
  let w = cv.getBoundingClientRect().width;
  new ResizeObserver(() => { const now = cv.getBoundingClientRect().width; if (now !== w) { w = now; f(); } }).observe(cv);
}

DFT.draw = { density, rhoAt, watch, LEVELS };
})();
