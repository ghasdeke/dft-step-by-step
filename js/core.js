/* Density functional theory step by step: code shared by all pages.
   Contents: colours and lettering of the figures, number formatting, a small plotting class for <canvas>, helpers for
   controls and matrices, and the navigation that is added to every page. The list of pages (toc.js) is written by build.py. */
(function () {
'use strict';

const PI = Math.PI, TWO_PI = 2 * Math.PI;
// lettering is black, axes are dark grey, curves are coloured. A and B are the two colours of the NMR pages (a deep blue
// and a blood red); C (ochre) and D (green) are added when a figure has more than two curves. The four have been checked
// for people with colour vision deficiencies; a fifth curve is drawn in black or grey. Each method keeps its colour on
// all pages: LDA blue, Hartree–Fock red, PBE ochre, PBE0 green, exact or reference values black or grey.
const COL = { ink: '#000000', ink2: '#333333', grid: '#e4e4e4', axis: '#555555', A: '#1244b8', B: '#a80f18', C: '#c98500', D: '#008a6c',
              ref: '#8a8a8a', other: '#8a8a8a', band: '#b4b4b4', fill: '#cccccc', mark: '#d2d2d2', fillA: 'rgba(18,68,184,0.16)', fillB: 'rgba(168,15,24,0.16)' };
// the colour and the name of each method, the same on all pages
const METHOD = { LDA: { col: COL.A, label: 'LDA', sw: 'blue' }, HF: { col: COL.B, label: 'Hartree–Fock', sw: 'red' }, PBE: { col: COL.C, label: 'PBE', sw: 'c' }, PBE0: { col: COL.D, label: 'PBE0', sw: 'd' } };
const FAM = '"Palatino Linotype", Palatino, "Book Antiqua", "URW Palladio L", "TeX Gyre Pagella", P052, Georgia, serif';
const FS = window.innerWidth < 560 ? 14 : 17;
const FONT = FS + 'px ' + FAM;
const HARTREE_EV = 27.211386, HARTREE_KJ = 2625.4996, HARTREE_KCAL = 627.5095, BOHR = 0.529177211;

const TOC = window.DFT_TOC || { title: 'Density functional theory step by step', sections: {}, pages: [] };
const PAGES = TOC.pages, SECTIONS = TOC.sections, SITE_TITLE = TOC.title;

// ------------------------------------------------------------------ helpers
const $ = id => document.getElementById(id);
function sup(e) {
  const map = { '-': '⁻', '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹' };
  return String(e).split('').map(c => map[c]).join('');
}
// a number with n significant figures; very large and very small numbers as a x 10^b
function sig(x, n) {
  n = n || 3;
  if (!isFinite(x)) return '–';
  if (x === 0) return '0';
  const a = Math.abs(x);
  if (a >= 1e5 || a < 1e-3) {
    let e = Math.floor(Math.log10(a)), m = x / Math.pow(10, e);
    if (Math.abs(Number(m.toFixed(n - 1))) >= 10) { m /= 10; e += 1; }
    return m.toFixed(n - 1).replace('-', '−') + ' × 10' + sup(e);
  }
  return String(Number(x.toPrecision(n))).replace('-', '−');
}
function fixed(x, d) { return isFinite(x) ? x.toFixed(d).replace('-', '−') : '–'; }
function sigHtml(x, n) {
  const back = { '⁻': '−', '⁰': '0', '¹': '1', '²': '2', '³': '3', '⁴': '4', '⁵': '5', '⁶': '6', '⁷': '7', '⁸': '8', '⁹': '9' };
  return sig(x, n).replace(/[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+/, m => '<sup>' + m.split('').map(c => back[c]).join('') + '</sup>');
}
function ticks(lo, hi, n) {
  const span = hi - lo, raw = span / Math.max(1, n);
  const p = Math.pow(10, Math.floor(Math.log10(raw))), e = raw / p;
  const step = p * (e >= 7.5 ? 10 : e >= 3.5 ? 5 : e >= 1.5 ? 2 : 1);
  const vals = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + 1e-9 * span; v += step) vals.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return { vals, step };
}
function fmtTick(v, step) {
  const d = Math.max(0, Math.min(8, -Math.floor(Math.log10(step) + 1e-9)));
  return v.toFixed(d).replace('-', '−');
}
// ticks at powers of ten for an axis that shows log10 of a quantity; labels '10^k'
function logTicks(lo, hi, every) {
  const t = []; for (let k = Math.ceil(lo); k <= Math.floor(hi); k += every || 1) t.push({ v: k, label: k === 0 ? '1' : '10^' + String(k).replace('-', '−') });
  return t;
}
// a matrix as an HTML table between round brackets; d: digits after the point; labels: optional row and column labels
function matrixHtml(M, d, name) {
  const rows = M.map(r => '<tr>' + r.map(v => '<td>' + fixed(v, d === undefined ? 4 : d) + '</td>').join('') + '</tr>').join('');
  return '<span class="mxeq">' + (name ? '<span class="mxname">' + name + ' =</span>' : '') + '<table class="mx"><tbody>' + rows + '</tbody></table></span>';
}

// ------------------------------------------------------------------ plotting on a canvas
class Plot {
  constructor(canvas, margin) {
    this.cv = typeof canvas === 'string' ? $(canvas) : canvas;
    this.ctx = this.cv.getContext('2d');
    this.buf = document.createElement('canvas'); this.g = this.buf.getContext('2d');
    this.m = Object.assign({ l: 78, r: 20, t: 14, b: 60 }, margin || {});
    this.hover = null; this.onPresent = null; this.onDraw = null; this.W = 0; this.H = 0;
    this.cv.addEventListener('pointermove', e => { const r = this.cv.getBoundingClientRect(); this.hover = { x: e.clientX - r.left, y: e.clientY - r.top }; this.present(); });
    this.cv.addEventListener('pointerleave', () => { this.hover = null; this.present(); });
    if (window.ResizeObserver) new ResizeObserver(() => { if (this.resize() && this.onDraw) this.onDraw(); }).observe(this.cv);
    this.resize();
  }
  resize() {
    const r = this.cv.getBoundingClientRect(), dpr = window.devicePixelRatio || 1;
    const W = Math.max(160, r.width), H = Math.max(80, r.height);
    if (W === this.W && H === this.H && dpr === this.dpr) return false;
    this.W = W; this.H = H; this.dpr = dpr;
    for (const c of [this.cv, this.buf]) { c.width = Math.round(W * dpr); c.height = Math.round(H * dpr); }
    this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0); this.g.setTransform(dpr, 0, 0, dpr, 0, 0);
    return true;
  }
  scale(x0, x1, y0, y1) { this.x0 = x0; this.x1 = x1; this.y0 = y0; this.y1 = y1; }
  get pw() { return this.W - this.m.l - this.m.r; }
  get ph() { return this.H - this.m.t - this.m.b; }
  X(x) { return this.m.l + (x - this.x0) / (this.x1 - this.x0) * this.pw; }
  Y(y) { return this.H - this.m.b - (y - this.y0) / (this.y1 - this.y0) * this.ph; }
  xInv(px) { return this.x0 + (px - this.m.l) / this.pw * (this.x1 - this.x0); }
  yInv(py) { return this.y0 + (this.H - this.m.b - py) / this.ph * (this.y1 - this.y0); }
  clear() { this.g.fillStyle = '#fff'; this.g.fillRect(0, 0, this.W, this.H); }
  // opt: xTicks / yTicks as arrays of {v, label}; noY: no y axis; noGridX / noGridY; zero: a line at y = 0
  axes(xl, yl, opt) {
    opt = opt || {};
    const g = this.g, m = this.m, W = this.W, H = this.H, y0 = H - m.b;
    this.clear();
    let xt = opt.xTicks, yt = opt.yTicks;
    if (!xt) { const t = ticks(this.x0, this.x1, Math.max(this.pw < 200 ? 2 : 3, Math.floor(this.pw / 110))); xt = t.vals.map(v => ({ v, label: fmtTick(v, t.step) })); }
    if (!yt) { const t = ticks(this.y0, this.y1, Math.max(2, Math.floor(this.ph / 62))); yt = t.vals.map(v => ({ v, label: fmtTick(v, t.step) })); }
    g.lineWidth = 1; g.strokeStyle = COL.grid; g.beginPath();
    if (!opt.noGridX) for (const t of xt) { const x = Math.round(this.X(t.v)) + 0.5; g.moveTo(x, m.t); g.lineTo(x, y0); }
    if (!opt.noY && !opt.noGridY) for (const t of yt) { const y = Math.round(this.Y(t.v)) + 0.5; g.moveTo(m.l, y); g.lineTo(W - m.r, y); }
    g.stroke();
    if (opt.zero && this.y0 < 0 && this.y1 > 0) { g.strokeStyle = COL.ref; g.lineWidth = 1; g.beginPath(); const y = Math.round(this.Y(0)) + 0.5; g.moveTo(m.l, y); g.lineTo(W - m.r, y); g.stroke(); }
    g.strokeStyle = COL.axis; g.lineWidth = 1.3; g.lineCap = 'square'; g.beginPath();
    if (!opt.noY) { g.moveTo(m.l, m.t); g.lineTo(m.l, y0); } else g.moveTo(m.l, y0);
    g.lineTo(W - m.r, y0);
    for (const t of xt) { const x = this.X(t.v); g.moveTo(x, y0); g.lineTo(x, y0 + 6); }
    if (!opt.noY) for (const t of yt) { const y = this.Y(t.v); g.moveTo(m.l, y); g.lineTo(m.l - 6, y); }
    g.stroke(); g.lineCap = 'butt';
    g.font = FONT; g.fillStyle = COL.ink; g.textAlign = 'center'; g.textBaseline = 'top';
    for (const t of xt) this.label(g, t.label, this.X(t.v), y0 + 10, 'center');
    if (!opt.noY) { g.textBaseline = 'middle'; for (const t of yt) this.label(g, t.label, m.l - 11, this.Y(t.v), 'right'); }
    g.font = FONT; g.textAlign = 'center'; g.textBaseline = 'bottom';
    if (xl) {
      let w = g.measureText(xl).width;
      if (w > W - 8) { g.font = Math.floor(FS * (W - 8) / w) + 'px ' + FAM; w = g.measureText(xl).width; }
      g.fillText(xl, Math.min(Math.max(m.l + this.pw / 2, w / 2 + 4), W - w / 2 - 4), H - 4); g.font = FONT;
    }
    if (yl) { g.save(); g.translate(FS * 0.5 + 6, m.t + this.ph / 2); g.rotate(-PI / 2); g.textBaseline = 'middle'; g.fillText(yl, 0, 0); g.restore(); }
  }
  // a label; 'base^exponent' is drawn with a small raised exponent
  label(g, str, x, y, align) {
    const parts = String(str).split('^');
    g.font = FONT; g.textAlign = align;
    if (parts.length !== 2) { g.fillText(str, x, y); return; }
    const small = Math.round(FS * 0.72) + 'px ' + FAM;
    g.font = small; const we = g.measureText(parts[1]).width; g.font = FONT; const wb = g.measureText(parts[0]).width;
    const left = align === 'right' ? x - wb - we : align === 'center' ? x - (wb + we) / 2 : x;
    g.textAlign = 'left'; g.fillText(parts[0], left, y);
    g.font = small; g.fillText(parts[1], left + wb + 1, y - FS * 0.36); g.font = FONT; g.textAlign = align;
  }
  clip(g) { g.beginPath(); g.rect(this.m.l, this.m.t - 1, this.pw + 1, this.ph + 2); g.clip(); }
  line(n, xf, yf, color, lw, dash) {
    const g = this.g; g.save(); this.clip(g); g.beginPath(); let pen = false;
    for (let i = 0; i < n; i++) {
      const yv = yf(i); if (!isFinite(yv)) { pen = false; continue; }
      const x = this.X(xf(i)), y = this.Y(yv); if (pen) g.lineTo(x, y); else g.moveTo(x, y); pen = true;
    }
    g.strokeStyle = color; g.lineWidth = lw; g.lineJoin = 'round'; g.lineCap = 'round'; if (dash) g.setLineDash(dash);
    g.stroke(); g.restore();
  }
  area(n, xf, yf, base, fill) {
    const g = this.g; g.save(); this.clip(g); g.beginPath(); g.moveTo(this.X(xf(0)), this.Y(base));
    for (let i = 0; i < n; i++) g.lineTo(this.X(xf(i)), this.Y(yf(i)));
    g.lineTo(this.X(xf(n - 1)), this.Y(base)); g.closePath(); g.fillStyle = fill; g.fill(); g.restore();
  }
  dots(n, xf, yf, r, fill, stroke) {
    const g = this.g; g.save(); this.clip(g);
    for (let i = 0; i < n; i++) {
      g.beginPath(); g.arc(this.X(xf(i)), this.Y(yf(i)), typeof r === 'function' ? r(i) : r, 0, TWO_PI);
      if (fill) { g.fillStyle = fill; g.fill(); }
      if (stroke) { g.strokeStyle = stroke; g.lineWidth = 2; g.stroke(); }
    }
    g.restore();
  }
  // a bar from the value y0 to the value y1 between x - half and x + half (half in pixels)
  bar(x, y0, y1, half, fill) {
    const g = this.g, a = this.Y(y0), b = this.Y(y1);
    g.fillStyle = fill; g.fillRect(this.X(x) - half, Math.min(a, b), 2 * half, Math.abs(a - b));
  }
  vdash(x, color, y0, y1) {
    const g = this.g, px = this.X(x);
    g.save(); this.clip(g); g.strokeStyle = color || COL.ink2; g.setLineDash([5, 4]); g.lineWidth = 1.3; g.beginPath();
    g.moveTo(px, this.Y(y1 === undefined ? this.y1 : y1)); g.lineTo(px, this.Y(y0 === undefined ? this.y0 : y0)); g.stroke(); g.restore();
  }
  hdash(y, color, x0, x1) {
    const g = this.g, py = this.Y(y);
    g.save(); this.clip(g); g.strokeStyle = color || COL.ink2; g.setLineDash([5, 4]); g.lineWidth = 1.3; g.beginPath();
    g.moveTo(this.X(x0 === undefined ? this.x0 : x0), py); g.lineTo(this.X(x1 === undefined ? this.x1 : x1), py); g.stroke(); g.restore();
  }
  text(str, x, y, align, color, base) {
    const g = this.g; g.font = FONT; g.fillStyle = color || COL.ink; g.textAlign = align || 'left'; g.textBaseline = base || 'middle';
    g.fillText(str, this.X(x), this.Y(y));
  }
  message(text) {
    const g = this.g; g.font = FONT; g.fillStyle = COL.ink2; g.textAlign = 'center'; g.textBaseline = 'middle';
    g.fillText(text, this.m.l + this.pw / 2, this.m.t + this.ph / 2);
  }
  // copy the finished drawing to the screen, then draw what moves (markers, the value under the pointer)
  present() {
    const c = this.ctx; c.save(); c.setTransform(1, 0, 0, 1, 0, 0);
    c.clearRect(0, 0, this.cv.width, this.cv.height); c.drawImage(this.buf, 0, 0); c.restore();
    if (this.onPresent) this.onPresent(c);
  }
  hoverX() {
    if (!this.hover) return null;
    const x = this.xInv(this.hover.x);
    return (x >= Math.min(this.x0, this.x1) && x <= Math.max(this.x0, this.x1)) ? x : null;
  }
  vline(c, x, color) {
    const px = Math.round(this.X(x)) + 0.5;
    if (px < this.m.l || px > this.W - this.m.r + 1) return;
    c.save(); c.strokeStyle = color; c.lineWidth = 1.2; c.beginPath(); c.moveTo(px, this.m.t); c.lineTo(px, this.H - this.m.b); c.stroke(); c.restore();
  }
  marker(c, x, y, r, fill, stroke) {
    c.save(); c.beginPath(); c.arc(this.X(x), this.Y(y), r, 0, TWO_PI);
    c.fillStyle = fill; c.fill(); c.strokeStyle = stroke || '#fff'; c.lineWidth = 2; c.stroke(); c.restore();
  }
  tag(c, text) {
    c.save(); c.font = FONT; const w = c.measureText(text).width + 18, h = FS + 14;
    const x = this.W - this.m.r - w - 2, y = this.m.t + 2;
    c.fillStyle = 'rgba(255,255,255,0.96)'; c.fillRect(x, y, w, h);
    c.strokeStyle = '#000'; c.lineWidth = 1; c.strokeRect(x + 0.5, y + 0.5, w - 1, h - 1);
    c.fillStyle = COL.ink; c.textAlign = 'left'; c.textBaseline = 'middle'; c.fillText(text, x + 9, y + h / 2 + 1); c.restore();
  }
  // the usual hover: a vertical line at the pointer and a tag with the text that f(x) returns
  hoverTag(f) {
    this.onPresent = c => { const x = this.hoverX(); if (x !== null) { const t = f(x, c); if (t) { this.vline(c, x, COL.ink2); this.tag(c, t); } } };
  }
}
// a bar chart on a Plot. cats: names of the groups; series: [{ values, color }]; opt: y0, y1 (range), yl (axis label),
// d (digits of the numbers written at the bars), labels: false for no numbers
function barChart(P, cats, series, opt) {
  opt = opt || {};
  const n = cats.length, m = series.length, d = opt.d === undefined ? 3 : opt.d;
  P.scale(0, n, opt.y0, opt.y1);
  P.axes('', opt.yl || '', { xTicks: cats.map((c, i) => ({ v: i + 0.5, label: c })), noGridX: true, zero: true });
  const g = P.g, slot = P.pw / n, bw = Math.min(64, slot * 0.72 / m);
  for (let i = 0; i < n; i++) for (let s = 0; s < m; s++) {
    const v = series[s].values[i]; if (v === null || v === undefined || !isFinite(v)) continue;
    const xc = P.X(i + 0.5) + (s - (m - 1) / 2) * (bw + 2), y = P.Y(v), y0 = P.Y(0);
    g.fillStyle = series[s].color; g.fillRect(xc - bw / 2, Math.min(y, y0), bw, Math.abs(y - y0));
    if (opt.labels !== false) {
      g.font = (m > 1 && slot < 150 ? Math.round(FS * 0.82) : FS) + 'px ' + FAM; g.fillStyle = COL.ink; g.textAlign = 'center';
      g.textBaseline = v >= 0 ? 'bottom' : 'top'; g.fillText(fixed(v, d), xc, y + (v >= 0 ? -4 : 5));
    }
  }
  g.font = FONT;
}
// A line of text on a canvas in which the symbols of the pages keep their form: a word that is a single Latin letter,
// alone or followed by _ and a subscript (T, J, V_ne, E_xc), is drawn in italics with a small lowered subscript.
function symText(g, str, x, y, align) {
  const it = 'italic ' + FONT, small = Math.round(FS * 0.72) + 'px ' + FAM, parts = [];
  let w = 0;
  for (const word of String(str).split(' ')) {
    const m = /^([A-Za-z])(?:_(.+))?$/.exec(word), a = m ? { t: m[1], f: it, s: m[2] } : { t: word, f: FONT };
    g.font = a.f; a.w = g.measureText(a.t).width; a.ws = 0;
    if (a.s) { g.font = small; a.ws = g.measureText(a.s).width + 1; }
    parts.push(a); w += a.w + a.ws;
  }
  g.font = FONT; const sp = g.measureText(' ').width, keep = g.textAlign; w += sp * (parts.length - 1);
  let left = align === 'center' ? x - w / 2 : align === 'right' ? x - w : x;
  g.textAlign = 'left';
  for (const a of parts) {
    g.font = a.f; g.fillText(a.t, left, y); left += a.w;
    if (a.s) { g.font = small; g.fillText(a.s, left + 1, y + FS * 0.28); left += a.ws; }
    left += sp;
  }
  g.font = FONT; g.textAlign = keep;
}
// an arrow from (x1, y1) to (x2, y2) in canvas coordinates
function arrow(c, x1, y1, x2, y2, color, lw) {
  const len = Math.hypot(x2 - x1, y2 - y1);
  c.save(); c.strokeStyle = color; c.fillStyle = color; c.lineWidth = lw || 2; c.lineCap = 'round';
  if (len < 12) { c.beginPath(); c.arc(x1, y1, 3.2, 0, TWO_PI); c.fill(); c.restore(); return; }
  const ux = (x2 - x1) / len, uy = (y2 - y1) / len, h = 7 + 2.2 * (lw || 2), w = 2.6 + 1.3 * (lw || 2);
  c.beginPath(); c.moveTo(x1, y1); c.lineTo(x2 - h * ux * 0.7, y2 - h * uy * 0.7); c.stroke();
  c.beginPath(); c.moveTo(x2, y2); c.lineTo(x2 - h * ux + w * uy, y2 - h * uy - w * ux); c.lineTo(x2 - h * ux - w * uy, y2 - h * uy + w * ux); c.closePath(); c.fill();
  c.restore();
}
// a canvas without axes, sized for sharp lines on any screen; returns the drawing context and the size in CSS pixels
function fitCanvas(cv) {
  const r = cv.getBoundingClientRect(), dpr = window.devicePixelRatio || 1;
  const w = Math.round(r.width * dpr), h = Math.round(r.height * dpr);
  if (cv.width !== w || cv.height !== h) { cv.width = w; cv.height = h; }
  const c = cv.getContext('2d'); c.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { c, W: r.width, H: r.height };
}
// a group of buttons of which one is selected
function segmented(el, onChange) {
  el = typeof el === 'string' ? $(el) : el;
  el.addEventListener('click', e => {
    const b = e.target.closest('button'); if (!b || !el.contains(b)) return;
    for (const x of el.querySelectorAll('button')) { x.classList.toggle('on', x === b); x.setAttribute('aria-pressed', x === b ? 'true' : 'false'); }
    onChange(b.dataset.v, b);
  });
  for (const x of el.querySelectorAll('button')) x.setAttribute('aria-pressed', x.classList.contains('on') ? 'true' : 'false');
  const on = el.querySelector('button.on');
  return { value: () => (el.querySelector('button.on') || {}).dataset.v, first: on ? on.dataset.v : null };
}
// a slider: calls onChange(value) when it moves and writes show(value) into the element with the id valId
function slider(id, valId, show, onChange) {
  const el = $(id), out = valId ? $(valId) : null;
  const upd = () => { const v = Number(el.value); if (out) out.innerHTML = show(v); return v; };
  el.addEventListener('input', () => onChange(upd()));
  return { value: () => Number(el.value), init: upd, set(v) { el.value = v; upd(); } };
}
// run f after the page has been drawn once, so that a calculation that takes a moment does not delay the text
// runs f after the page has been painted; in a tab that is not visible, where nothing is painted, after 400 ms
function later(f) {
  let done = false; const go = () => { if (!done) { done = true; f(); } };
  requestAnimationFrame(() => setTimeout(go, 0)); setTimeout(go, 400);
}

// ------------------------------------------------------------------ navigation added to every page
function chrome() {
  const here = decodeURIComponent(location.pathname.split('/').pop() || 'index.html').toLowerCase();
  const idx = PAGES.findIndex(p => p.file === here), total = PAGES.length;
  const last = idx === total - 1;
  const prev = idx > 0 ? PAGES[idx - 1] : { file: 'index.html', title: 'Contents' };
  const next = last ? { file: 'calculation.html', title: 'A calculation of your own' } : PAGES[idx + 1];
  const start = here === 'index.html' && total > 0;
  const top = document.createElement('header'); top.className = 'top';
  top.innerHTML = '<a class="site" href="index.html">' + SITE_TITLE + '</a><span class="right">' +
    (idx >= 0 ? '<a class="turn" rel="prev" href="' + prev.file + '" title="' + prev.title + '">← Back</a><span>Page ' + (idx + 1) + ' of ' + total +
                '</span><a class="turn" rel="next" href="' + next.file + '" title="' + next.title + '">Next →</a>' : '') +
    (start ? '<a class="turn" rel="next" href="' + PAGES[0].file + '" title="' + PAGES[0].title + '">Next →</a>' : '') +
    '<a href="index.html#contents">Contents</a><button class="mode" type="button"></button></span>';
  const keys = (left, right) => document.addEventListener('keydown', e => {
    if (e.altKey || e.ctrlKey || e.metaKey || e.shiftKey) return;
    const tag = (document.activeElement && document.activeElement.tagName) || '';
    if (/^(INPUT|SELECT|TEXTAREA|BUTTON|SUMMARY)$/.test(tag)) return;
    if (e.key === 'ArrowRight' && right) location.href = right;
    if (e.key === 'ArrowLeft' && left) location.href = left;
  });
  if (start) keys(null, PAGES[0].file);
  document.body.insertBefore(top, document.body.firstChild);
  // the switch between the light and the dark view. The choice is kept in the name of the browser tab, so that it holds
  // while the reader turns the pages; the line in the head of each page (build.py) applies it before the page is drawn.
  // Nothing is stored, and the choice is gone when the tab is closed.
  const root = document.documentElement, mode = top.querySelector('.mode');
  const label = () => { const dark = root.classList.contains('dark');
    mode.textContent = dark ? 'Light mode' : 'Dark mode'; mode.title = dark ? 'Show the pages light' : 'Show the pages dark'; };
  mode.addEventListener('click', e => {
    const dark = !root.classList.contains('dark');
    root.classList.toggle('dark', dark);
    if (dark) window.name = 'dft-dark'; else if (window.name === 'dft-dark') window.name = '';
    label();
    if (e.detail > 0) mode.blur();                  // after a click with the mouse, the arrow keys turn the pages again
  });
  // a page that the browser shows again from its memory (the back button) takes the choice made on the other pages
  window.addEventListener('pageshow', () => { root.classList.toggle('dark', window.name === 'dft-dark'); label(); });
  label();
  if (idx >= 0) {
    const p = PAGES[idx], main = document.querySelector('main'), text = main.querySelector('.text') || main;
    const bar = document.createElement('div'); bar.className = 'progress';
    bar.innerHTML = '<span style="width:' + (100 * (idx + 1) / total).toFixed(1) + '%"></span>';
    top.after(bar);
    const part = document.createElement('div'); part.className = 'part';
    part.innerHTML = '<span class="n">' + p.sec + '</span>' + SECTIONS[p.sec];
    text.insertBefore(part, text.firstChild);
    let n = 0; for (let i = 0; i <= idx; i++) if (!PAGES[i].nofig) n++;          // figures are numbered through all pages
    for (const el of main.querySelectorAll('.fignum')) el.textContent = 'Fig. ' + n;
    const on = document.createElement('p'); on.className = 'onward';
    on.innerHTML = '<span class="lead">Next:</span><a rel="next" href="' + next.file + '">' + next.title + ' →</a>';
    text.appendChild(on);
    keys(prev.file, next.file);
  }
  const foot = document.createElement('footer'); foot.className = 'site';
  foot.innerHTML = 'The calculations of these pages run in your browser; nothing is loaded from other servers. ' +
    '<a href="checks.html">How the calculations were checked</a>.' + (idx >= 0 || start ? ' The arrow keys ← and → turn the pages.' : '') +
    '<span class="legal">© 2026 Shadan Ghassemi, <a href="legal.html#licence">CC BY-NC 4.0</a> · <a href="about.html">About these pages</a> · ' +
    '<a href="legal.html">Legal notice (Impressum)</a> · <a href="legal.html#privacy">Privacy</a></span>';
  document.body.appendChild(foot);
  // definitions that the small drawings of the pages share: the shading of an electron cloud and an arrow head
  document.body.insertAdjacentHTML('afterbegin', '<svg width="0" height="0" style="position:absolute" aria-hidden="true"><defs>' +
    '<radialGradient id="cl"><stop offset="0" stop-color="#1244b8" stop-opacity="0.8"/><stop offset="1" stop-color="#1244b8" stop-opacity="0"/></radialGradient>' +
    '<radialGradient id="clr"><stop offset="0" stop-color="#a80f18" stop-opacity="0.75"/><stop offset="1" stop-color="#a80f18" stop-opacity="0"/></radialGradient>' +
    '<marker id="ah" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M0 0.8L10 5L0 9.2z" fill="#444"/></marker>' +
    '</defs></svg>');
}

window.DFT = Object.assign(window.DFT || {}, { PI, TWO_PI, COL, METHOD, FONT, FAM, FS, HARTREE_EV, HARTREE_KJ, HARTREE_KCAL, BOHR, PAGES, SECTIONS, SITE_TITLE,
  page: decodeURIComponent(location.pathname.split('/').pop() || 'index.html').replace(/\.html$/i, '').toLowerCase(),
  $, sig, sigHtml, sup, fixed, ticks, fmtTick, logTicks, matrixHtml, Plot, barChart, arrow, symText, fitCanvas, segmented, slider, later,
  // a figure script registers its figures by the name of the page; the one that belongs to this page is run
  figures(map) { const f = map[window.DFT.page]; if (f) { try { f(); } catch (err) { console.error(err); window.DFT.figError = String((err && err.stack) || err); } } } });
chrome();
})();
