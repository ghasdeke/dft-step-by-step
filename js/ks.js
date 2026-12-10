/* Density functional theory step by step: the calculation itself.
   Closed-shell Kohn–Sham and Hartree–Fock calculations for atoms and linear molecules. All nuclei lie on the z axis and
   all basis functions are s-type Gaussians, so that every integral over basis functions has a short closed formula and
   the density has cylindrical symmetry. Contents: Boys function, basis sets, integrals, grids (radial points, angular
   points, Becke's weights), density functionals with their first derivatives, and the self-consistent field.
   Atomic units throughout (energies in hartree, lengths in bohr). */
(function () {
'use strict';
const PI = Math.PI;
const Z_OF = { H: 1, He: 2, Li: 3, Be: 4 };

// ------------------------------------------------------------------ small matrices (arrays of rows)
const zeros = n => Array.from({ length: n }, () => new Array(n).fill(0));
function matmul(A, B) {
  const n = A.length, C = zeros(n);
  for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) { const a = A[i][k]; if (a !== 0) for (let j = 0; j < n; j++) C[i][j] += a * B[k][j]; }
  return C;
}
const transpose = A => A[0].map((_, j) => A.map(r => r[j]));
function trace2(A, B) { let s = 0; const n = A.length; for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) s += A[i][j] * B[j][i]; return s; }
// eigenvalues and eigenvectors of a symmetric matrix by Jacobi rotations; eigenvalues in ascending order,
// vec[k][i]: component k of eigenvector i
function jacobi(A) {
  const n = A.length, a = A.map(r => r.slice()), v = zeros(n);
  for (let i = 0; i < n; i++) v[i][i] = 1;
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0, dia = 0;
    for (let i = 0; i < n; i++) { dia += a[i][i] * a[i][i]; for (let j = i + 1; j < n; j++) off += a[i][j] * a[i][j]; }
    if (off <= 1e-30 * (dia + 1e-300)) break;
    for (let p = 0; p < n - 1; p++) for (let q = p + 1; q < n; q++) {
      if (Math.abs(a[p][q]) < 1e-300) continue;
      const th = (a[q][q] - a[p][p]) / (2 * a[p][q]);
      const t = (th >= 0 ? 1 : -1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
      for (let k = 0; k < n; k++) { const x = a[p][k], y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
      for (let k = 0; k < n; k++) { const x = v[k][p], y = v[k][q]; v[k][p] = c * x - s * y; v[k][q] = s * x + c * y; }
    }
  }
  const order = a.map((_, i) => i).sort((i, j) => a[i][i] - a[j][j]);
  return { val: order.map(i => a[i][i]), vec: v.map(row => order.map(i => row[i])) };
}

// ------------------------------------------------------------------ Boys function F0(t) = (1/2) sqrt(pi/t) erf(sqrt t)
function boys0(t) {
  if (t < 1e-13) return 1 - t / 3;
  if (t > 36) return 0.5 * Math.sqrt(PI / t);
  let term = 1, sum = 1;                                   // exp(-t) * sum of (2t)^k / (2k+1)!!, all terms positive
  for (let k = 1; k < 400; k++) { term *= 2 * t / (2 * k + 1); sum += term; if (term < 1e-17 * sum) break; }
  return Math.exp(-t) * sum;
}
const erf = x => x < 0 ? -erf(-x) : 2 * x / Math.sqrt(PI) * boys0(x * x);

// ------------------------------------------------------------------ basis sets: for each element a list of contracted
// s functions, each a list of [exponent, coefficient]. Only the s functions of each set are kept.
const BASIS = {
  'STO-3G': {
    H:  [[[3.42525091, 0.15432897], [0.62391373, 0.53532814], [0.16885540, 0.44463454]]],
    He: [[[6.36242139, 0.15432897], [1.15892300, 0.53532814], [0.31364979, 0.44463454]]]
  },
  '6-31G': {
    H:  [[[18.7311370, 0.03349460], [2.8253937, 0.23472695], [0.6401217, 0.81375733]], [[0.1612778, 1]]],
    He: [[[38.421634, 0.023766], [5.778030, 0.154679], [1.241774, 0.469630]], [[0.297964, 1]]]
  },
  '6-311G': {
    H:  [[[33.86500, 0.0254938], [5.094790, 0.190373], [1.158790, 0.852161]], [[0.325840, 1]], [[0.102741, 1]]],
    He: [[[98.12430, 0.0287452], [14.76890, 0.208061], [3.318830, 0.837635]], [[0.874047, 1]], [[0.244564, 1]]]
  }
};
// n uncontracted s functions whose exponents form a geometric series (an 'even-tempered' set)
function evenTempered(a0, ratio, n) { const sh = []; for (let k = 0; k < n; k++) sh.push([[a0 * Math.pow(ratio, k), 1]]); return sh; }
BASIS.large = { H: evenTempered(0.02, 2.5, 12), He: evenTempered(0.06, 2.4, 14), Be: evenTempered(0.03, 2.3, 18) };

// atoms: [{ el: 'He', z: 0 }, ...]; basis: a name from BASIS or an object { element: shells }
function molecule(atoms, basis, charge) {
  const set = typeof basis === 'string' ? BASIS[basis] : basis, fn = [];
  atoms.forEach((at, ia) => {
    for (const sh of set[at.el]) {
      const prim = sh.map(([a, c]) => ({ a, c: c * Math.pow(2 * a / PI, 0.75) }));
      let s = 0; for (const p of prim) for (const q of prim) s += p.c * q.c * Math.pow(PI / (p.a + q.a), 1.5);
      for (const p of prim) p.c /= Math.sqrt(s);                               // the contracted function is normalized
      fn.push({ atom: ia, z: at.z, prim });
    }
  });
  const at = atoms.map(a => ({ el: a.el, Z: Z_OF[a.el], z: a.z, R: a.R || 1 }));
  let ne = -(charge || 0); for (const a of at) ne += a.Z;
  let vnn = 0; for (let i = 0; i < at.length; i++) for (let j = 0; j < i; j++) vnn += at[i].Z * at[j].Z / Math.abs(at[i].z - at[j].z);
  return { atoms: at, fn, n: fn.length, nel: ne, nocc: ne / 2, vnn, basis: typeof basis === 'string' ? basis : 'custom', set };
}

// ------------------------------------------------------------------ integrals over the basis functions
// S overlap, T kinetic energy, V attraction to the nuclei, eri(i,j,k,l) = (ij|kl) repulsion of two charge clouds
function integrals(mol) {
  const n = mol.n, fn = mol.fn, S = zeros(n), T = zeros(n), V = zeros(n), pairs = [];
  const idx = (i, j) => i >= j ? i * (i + 1) / 2 + j : j * (j + 1) / 2 + i;
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    const list = [], R = fn[i].z - fn[j].z;
    for (const pa of fn[i].prim) for (const pb of fn[j].prim) {
      const p = pa.a + pb.a, mu = pa.a * pb.a / p, K = pa.c * pb.c * Math.exp(-mu * R * R), P = (pa.a * fn[i].z + pb.a * fn[j].z) / p;
      const s = K * Math.pow(PI / p, 1.5);
      S[i][j] += s; T[i][j] += mu * (3 - 2 * mu * R * R) * s;
      for (const at of mol.atoms) V[i][j] -= at.Z * K * 2 * PI / p * boys0(p * (P - at.z) * (P - at.z));
      list.push({ p, P, K });
    }
    S[j][i] = S[i][j]; T[j][i] = T[i][j]; V[j][i] = V[i][j];
    pairs.push(list);
  }
  const np = pairs.length, store = new Float64Array(np * np), C = 2 * Math.pow(PI, 2.5);
  for (let a = 0; a < np; a++) for (let b = 0; b <= a; b++) {
    let v = 0;
    for (const x of pairs[a]) for (const y of pairs[b]) {
      const pq = x.p + y.p, d = x.P - y.P;
      v += x.K * y.K * C / (x.p * y.p * Math.sqrt(pq)) * boys0(x.p * y.p / pq * d * d);
    }
    store[a * np + b] = store[b * np + a] = v;
  }
  const eri = (i, j, k, l) => store[idx(i, j) * np + idx(k, l)];
  // X = S^(-1/2), used to bring F C = S C eps to the form of an ordinary eigenvalue problem
  const es = jacobi(S), X = zeros(n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) for (let k = 0; k < n; k++) X[i][j] += es.vec[i][k] * es.vec[j][k] / Math.sqrt(es.val[k]);
  return { n, S, T, V, eri, X, npair: np, nunique: np * (np + 1) / 2, sMin: es.val[0] };
}
// Coulomb matrix J_ij = sum_kl P_kl (ij|kl) and exchange matrix K_ij = sum_kl P_kl (ik|jl)
function coulomb(ints, P) {
  const n = ints.n, J = zeros(n);
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    let s = 0; for (let k = 0; k < n; k++) for (let l = 0; l < n; l++) s += P[k][l] * ints.eri(i, j, k, l);
    J[i][j] = J[j][i] = s;
  }
  return J;
}
function exchange(ints, P) {
  const n = ints.n, K = zeros(n);
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    let s = 0; for (let k = 0; k < n; k++) for (let l = 0; l < n; l++) s += P[k][l] * ints.eri(i, k, j, l);
    K[i][j] = K[j][i] = s;
  }
  return K;
}
// solve F C = S C eps; returns orbital energies, coefficients C[mu][i] and the density matrix of the nocc lowest orbitals
function solve(ints, F, nocc) {
  const n = ints.n, X = ints.X, e = jacobi(matmul(X, matmul(F, X))), C = matmul(X, e.vec), P = zeros(n);
  for (let i = 0; i < n; i++) {                              // sign: the largest coefficient of each orbital is positive
    let big = 0; for (let k = 0; k < n; k++) if (Math.abs(C[k][i]) > Math.abs(big)) big = C[k][i];
    if (big < 0) for (let k = 0; k < n; k++) C[k][i] = -C[k][i];
  }
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) for (let k = 0; k < nocc; k++) P[i][j] += 2 * C[i][k] * C[j][k];
  return { eps: e.val, C, P };
}

// ------------------------------------------------------------------ grids
// Radial points: Gauss–Chebyshev points x_i (second kind) on (-1, 1), mapped to r = R (1 + x) / (1 - x) (Becke 1988).
// The weights contain r^2 and the derivative dr/dx, but not the factor from the angles.
function radialBecke(n, R) {
  const r = new Float64Array(n), w = new Float64Array(n);
  for (let i = 1; i <= n; i++) {
    const th = i * PI / (n + 1), x = Math.cos(th);
    r[n - i] = R * (1 + x) / (1 - x);
    w[n - i] = PI / (n + 1) * Math.sin(th) * 2 * R / ((1 - x) * (1 - x)) * r[n - i] * r[n - i];
  }
  return { r, w };
}
// n equally spaced points up to rmax (midpoints of n intervals), for comparison
function radialUniform(n, rmax) {
  const r = new Float64Array(n), w = new Float64Array(n), h = rmax / n;
  for (let i = 0; i < n; i++) { r[i] = (i + 0.5) * h; w[i] = h * r[i] * r[i]; }
  return { r, w };
}
// Gauss–Legendre points and weights on (-1, 1)
function gaussLegendre(n) {
  const x = new Float64Array(n), w = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    let t = Math.cos(PI * (i + 0.75) / (n + 0.5)), dp = 1;
    for (let it = 0; it < 100; it++) {
      let p0 = 1, p1 = t;
      for (let k = 2; k <= n; k++) { const p2 = ((2 * k - 1) * t * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
      dp = n * (t * p1 - p0) / (t * t - 1);
      const dt = p1 / dp; t -= dt; if (Math.abs(dt) < 1e-15) break;
    }
    let p0 = 1, p1 = t; for (let k = 2; k <= n; k++) { const p2 = ((2 * k - 1) * t * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
    dp = n * (t * p1 - p0) / (t * t - 1);
    x[n - 1 - i] = t; w[n - 1 - i] = 2 / ((1 - t * t) * dp * dp);
  }
  return { x, w };
}
// Becke's weight of atom ia at the point (x, z): a smooth function that is 1 near atom ia and 0 near the other atoms
const beckeStep = (mu, k) => { for (let i = 0; i < k; i++) mu = 1.5 * mu - 0.5 * mu * mu * mu; return 0.5 * (1 - mu); };
function beckeWeight(atoms, ia, x, z, k) {
  const m = atoms.length; if (m === 1) return 1;
  const d = atoms.map(a => Math.hypot(x, z - a.z)); let mine = 0, sum = 0;
  for (let i = 0; i < m; i++) {
    let p = 1;
    for (let j = 0; j < m; j++) if (j !== i) p *= beckeStep((d[i] - d[j]) / Math.abs(atoms[i].z - atoms[j].z), k);
    sum += p; if (i === ia) mine = p;
  }
  return mine / sum;
}
// The grid of a molecule: for every atom nr radial points times na directions. Because nothing depends on the angle
// about the z axis, a direction is given by cos(theta) alone and carries the weight 2 pi times its Gauss–Legendre weight.
// For a single atom nothing depends on the direction at all: one direction with the weight 4 pi.
// opt.k: number of iterations in Becke's step function (3); opt.uniform: equally spaced radial points up to this radius
function makeGrid(mol, nr, na, opt) {
  opt = opt || {};
  const single = mol.atoms.length === 1, k = opt.k === undefined ? 3 : opt.k;
  if (single) na = 1;
  const gl = single ? { x: [0], w: [2] } : gaussLegendre(na), n = mol.atoms.length * nr * na;
  const g = { n, nr, na, x: new Float64Array(n), z: new Float64Array(n), w: new Float64Array(n), r: new Float64Array(n),
              atom: new Int16Array(n), wq: new Float64Array(n) };
  let q = 0;
  mol.atoms.forEach((at, ia) => {
    const rad = opt.uniform ? radialUniform(nr, opt.uniform) : radialBecke(nr, at.R);
    for (let i = 0; i < nr; i++) for (let j = 0; j < na; j++) {
      const u = gl.x[j], x = rad.r[i] * Math.sqrt(1 - u * u), z = at.z + rad.r[i] * u;
      g.x[q] = x; g.z[q] = z; g.r[q] = rad.r[i]; g.atom[q] = ia;
      g.wq[q] = rad.w[i] * 2 * PI * gl.w[j];                                   // weight within the grid of this atom
      g.w[q] = g.wq[q] * beckeWeight(mol.atoms, ia, x, z, k); q++;
    }
  });
  return g;
}
// values of the basis functions and of their derivatives with respect to x and z at the points of a grid
function basisOnGrid(mol, g) {
  const n = mol.n, m = g.n, f = [], fx = [], fz = [];
  for (let i = 0; i < n; i++) {
    const a = new Float64Array(m), ax = new Float64Array(m), az = new Float64Array(m), b = mol.fn[i];
    for (let q = 0; q < m; q++) {
      const x = g.x[q], dz = g.z[q] - b.z, d2 = x * x + dz * dz; let v = 0, dv = 0;
      for (const p of b.prim) { const e = p.c * Math.exp(-p.a * d2); v += e; dv -= 2 * p.a * e; }
      a[q] = v; ax[q] = dv * x; az[q] = dv * dz;
    }
    f.push(a); fx.push(ax); fz.push(az);
  }
  return { f, fx, fz };
}
// a few points given by hand (for curves): arrays x and z
function pointsOnLine(xs, zs) {
  const n = xs.length;
  return { n, x: Float64Array.from(xs), z: Float64Array.from(zs), w: new Float64Array(n).fill(1) };
}
// density, its gradient (gx, gz), sigma = |grad rho|^2 and tau = (1/2) sum |grad phi_i|^2 (both spins) at the points
function densityOnGrid(bg, P, C, nocc) {
  const n = P.length, m = bg.f[0].length, rho = new Float64Array(m), gx = new Float64Array(m), gz = new Float64Array(m),
        sig = new Float64Array(m), tau = new Float64Array(m), t = new Float64Array(m);
  for (let i = 0; i < n; i++) {
    t.fill(0);
    for (let j = 0; j < n; j++) { const p = P[i][j], fj = bg.f[j]; if (p !== 0) for (let q = 0; q < m; q++) t[q] += p * fj[q]; }
    const fi = bg.f[i], fxi = bg.fx[i], fzi = bg.fz[i];
    for (let q = 0; q < m; q++) { rho[q] += fi[q] * t[q]; gx[q] += 2 * fxi[q] * t[q]; gz[q] += 2 * fzi[q] * t[q]; }
  }
  for (let q = 0; q < m; q++) sig[q] = gx[q] * gx[q] + gz[q] * gz[q];
  if (C) for (let k = 0; k < nocc; k++) {
    for (let q = 0; q < m; q++) {
      let ox = 0, oz = 0; for (let i = 0; i < n; i++) { ox += C[i][k] * bg.fx[i][q]; oz += C[i][k] * bg.fz[i][q]; }
      tau[q] += ox * ox + oz * oz;                           // two electrons in the orbital, times the factor 1/2
    }
  }
  return { rho, gx, gz, sig, tau };
}

// ------------------------------------------------------------------ density functionals
// Each function takes the density rho and sigma = |grad rho|^2 at one point (closed shell: half of the electrons have
// each spin) and adds to out: e, the energy per volume; vr = de/drho; vs = de/dsigma; each multiplied by the factor c.
const CX = 0.75 * Math.cbrt(3 / PI);                         // Dirac's constant, 0.7386
function xSlater(rho, sig, out, c) {
  const r13 = Math.cbrt(rho);
  out.e -= c * CX * rho * r13; out.vr -= c * 4 / 3 * CX * r13;
}
// exchange of Perdew, Burke and Ernzerhof (1996): e = e_LDA F(s), F = 1 + kappa - kappa / (1 + mu s^2 / kappa)
const KF2 = 4 * Math.pow(3 * PI * PI, 2 / 3);                // s^2 = sigma / (KF2 rho^(8/3))
function xPBE(rho, sig, out, c, par) {
  const kappa = par && par.kappa !== undefined ? par.kappa : 0.804, mu = par && par.mu !== undefined ? par.mu : 0.2195149727645171;
  const r13 = Math.cbrt(rho), ex = -CX * rho * r13, r83 = rho * rho * r13 * r13, s2 = sig / (KF2 * r83);
  const d = 1 + mu * s2 / kappa, F = 1 + kappa - kappa / d, dF = mu / (d * d);
  out.e += c * ex * F; out.vr += c * (4 / 3 * ex / rho * F - 8 / 3 * ex * dF * s2 / rho); out.vs += c * ex * dF / (KF2 * r83);
}
// exchange of Becke (1988): for each spin -beta rho_s^(4/3) x^2 / (1 + 6 beta x asinh x), x = |grad rho_s| / rho_s^(4/3)
const CXS = 1.5 * Math.cbrt(3 / (4 * PI));
function xB88(rho, sig, out, c, par) {
  const beta = par && par.beta !== undefined ? par.beta : 0.0042;
  const r43 = Math.pow(rho / 2, 4 / 3), x2 = Math.pow(2, 2 / 3) * sig / Math.pow(rho, 8 / 3), x = Math.sqrt(x2);
  const as = Math.asinh(x), den = 1 + 6 * beta * x * as, g = x2 / den;
  const dgdx2 = x > 1e-10 ? (1 - x2 * 6 * beta * (as + x / Math.sqrt(1 + x2)) / (2 * x * den)) / den : 1;   // dg/d(x^2)
  out.e -= c * 2 * r43 * (CXS + beta * g);
  out.vr -= c * 2 * r43 / rho * (4 / 3 * (CXS + beta * g) - 8 / 3 * beta * dgdx2 * x2);
  out.vs -= c * 2 * r43 * beta * dgdx2 * Math.pow(2, 2 / 3) / Math.pow(rho, 8 / 3);
}
// correlation energy per electron of the uniform electron gas and its derivative with respect to r_s
// Vosko, Wilk and Nusair (1980), their fit to the Monte Carlo energies of Ceperley and Alder ('VWN5')
function ecVWN(rs) {
  const A = 0.0310907, x0 = -0.10498, b = 3.72744, c = 12.9352, Q = Math.sqrt(4 * c - b * b);
  const x = Math.sqrt(rs), X = x * x + b * x + c, X0 = x0 * x0 + b * x0 + c, at = Math.atan(Q / (2 * x + b)), q2 = Q * Q + (2 * x + b) * (2 * x + b);
  const ec = A * (Math.log(x * x / X) + 2 * b / Q * at - b * x0 / X0 * (Math.log((x - x0) * (x - x0) / X) + 2 * (b + 2 * x0) / Q * at));
  const dx = A * (2 / x - (2 * x + b) / X - 4 * b / q2 - b * x0 / X0 * (2 / (x - x0) - (2 * x + b) / X - 4 * (b + 2 * x0) / q2));
  return { ec, drs: dx / (2 * x) };
}
// Perdew and Wang (1992), with the constant A = (1 - ln 2)/pi^2 to seven digits as it is used within PBE (in Libxc: lda_c_pw_mod)
function ecPW92(rs) {
  const A = 0.0310907, a1 = 0.21370, b1 = 7.5957, b2 = 3.5876, b3 = 1.6382, b4 = 0.49294, x = Math.sqrt(rs);
  const q0 = -2 * A * (1 + a1 * rs), q1 = 2 * A * (b1 * x + b2 * rs + b3 * rs * x + b4 * rs * rs), q1p = A * (b1 / x + 2 * b2 + 3 * b3 * x + 4 * b4 * rs);
  const lg = Math.log(1 + 1 / q1);
  return { ec: q0 * lg, drs: -2 * A * a1 * lg - q0 * q1p / (q1 * (q1 + 1)) };
}
const RS = rho => Math.cbrt(3 / (4 * PI * rho));
function cLDA(ecf) {
  return function (rho, sig, out, c) {
    const rs = RS(rho), u = ecf(rs);
    out.e += c * rho * u.ec; out.vr += c * (u.ec - rs / 3 * u.drs);
  };
}
const cVWN = cLDA(ecVWN), cPW92 = cLDA(ecPW92);
// correlation of Perdew, Burke and Ernzerhof (1996): e = rho (ec_uniform + H), H = gamma ln[1 + (beta/gamma) t^2 (1 + A t^2) / (1 + A t^2 + A^2 t^4)]
const PBE_BETA = 0.06672455060314922, PBE_GAMMA = (1 - Math.log(2)) / (PI * PI);
function cPBE(rho, sig, out, c) {
  const rs = RS(rho), u = ecPW92(rs), bg = PBE_BETA / PBE_GAMMA, kF = Math.cbrt(3 * PI * PI * rho);
  const ex = Math.exp(-u.ec / PBE_GAMMA), A = bg / (ex - 1), t2f = PI / (16 * kF * rho * rho), t2 = sig * t2f;
  const w = A * t2, den = 1 + w + w * w, Y = bg * t2 * (1 + w) / den, H = PBE_GAMMA * Math.log(1 + Y);
  const dHdt2 = PBE_GAMMA / (1 + Y) * bg * (1 + 2 * w) / (den * den), dHdA = -PBE_GAMMA / (1 + Y) * bg * t2 * t2 * w * (2 + w) / (den * den);
  const decdrho = -rs / (3 * rho) * u.drs, dAdrho = A * A * ex / PBE_BETA * decdrho;
  out.e += c * rho * (u.ec + H);
  out.vr += c * (u.ec + H + rho * (decdrho + dHdA * dAdrho - 7 / 3 * dHdt2 * t2 / rho));
  out.vs += c * rho * dHdt2 * t2f;
}
// A method: ax, the fraction of exact (Hartree–Fock) exchange, and the parts of the density functional
function functional(name, par) {
  switch (name) {
    case 'HF':     return { name, label: 'Hartree–Fock', ax: 1, parts: [], gga: false };
    case 'LDA':    return { name, label: 'LDA', ax: 0, parts: [[xSlater, 1], [cVWN, 1]], gga: false };
    case 'LDAx':   return { name, label: 'LDA exchange only', ax: 0, parts: [[xSlater, 1]], gga: false };
    case 'PBE':    return { name, label: 'PBE', ax: 0, parts: [[xPBE, 1], [cPBE, 1]], gga: true };
    case 'PBEx':   return { name, label: 'PBE exchange only', ax: 0, parts: [[xPBE, 1, par]], gga: true };
    case 'B88':    return { name, label: 'B88 exchange only', ax: 0, parts: [[xB88, 1, par]], gga: true };
    case 'PBE0':   return { name, label: 'PBE0', ax: 0.25, parts: [[xPBE, 0.75], [cPBE, 1]], gga: true };
    case 'hybrid': return { name, label: 'PBE hybrid', ax: par.a, parts: par.a < 1 ? [[xPBE, 1 - par.a], [cPBE, 1]] : [[cPBE, 1]], gga: true };
  }
  throw new Error('unknown functional ' + name);
}
// e, de/drho and de/dsigma of a functional at one point
function evalXC(fun, rho, sig) {
  const out = { e: 0, vr: 0, vs: 0 };
  if (rho > 1e-14) for (const [f, c, par] of fun.parts) f(rho, sig, out, c, par);
  return out;
}
// exchange–correlation energy and matrix for a density matrix P:
// Exc = sum_g w_g e_g;  Vxc_ij = sum_g w_g [vr f_i f_j + 2 vs grad(rho).grad(f_i f_j)]
function xcOnGrid(fun, g, bg, P) {
  const n = P.length, m = g.n, d = densityOnGrid(bg, P), e = new Float64Array(m), vr = new Float64Array(m), vs = new Float64Array(m);
  let Exc = 0, nel = 0;
  for (let q = 0; q < m; q++) {
    const o = evalXC(fun, d.rho[q], d.sig[q]); e[q] = o.e; vr[q] = o.vr; vs[q] = o.vs;
    Exc += g.w[q] * o.e; nel += g.w[q] * d.rho[q];
  }
  const Vxc = zeros(n), b = [];
  if (fun.gga) for (let i = 0; i < n; i++) {
    const a = new Float64Array(m); for (let q = 0; q < m; q++) a[q] = d.gx[q] * bg.fx[i][q] + d.gz[q] * bg.fz[i][q];
    b.push(a);
  }
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    let s = 0; const fi = bg.f[i], fj = bg.f[j];
    if (fun.gga) { const bi = b[i], bj = b[j]; for (let q = 0; q < m; q++) s += g.w[q] * (vr[q] * fi[q] * fj[q] + 2 * vs[q] * (bi[q] * fj[q] + fi[q] * bj[q])); }
    else for (let q = 0; q < m; q++) s += g.w[q] * vr[q] * fi[q] * fj[q];
    Vxc[i][j] = Vxc[j][i] = s;
  }
  return { Exc, Vxc, nel, rho: d.rho, sig: d.sig, e, vr, vs };
}

// ------------------------------------------------------------------ the self-consistent field
// For a molecule whose two halves are mirror images of one another: for every basis function the number of its mirror
// image (null if the molecule has no such symmetry). In a stretched molecule the iterations otherwise tend to move the
// electrons to one side and back again.
function mirrorMap(mol) {
  if (mol.atoms.length < 2) return null;
  const zs = mol.atoms.map(a => a.z), mid = (Math.min(...zs) + Math.max(...zs)) / 2, map = [], count = mol.atoms.map(() => 0);
  const shell = mol.fn.map(f => count[f.atom]++);
  for (let i = 0; i < mol.n; i++) {
    const f = mol.fn[i], j = mol.fn.findIndex((h, q) => Math.abs(h.z - (2 * mid - f.z)) < 1e-9 && shell[q] === shell[i] && mol.atoms[h.atom].el === mol.atoms[f.atom].el);
    if (j < 0) return null; map.push(j);
  }
  return map;
}
// A calculation that can be advanced one step at a time. opt: functional (name or object), nr, na (grid), damp
class Calc {
  constructor(mol, opt) {
    opt = opt || {};
    this.mol = mol; this.fun = typeof opt.functional === 'object' ? opt.functional : functional(opt.functional || 'LDA', opt.par);
    this.ints = opt.ints || integrals(mol);
    this.dft = this.fun.parts.length > 0;
    if (this.dft) { this.grid = opt.grid || makeGrid(mol, opt.nr || 60, opt.na || 30, opt.gridOpt); this.bg = basisOnGrid(mol, this.grid); }
    this.damp = opt.damp || 0;
    const n = mol.n; this.P = opt.P || zeros(n); this.it = 0; this.history = []; this.converged = false;
    this.mirror = opt.mirror === false ? null : mirrorMap(mol);
    this.h = zeros(n); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) this.h[i][j] = this.ints.T[i][j] + this.ints.V[i][j];
  }
  // the matrices and the energy that belong to the density matrix P
  build(P) {
    const n = this.mol.n, ints = this.ints, ax = this.fun.ax, J = coulomb(ints, P), K = ax > 0 ? exchange(ints, P) : null;
    const xc = this.dft ? xcOnGrid(this.fun, this.grid, this.bg, P) : { Exc: 0, Vxc: zeros(n), nel: NaN };
    const F = zeros(n);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) F[i][j] = this.h[i][j] + J[i][j] + xc.Vxc[i][j] - (K ? 0.5 * ax * K[i][j] : 0);
    const eT = trace2(P, ints.T), eV = trace2(P, ints.V), eJ = 0.5 * trace2(P, J), eK = K ? -0.25 * ax * trace2(P, K) : 0;
    return { P, J, K, xc, F, eT, eV, eJ, eK, eXC: xc.Exc, vnn: this.mol.vnn, E: eT + eV + eJ + eK + xc.Exc + this.mol.vnn };
  }
  // one cycle: build the matrix from the present density matrix, solve for new orbitals, form the new density matrix
  step() {
    const b = this.build(this.P), s = solve(this.ints, b.F, this.mol.nocc), n = this.mol.n;
    if (this.mirror) {                                       // a molecule with two equal halves: the density is kept the same in both
      const m = this.mirror, Q = zeros(n);
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) Q[i][j] = 0.5 * (s.P[i][j] + s.P[m[i]][m[j]]);
      s.P = Q;
    }
    let dP = 0; for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) dP = Math.max(dP, Math.abs(s.P[i][j] - this.P[i][j]));
    const prev = this.history.length ? this.history[this.history.length - 1].E : NaN;
    this.it++;
    const rec = Object.assign(b, { it: this.it, eps: s.eps, C: s.C, Pnew: s.P, dP, dE: b.E - prev });
    this.history.push(rec);
    if (this.it > 1 && Math.abs(rec.dE) < 1e-10 && dP < 1e-7) this.converged = true;
    else if (this.damp > 0 && this.it > 1) { const a = this.damp, Pn = zeros(n); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) Pn[i][j] = (1 - a) * s.P[i][j] + a * this.P[i][j]; this.P = Pn; }
    else this.P = s.P;
    this.last = rec;
    return rec;
  }
  run(maxit) {
    maxit = maxit || 200;
    while (!this.converged && this.it < maxit) {
      this.step();
      if (this.it === 40 && !this.converged && this.damp === 0) this.damp = 0.5;      // a calculation that oscillates is damped
    }
    return this.last;
  }
}
// a converged calculation in one call
function scf(mol, opt) { const c = new Calc(mol, opt); c.run(); return c; }

// calculations that several figures of a page use are done once
const cache = {};
function cached(key, f) { return key in cache ? cache[key] : (cache[key] = f()); }
function atom(el, fun, basis, nr) {
  basis = basis || '6-31G'; nr = nr || 60;
  return cached([el, fun, basis, nr].join('|'), () => scf(molecule([{ el, z: 0 }], basis), { functional: fun, nr }));
}
const helium = (fun, basis, nr) => atom('He', fun, basis, nr);
function h2(fun, R, basis, nr, na) {
  basis = basis || '6-31G'; nr = nr || 50; na = na || 24;
  return cached(['H2', fun, R, basis, nr, na].join('|'), () => scf(molecule([{ el: 'H', z: -R / 2 }, { el: 'H', z: R / 2 }], basis), { functional: fun, nr, na }));
}
// density and related quantities of an atom at the distances rs from the nucleus
function radialProfile(calc, rs) { return alongLine(calc, rs, rs.map(() => 0)); }

// values at arbitrary points (x, z) for curves: density and derived quantities of a finished calculation
function alongLine(calc, xs, zs) {
  const pts = pointsOnLine(xs, zs), bg = basisOnGrid(calc.mol, pts), last = calc.last;
  return Object.assign({ bg, pts }, densityOnGrid(bg, last.P, last.C, calc.mol.nocc));
}
// Hartree potential of the density matrix P at the point (x, z): sum over pairs of P_ij times the potential of the cloud f_i f_j
function hartreePotential(mol, P, x, z) {
  let v = 0; const fn = mol.fn, n = mol.n;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    const R = fn[i].z - fn[j].z;
    for (const pa of fn[i].prim) for (const pb of fn[j].prim) {
      const p = pa.a + pb.a, c = (pa.a * fn[i].z + pb.a * fn[j].z) / p, K = pa.c * pb.c * Math.exp(-pa.a * pb.a / p * R * R);
      v += P[i][j] * K * 2 * PI / p * boys0(p * (x * x + (z - c) * (z - c)));
    }
  }
  return v;
}

// ------------------------------------------------------------------ the derivative of the energy with respect to a bond length
// For a molecule of two atoms. The bond length R is changed by +d and -d (both atoms move, the centre stays), and the
// parts of the energy are calculated at both lengths with the density matrix of the finished calculation: nothing is
// solved again. Together with the term that keeps the orbitals orthonormal, the differences add up to dE/dR.
//   nn: repulsion between the nuclei;  hf: attraction of the density to the moved nuclei (basis functions not moved);
//   h, J, K, xc: the basis functions (and the grid) move with the nuclei;  S: -sum W dS/dR with the energy-weighted
//   density matrix W = 2 sum_i eps_i c_i c_i
function bondGradient(calc, d) {
  d = d || 2e-4;
  const mol = calc.mol, last = calc.last, P = last.P, n = mol.n, R = mol.atoms[1].z - mol.atoms[0].z, mid = (mol.atoms[0].z + mol.atoms[1].z) / 2;
  const at = L => mol.atoms.map((a, i) => ({ el: a.el, z: mid + (i === 0 ? -L / 2 : L / 2) }));
  const side = L => {
    const m = molecule(at(L), mol.set), c = new Calc(m, { functional: calc.fun, nr: calc.dft ? calc.grid.nr : 0, na: calc.dft ? calc.grid.na : 0 }), b = c.build(P);
    const fixed = molecule(at(R), mol.set); fixed.atoms.forEach((a, i) => { a.z = m.atoms[i].z; });          // nuclei moved, functions not
    return { b, S: c.ints.S, ne: trace2(P, integrals(fixed).V) };
  };
  const p = side(R + d), q = side(R - d), dd = f => (f(p) - f(q)) / (2 * d), W = zeros(n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) for (let k = 0; k < mol.nocc; k++) W[i][j] += 2 * last.eps[k] * last.C[i][k] * last.C[j][k];
  const g = { nn: dd(s => s.b.vnn), hf: dd(s => s.ne), J: dd(s => s.b.eJ), K: dd(s => s.b.eK), xc: dd(s => s.b.eXC), S: -dd(s => trace2(W, s.S)) };
  g.h = dd(s => s.b.eT + s.b.eV) - g.hf;
  g.total = g.nn + g.hf + g.h + g.J + g.K + g.xc + g.S;
  return g;
}

// ------------------------------------------------------------------ exact exchange as an energy per volume
// The exact (Hartree-Fock) exchange energy of a closed-shell density matrix P, written as an integral over space:
// e_x(r) = -(1/4) sum_ns a_n(r) a_s(r) V_ns(r), with a_n = sum_m P_mn f_m(r) and V_ns(r) the potential of the cloud f_n f_s
function exactExchangeDensity(mol, P, xs, zs) {
  const n = mol.n, fn = mol.fn, bg = basisOnGrid(mol, pointsOnLine(xs, zs)), m = xs.length, out = new Float64Array(m), a = new Float64Array(n);
  for (let q = 0; q < m; q++) {
    for (let j = 0; j < n; j++) { let s = 0; for (let i = 0; i < n; i++) s += P[i][j] * bg.f[i][q]; a[j] = s; }
    let e = 0;
    for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
      const R = fn[i].z - fn[j].z; let v = 0;
      for (const pa of fn[i].prim) for (const pb of fn[j].prim) {
        const p = pa.a + pb.a, c = (pa.a * fn[i].z + pb.a * fn[j].z) / p;
        v += pa.c * pb.c * Math.exp(-pa.a * pb.a / p * R * R) * 2 * PI / p * boys0(p * (xs[q] * xs[q] + (zs[q] - c) * (zs[q] - c)));
      }
      e += (i === j ? 1 : 2) * a[i] * a[j] * v;
    }
    out[q] = -0.25 * e;
  }
  return out;
}

window.DFT = window.DFT || {};
Object.assign(window.DFT, { ks: { bondGradient, exactExchangeDensity, Z_OF, BASIS, CX, zeros, matmul, transpose, trace2, jacobi, boys0, erf, evenTempered, molecule, integrals, coulomb, exchange, solve,
  radialBecke, radialUniform, gaussLegendre, beckeStep, beckeWeight, makeGrid, basisOnGrid, pointsOnLine, densityOnGrid,
  xSlater, xPBE, xB88, ecVWN, ecPW92, cVWN, cPW92, cPBE, RS, functional, evalXC, xcOnGrid, mirrorMap, Calc, scf, cached, atom, helium, h2,
  radialProfile, alongLine, hartreePotential } });
})();
