// Bro CFD solver, 3D. Plain JavaScript, no libraries. MIT licence.
//
// Same method as the 2D solver: finite volume, staggered rectilinear mesh, explicit in time, projection for pressure.
// One layer of ghost cells surrounds the domain, so every array has (nx+2)(ny+2)(nz+2) entries:
//   m = (i*(ny+2) + j)*(nz+2) + k        cells i = 1..nx, j = 1..ny, k = 1..nz
//   u[m] is the x velocity on the LOW x face of cell m (between m-sx and m); v and w likewise in y and z.
// The pressure equation is too big to factor in 3D, so it is solved by preconditioned conjugate gradients.
'use strict';
if (typeof importScripts === 'function' && typeof grid1d === 'undefined') importScripts(new URL('solver.js', self.BASE || self.location.href).href, new URL('geometry3.js', self.BASE || self.location.href).href);
else if (typeof require === 'function') { global.grid1d = require('./solver.js').grid1d; global.inside = require('./solver.js').inside; global.Geo3 = require('./geometry3.js'); }

function makeMesh3(c) {
  const e = [0, 1, 2].map(a => grid1d(c.size[a], c.h, c.refine, c.focus[a])), n = e.map(q => q.length - 1), N = (n[0] + 2) * (n[1] + 2) * (n[2] + 2);
  const d = [], x = []; // cell widths and centres, with ghosts mirrored
  for (let a = 0; a < 3; a++) { const w = new Float64Array(n[a] + 2), q = new Float64Array(n[a] + 2); for (let i = 1; i <= n[a]; i++) { w[i] = e[a][i] - e[a][i - 1]; q[i] = (e[a][i] + e[a][i - 1]) / 2; } w[0] = w[1]; w[n[a] + 1] = w[n[a]]; q[0] = -q[1]; q[n[a] + 1] = 2 * e[a][n[a]] - q[n[a]]; d.push(w); x.push(q); }
  const s = [(n[1] + 2) * (n[2] + 2), n[2] + 2, 1], solid = new Uint8Array(N).fill(1), Ts = new Float64Array(N).fill(NaN);
  const ducts = c.shapes.filter(q => q.fluid), inDuct = ducts.length ? new Uint8Array(N) : null;
  for (const q of ducts) Geo3.fill(q, x, n, s, m => { inDuct[m] = 1; });
  for (let i = 1; i <= n[0]; i++) for (let j = 1; j <= n[1]; j++) for (let k = 1; k <= n[2]; k++) { const m = (i * (n[1] + 2) + j) * (n[2] + 2) + k; if (inDuct && !inDuct[m]) { if (ducts[0].T != null) Ts[m] = ducts[0].T; } else solid[m] = 0; }
  for (const q of c.shapes) if (!q.fluid) Geo3.fill(q, x, n, s, m => { solid[m] = 1; Ts[m] = q.T == null ? NaN : q.T; });
  let fluid = 0; for (let m = 0; m < N; m++) fluid += !solid[m];
  return { e, n, N, d, x, s, solid, Ts, fluid };
}
const SIDE3 = ['x0', 'x1', 'y0', 'y1', 'z0', 'z1'];

class Solver3 {
  constructor(c) {
    this.c = c; Object.assign(this, makeMesh3(c)); const { N, n, s, solid } = this;
    this.vel = [0, 1, 2].map(() => new Float64Array(N)); this.star = [0, 1, 2].map(() => new Float64Array(N)); this.old = [0, 1, 2].map(() => new Float64Array(N));
    this.p = new Float64Array(N); this.T = new Float64Array(N).fill(c.T0); this.Tn = new Float64Array(N); this.nut = new Float64Array(N);
    this.t = 0; this.step = 0; this.iter = 0; this.flow = c.eq !== 'heat'; this.nu = c.mu / c.rho; this.al = c.k / (c.rho * c.cp); this.conv = c.eq === 'ns' || c.eq === 'les';
    this.I = [0, 1, 2].map(() => new Int16Array(N)); const L = []; // position of every cell, and the list of fluid cells
    for (let i = 0; i < n[0] + 2; i++) for (let j = 0; j < n[1] + 2; j++) for (let k = 0; k < n[2] + 2; k++) { const m = i * s[0] + j * s[1] + k; this.I[0][m] = i; this.I[1][m] = j; this.I[2][m] = k; if (!solid[m]) L.push(m); }
    this.L = Int32Array.from(L);
    if (this.flow) { this.faces(); this.matrix(); this.start(); }
    if (c.energy) this.heatFaces();
  }
  // Fluid cells touching one side, with the index of the cell outside it.
  *touching(q) { const a = q >> 1, hi = q & 1, { I, n, s, L } = this, at = hi ? n[a] : 1; for (const m of L) if (I[a][m] === at) yield [m, hi ? m + s[a] : m - s[a]]; }

  // Which faces are solved for, and what lies beside them. flag: 0 = fluid face, 1 = wall (value in wall[]), 2 = slips freely.
  faces() {
    const { N, n, s, solid, I, c, L, d, e, x } = this; this.act = []; this.flag = []; this.wall = [];
    for (let a = 0; a < 3; a++) {
      const A = [], F = new Uint8Array(N), W = new Float64Array(N); for (const m of L) if (!solid[m - s[a]]) A.push(m);
      for (let m = s[a]; m < N; m++) if (solid[m] && solid[m - s[a]]) {
        F[m] = 1; for (let b = 0; b < 3; b++) { if (b === a) continue; const q = I[b][m] === 0 ? 2 * b : I[b][m] === n[b] + 1 ? 2 * b + 1 : -1; if (q < 0) continue; const z = c.bc[SIDE3[q]]; if (z.type === 'wall') { if (a === (b === 0 ? 2 : 0)) W[m] = z.U; } else if (z.type !== 'inlet') F[m] = 2; }
      }
      this.act.push(Int32Array.from(A)); this.flag.push(F); this.wall.push(W);
    }
    for (let q = 0; q < 6; q++) { // inlets: the requested mean speed over whatever part of the side is open
      const z = c.bc[SIDE3[q]], a = q >> 1, hi = q & 1; if (z.type !== 'inlet') continue; const [b, g] = [0, 1, 2].filter(r => r !== a), B = [1e9, 0, 1e9, 0], cells = [...this.touching(q)]; let Q = 0, S = 0;
      for (const [m] of cells) { B[0] = Math.min(B[0], e[b][I[b][m] - 1]); B[1] = Math.max(B[1], e[b][I[b][m]]); B[2] = Math.min(B[2], e[g][I[g][m] - 1]); B[3] = Math.max(B[3], e[g][I[g][m]]); }
      const f = m => { if (z.profile !== 'parabolic') return 1; const r = (x[b][I[b][m]] - B[0]) / (B[1] - B[0]), t = (x[g][I[g][m]] - B[2]) / (B[3] - B[2]); return r * (1 - r) * t * (1 - t); };
      for (const [m] of cells) { const A = d[b][I[b][m]] * d[g][I[g][m]]; Q += f(m) * A; S += A; } for (const [m, o] of cells) this.vel[a][hi ? o : m] = (hi ? -1 : 1) * z.U * f(m) * S / Q;
    }
  }

  // div(grad p) = rho/dt div(u*): coefficient of each face, stored on its high side, and the preconditioner.
  matrix() {
    const { N, s, d, I, solid, L, c, vel } = this, K = this.K = [0, 1, 2].map(() => new Float64Array(N)), D = this.D = new Float64Array(N), area = (a, m) => { const [b, g] = [0, 1, 2].filter(r => r !== a); return d[b][I[b][m]] * d[g][I[g][m]]; };
    for (let a = 0; a < 3; a++) for (const m of this.act[a]) { const i = I[a][m], w = K[a][m] = area(a, m) / ((d[a][i] + d[a][i - 1]) / 2); D[m] += w; D[m - s[a]] += w; }
    const out = new Uint8Array(N), flux = new Float64Array(N); this.outs = [];
    for (let q = 0; q < 6; q++) { const a = q >> 1, hi = q & 1, z = c.bc[SIDE3[q]].type; for (const [m, o] of this.touching(q)) { if (z === 'outlet') { D[m] += area(a, m) / (d[a][I[a][m]] / 2); out[m] = 1; this.outs.push([a, hi ? o : m, hi ? m : m + s[a], m, hi ? 1 : -1, d[a][I[a][m]] / 2]); } else flux[m] += (hi ? -1 : 1) * vel[a][hi ? o : m] * area(a, m); } }
    const seen = new Uint8Array(N), off = [s[0], -s[0], s[1], -s[1], 1, -1]; // a region with no outlet: hold p = 0 in one cell
    for (const b of L) { if (seen[b]) continue; const q = [b]; seen[b] = 1; let open = false, f = 0; while (q.length) { const m = q.pop(); if (out[m]) open = true; f += flux[m]; for (const o of off) if (!solid[m + o] && !seen[m + o]) { seen[m + o] = 1; q.push(m + o); } } if (!open) { if (Math.abs(f) > 1e-9) throw Error('Fluid enters a region that has no outlet. Add an outlet, or open the blocked path.'); D[b] = D[b] * 2 || 1; } }
    const P = this.P = new Float64Array(N), [X, Y, Z] = K, [sx, sy] = s; // modified incomplete Cholesky
    for (const m of L) { const a = X[m], b = Y[m], g = Z[m], A = P[m - sx], B = P[m - sy], G = P[m - 1]; let v = D[m] - a * a * A - b * b * B - g * g * G - .97 * (a * (Y[m - sx + sy] + Z[m - sx + 1]) * A + b * (X[m - sy + sx] + Z[m - sy + 1]) * B + g * (X[m - 1 + sx] + Y[m - 1 + sy]) * G); if (v < .25 * D[m]) v = D[m]; P[m] = 1 / v; }
    this.r = new Float64Array(N); this.z = new Float64Array(N); this.q = new Float64Array(N); this.g = new Float64Array(N);
  }
  precondition() { const { L, P, r, z, q } = this, [X, Y, Z] = this.K, [sx, sy] = this.s, n = L.length; for (let l = 0; l < n; l++) { const m = L[l]; q[m] = (r[m] + X[m] * q[m - sx] + Y[m] * q[m - sy] + Z[m] * q[m - 1]) * P[m]; } for (let l = n - 1; l >= 0; l--) { const m = L[l]; z[m] = q[m] + P[m] * (X[m + sx] * z[m + sx] + Y[m + sy] * z[m + sy] + Z[m + 1] * z[m + 1]); } }
  times(x, y) { const { L, D } = this, [X, Y, Z] = this.K, [sx, sy] = this.s; let s = 0; for (let l = 0; l < L.length; l++) { const m = L[l], v = D[m] * x[m] - X[m] * x[m - sx] - X[m + sx] * x[m + sx] - Y[m] * x[m - sy] - Y[m + sy] * x[m + sy] - Z[m] * x[m - 1] - Z[m + 1] * x[m + 1]; y[m] = v; s += v * x[m]; } return s; }
  solvePressure(b) { // conjugate gradients, starting from the last pressure
    const { L, p, r, z, g, c } = this, A = this.Ag = this.Ag || new Float64Array(this.N); this.times(p, A); let bb = 0, rr = 0, rz = 0; for (const m of L) { r[m] = b[m] - A[m]; bb += b[m] * b[m]; rr += r[m] * r[m]; }
    const stop = bb * c.ptol * c.ptol; this.iter = 0; if (rr <= stop) return; this.precondition(); for (const m of L) { g[m] = z[m]; rz += z[m] * r[m]; }
    while (this.iter < 500) { const al = rz / this.times(g, A); rr = 0; for (let l = 0; l < L.length; l++) { const m = L[l]; p[m] += al * g[m]; const v = r[m] -= al * A[m]; rr += v * v; } this.iter++; if (!(rr > stop)) break; this.precondition(); let n = 0; for (let l = 0; l < L.length; l++) { const m = L[l]; n += z[m] * r[m]; } const be = n / rz; rz = n; for (let l = 0; l < L.length; l++) { const m = L[l]; g[m] = z[m] + be * g[m]; } }
  }

  start() {
    const { c, vel, star, act } = this, U = q => c.bc[q].type === 'inlet' ? c.bc[q].U : 0;
    for (let a = 0; a < 3; a++) { const v = U(SIDE3[2 * a]) - U(SIDE3[2 * a + 1]); for (const m of act[a]) vel[a][m] = v + (a === 2 && c.kick ? c.kick * c.Uref * Math.sin(2 * Math.PI * this.x[0][this.I[0][m]] / c.Lref) : 0); star[a].set(vel[a]); }
    this.outletCopy(); this.project(1); if (c.eq !== 'ideal') this.p.fill(0); else for (const m of this.L) { let q = 0; for (let a = 0; a < 3; a++) q += ((vel[a][m] + vel[a][m + this.s[a]]) / 2) ** 2; this.p[m] = .5 * c.rho * (c.Uref ** 2 - q); }
  }
  outletCopy() { for (const [a, f, up, , sg] of this.outs) { const v = this.star[a][up]; this.star[a][f] = v * sg > 0 ? v : 0; } } // leave with the speed just upstream, never come back in
  project(dt) {
    const { L, d, I, s, star, vel, p, c, act } = this, b = this.b = this.b || new Float64Array(this.N), f = c.rho / dt, [dx, dy, dz] = d, [ix, iy, iz] = I, [U, V, W] = star, [sx, sy] = s;
    for (let l = 0; l < L.length; l++) { const m = L[l], X = dx[ix[m]], Y = dy[iy[m]], Z = dz[iz[m]]; b[m] = -f * ((U[m + sx] - U[m]) * Y * Z + (V[m + sy] - V[m]) * X * Z + (W[m + 1] - W[m]) * X * Y); }
    if (this.p1 && this.conv) { const g = this.p1; for (const m of L) { const o = p[m]; p[m] = 2 * o - g[m]; g[m] = o; } } // good first guess: continue the trend of the last two steps
    this.solvePressure(b); if (!this.p1) this.p1 = new Float64Array(this.N);
    for (let a = 0; a < 3; a++) { const v = vel[a], q = star[a], w = d[a], i = I[a], S = s[a]; for (const m of act[a]) v[m] = q[m] - (p[m] - p[m - S]) / (f * (w[i[m]] + w[i[m] - 1]) / 2); }
    for (const [a, g, , m, sg, h] of this.outs) vel[a][g] = star[a][g] + sg * p[m] / (f * h);
  }

  // Turbulence (large-eddy simulation): eddies smaller than a cell act like extra viscosity, (Cs * cell size)^2 * strain rate.
  eddy() {
    const { L, vel, s, d, I, x, nut, c } = this, C = this.cc = this.cc || [0, 1, 2].map(() => new Float64Array(this.N)), cs2 = c.cs * c.cs;
    for (let a = 0; a < 3; a++) { const v = vel[a], q = C[a], S = s[a]; for (const m of L) q[m] = (v[m] + v[m + S]) / 2; }
    for (const m of L) { let S2 = 0; for (let a = 0; a < 3; a++) { const i = I[a][m], g = (vel[a][m + s[a]] - vel[a][m]) / d[a][i]; S2 += 2 * g * g; for (let b = a + 1; b < 3; b++) { const j = I[b][m], h = (C[a][m + s[b]] - C[a][m - s[b]]) / (x[b][j + 1] - x[b][j - 1]) + (C[b][m + s[a]] - C[b][m - s[a]]) / (x[a][i + 1] - x[a][i - 1]); S2 += h * h; } } nut[m] = cs2 * Math.cbrt(d[0][I[0][m]] * d[1][I[1][m]] * d[2][I[2][m]]) ** 2 * Math.sqrt(S2); }
  }

  // Convection and diffusion of velocity a on the faces in list, from the velocities V.
  // out = wc * convection + wd * diffusion
  rhs(a, list, V, out, wc, wd) {
    const { flag, wall, s, d, I, nut, c, nu } = this, les = c.eq === 'les', g = c.blend, G = (1 - g) / 2, A = V[a], S = s[a], da = d[a], Ia = I[a], F = flag[a], Wa = wall[a], b1 = (a + 1) % 3, b2 = (a + 2) % 3, n = list.length; if (!this.conv) wc = 0;
    for (let l = 0; l < n; l++) { // the two faces in front and behind
      const m = list[l], i = Ia[m], D1 = da[i], D0 = da[i - 1], w = (D1 + D0) / 2, q = A[m], e = A[m + S], o = A[m - S], ve = (q + e) / 2, vl = (q + o) / 2;
      out[m] = -wc * (ve * ((1 - g) * ve + g * (ve > 0 ? q : e)) - vl * ((1 - g) * vl + g * (vl > 0 ? o : q))) / w + wd * ((nu + nut[m]) * (e - q) / D1 - (nu + nut[m - S]) * (q - o) / D0) / w;
    }
    for (let t = 0; t < 2; t++) { // the four faces at the sides
      const b = t ? b2 : b1, B = V[b], R = s[b], db = d[b], Ib = I[b];
      for (let l = 0; l < n; l++) {
        const m = list[l], i = Ia[m], D1 = da[i], D0 = da[i - 1], w2 = D1 + D0, j = Ib[m], h = db[j], q = A[m]; let sum = 0, k = F[m + R], v = (B[m + R - S] * D0 + B[m + R] * D1) / w2;
        if (k === 0) { const o = A[m + R]; sum += wd * (les ? nu + (nut[m] + nut[m - S] + nut[m + R] + nut[m + R - S]) / 4 : nu) * (o - q) / ((h + db[j + 1]) / 2) - wc * v * (G * (q + o) + g * (v > 0 ? q : o)); } else if (k === 1) { const o = Wa[m + R]; sum += wd * nu * (o - q) / (h / 2) - wc * v * o; } else sum -= wc * v * q;
        k = F[m - R]; v = (B[m - S] * D0 + B[m] * D1) / w2;
        if (k === 0) { const o = A[m - R]; sum += wd * (les ? nu + (nut[m] + nut[m - S] + nut[m - R] + nut[m - R - S]) / 4 : nu) * (o - q) / ((h + db[j - 1]) / 2) + wc * v * (G * (q + o) + g * (v > 0 ? o : q)); } else if (k === 1) { const o = Wa[m - R]; sum += wd * nu * (o - q) / (h / 2) + wc * v * o; } else sum += wc * v * q;
        out[m] += sum / h;
      }
    }
  }

  timeStep() {
    const { L, vel, s, d, I, c, nut, nu, al } = this, vis = this.flow && c.eq !== 'ideal', [u, v, w] = vel, [sx, sy] = s; let r = 0;
    for (let l = 0; l < L.length; l++) {
      const m = L[l], X = d[0][I[0][m]], Y = d[1][I[1][m]], Z = d[2][I[2][m]], a = Math.max(Math.abs(u[m]), Math.abs(u[m + sx])), b = Math.max(Math.abs(v[m]), Math.abs(v[m + sy])), g = Math.max(Math.abs(w[m]), Math.abs(w[m + 1]));
      const g2 = 1 / (X * X) + 1 / (Y * Y) + 1 / (Z * Z), cf = this.conv || c.energy ? a / X + b / Y + g / Z : 0; // limits: 1.5 for convection, 2.5 for diffusion
      r = Math.max(r, cf / 1.5 + 1.6 * Math.max(vis ? nu + nut[m] : 0, c.energy ? al + nut[m] / .9 : 0) * g2);
    }
    return c.cfl / r;
  }

  advance() {
    const { c, vel, star, old, act, T, s, L } = this; let ru = 0, rt = 0; if (c.eq === 'les') this.eddy(); const dt = this.dt = c.eq === 'ideal' && !c.energy ? 1 : this.timeStep();
    if (this.conv || c.eq === 'stokes') {
      // Three-stage Runge-Kutta: two trial steps of dt/3 and dt/2 with the last pressure, then the full step without pressure.
      const R = this.R = this.R || [0, 1, 2].map(() => new Float64Array(this.N)), { p, d, I } = this; for (let a = 0; a < 3; a++) { star[a].set(vel[a]); old[a].set(vel[a]); }
      for (const f of [1 / 3, 1 / 2, 1]) {
        for (let a = 0; a < 3; a++) this.rhs(a, act[a], star, R[a], 1, 1);
        if (c.buoy) for (const m of act[2]) R[2][m] += c.g * c.beta * ((T[m] + T[m - 1]) / 2 - c.Tref);
        for (let a = 0; a < 3; a++) { const A = act[a], n = A.length, X = star[a], Y = R[a], O = old[a], h = dt * f; if (f < 1) { const P = s[a], w = d[a], i = I[a], r = 2 / c.rho; for (let l = 0; l < n; l++) { const m = A[l]; X[m] = O[m] + h * (Y[m] - r * (p[m] - p[m - P]) / (w[i[m]] + w[i[m] - 1])); } } else for (let l = 0; l < n; l++) X[A[l]] = O[A[l]] + h * Y[A[l]]; }
        if (f < 1) this.outletCopy();
      }
      this.outletCopy(); this.project(dt); for (let a = 0; a < 3; a++) { const v = vel[a], o = old[a], A = act[a]; for (let l = 0; l < A.length; l++) { const x = Math.abs(v[A[l]] - o[A[l]]); if (!(x <= ru)) ru = x; } }
    }
    if (c.energy) rt = this.energy(dt); this.t += dt; this.step++; return this.res = Math.max(ru / c.Uref, rt / c.dT) * c.tref / dt;
  }

  // Conductance of every face (1/distance). Zero: no heat crosses it.
  heatFaces() {
    const { N, s, solid, Ts, d, I, c, T, L } = this, G = this.G = [0, 1, 2].map(() => new Float64Array(N)); this.copyT = []; this.edge = new Uint8Array(N);
    for (let m = 0; m < N; m++) if (solid[m] && !isNaN(Ts[m])) T[m] = Ts[m];
    for (let a = 0; a < 3; a++) for (const m of L) { const i = I[a][m], o = m - s[a], h = m + s[a]; G[a][m] = solid[o] ? isNaN(Ts[o]) ? 0 : 2 / d[a][i] : 2 / (d[a][i] + d[a][i - 1]); if (solid[h]) G[a][h] = isNaN(Ts[h]) ? 0 : 2 / d[a][i]; }
    for (let q = 0; q < 6; q++) { const a = q >> 1, hi = q & 1, z = c.bc[SIDE3[q]]; for (const [m, o] of this.touching(q)) { const f = hi ? o : m; this.edge[f] |= hi ? 8 << a : 1 << a; if (z.T == null) { G[a][f] = 0; this.copyT.push([o, m]); } else { G[a][f] = 2 / d[a][I[a][m]]; T[o] = z.T; } } }
  }
  energy(dt) { // same three stages as the velocity
    const { L, T } = this, n = L.length, T0 = this.T0 = this.T0 || new Float64Array(this.N), Q = this.Tn; T0.set(T); let mx = 0;
    for (const f of [1 / 3, 1 / 2, 1]) { this.heatRate(T, Q); for (let l = 0; l < n; l++) { const m = L[l]; T[m] = T0[m] + dt * f * Q[m]; } }
    for (let l = 0; l < n; l++) { const r = Math.abs(T[L[l]] - T0[L[l]]); if (!(r <= mx)) mx = r; } return mx;
  }
  heatRate(T, Q) {
    const { L, vel, s, d, I, G, solid, c, al, nut, edge, n } = this;
    // Value carried through a face, between the upwind cell U and the next cell D. F is one further upwind.
    // Second order where the profile is smooth, plain upwind at peaks, so no new highs or lows appear (van Leer).
    const carry = (U, D, f) => { const F = T[f]; return !solid[f] && (U - F) * (D - U) > 0 ? U + (U - F) * (D - U) / (D - F) : U; }; for (const [o, m] of this.copyT) T[o] = T[m]; let body = 0; const q = [0, 0, 0, 0, 0, 0]; Q.fill(0);
    for (let a = 0; a < 3; a++) { const S = s[a], v = vel[a], D = d[a], Ga = G[a], Ia = I[a], e0 = 1 << a, e1 = 8 << a, d2 = d[(a + 1) % 3], d3 = d[(a + 2) % 3], I2 = I[(a + 1) % 3], I3 = I[(a + 2) % 3];
      for (let l = 0; l < L.length; l++) { const m = L[l], h = m + S, t = T[m], i = Ia[m], w = D[i], lo = T[m - S], hi = T[h], vl = v[m], vh = v[h], s0 = solid[m - S], s1 = solid[h];
        const fl = vl * (edge[m] & e0 ? lo : s0 ? t : vl > 0 ? carry(lo, t, m - 2 * S) : carry(t, lo, h)), fh = vh * (edge[h] & e1 ? hi : s1 ? t : vh > 0 ? carry(t, hi, m - S) : carry(hi, t, h + S)), hl = (al + (s0 ? 0 : (nut[m] + nut[m - S]) / 1.8)) * Ga[m] * (lo - t), hh = (al + (s1 ? 0 : (nut[m] + nut[h]) / 1.8)) * Ga[h] * (hi - t);
        Q[m] += (fl - fh + hl + hh) / w; if (s0 || s1) { const A = d2[I2[m]] * d3[I3[m]]; if (s0) i === 1 ? q[2 * a] += hl * A : body += hl * A; if (s1) i === n[a] ? q[2 * a + 1] += hh * A : body += hh * A; } } }
    const rc = c.rho * c.cp; this.heat = { body: body * rc, side: q.map(x => x * rc) };
  }

  // Force on the solid cells inside the domain, in newtons: pressure, then viscous shear.
  forces() {
    const { L, s, d, I, solid, p, vel, flag, act, n, c } = this, P = [0, 0, 0], V = [0, 0, 0], mu = c.eq === 'ideal' ? 0 : c.mu; if (!this.flow) return { P, V };
    for (let a = 0; a < 3; a++) { const S = s[a], b = (a + 1) % 3, g = (a + 2) % 3;
      for (const m of L) { const i = I[a][m], A = d[b][I[b][m]] * d[g][I[g][m]]; if (i < n[a] && solid[m + S]) P[a] += p[m] * A; if (i > 1 && solid[m - S]) P[a] -= p[m] * A; }
      if (mu) for (const m of act[a]) { const i = I[a][m], w = (d[a][i] + d[a][i - 1]) / 2; for (const [r, o] of [[b, g], [g, b]]) { const j = I[r][m], h = d[r][j], k = (j < n[r] && flag[a][m + s[r]] === 1) + (j > 1 && flag[a][m - s[r]] === 1); if (k) V[a] += k * mu * vel[a][m] / (h / 2) * w * d[o][I[o][m]]; } } }
    return { P, V };
  }
  divergence() { const { L, vel, s, d, I } = this; let x = 0; for (const m of L) { let q = 0; for (let a = 0; a < 3; a++) q += (vel[a][m + s[a]] - vel[a][m]) / d[a][I[a][m]]; x = Math.max(x, Math.abs(q)); } return x; }
  record() { const { P, V } = this.forces(), q = .5 * this.c.rho * this.c.Uref ** 2 * this.c.Aref || 1; return { n: this.step, t: this.t, res: this.res, cd: (P[0] + V[0]) / q, cy: (P[1] + V[1]) / q, cl: (P[2] + V[2]) / q }; }
  inspect(m) { const { c, solid, s, I, d, p, T, vel } = this, out = []; if (!this.flow || c.eq === 'ideal') return out; for (let a = 0; a < 3; a++) { const f = solid[m - s[a]] ? m + s[a] : m; if (solid[f] || solid[f - s[a]]) continue; const i = I[a][f], o = {}; this.rhs(a, [f], vel, o, 1, 0); const conv = o[f]; this.rhs(a, [f], vel, o, 0, 1); out.push({ a, conv, visc: o[f], pres: -(p[f] - p[f - s[a]]) / (c.rho * (d[a][i] + d[a][i - 1]) / 2), buoy: a === 2 && c.buoy ? c.g * c.beta * ((T[f] + T[f - 1]) / 2 - c.Tref) : 0 }); } return out; }
}

if (typeof WorkerGlobalScope !== 'undefined' && self instanceof WorkerGlobalScope) {
  let S = null, on = false, fresh = [], speed = 0;
  const send = state => { const f = a => Float32Array.from(a), o = { state, u: f(S.vel[0]), v: f(S.vel[1]), w: f(S.vel[2]), p: f(S.p), T: S.c.energy ? f(S.T) : null, t: S.t, step: S.step, dt: S.dt, res: S.res, iter: S.iter, div: S.flow ? S.divergence() : 0, heat: S.heat, force: S.forces(), hist: fresh, speed }; fresh = []; postMessage(o, [o.u.buffer, o.v.buffer, o.w.buffer, o.p.buffer, ...(o.T ? [o.T.buffer] : [])]); };
  const one = () => { S.advance(); if (S.step < 100 || S.step % 4 === 0) fresh.push(S.record()); if (!isFinite(S.res) || S.res > 1e12) return 'diverged'; if (S.c.eq === 'ideal' && !S.c.energy) return 'done'; if (S.c.mode === 'steady' ? S.step > 5 && S.res < S.c.tol : S.t >= S.c.tEnd) return 'done'; return S.step >= S.c.maxSteps ? 'limit' : ''; };
  const burst = () => { if (!on) return; const t0 = performance.now(); let s = '', k = 0; while (!s && performance.now() - t0 < 500) { s = one(); k++; } speed = k / (performance.now() - t0) * 1000; if (s) { on = false; send(s); } else { send('running'); setTimeout(burst, 0); } };
  onmessage = e => { const m = e.data; try {
    if (m.do === 'init') { on = false; fresh = []; for (const k in m.models) Geo3.TRI[k] = m.models[k]; S = new Solver3(m.c); send('ready'); } if (m.do === 'run' && S && !on) { on = true; Object.assign(S.c, m.limits); burst(); } if (m.do === 'pause' && on) { on = false; send('paused'); }
    if (m.do === 'step' && S && !on) { const s = one(); send(s === 'diverged' ? s : 'paused'); } if (m.do === 'inspect' && S) postMessage({ inspect: S.inspect(m.m), m: m.m });
  } catch (x) { on = false; postMessage({ state: 'error', msg: x.message }); } };
}
if (typeof module !== 'undefined') module.exports = { Solver3, makeMesh3 };
