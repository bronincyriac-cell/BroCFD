// Bro CFD solver. Plain JavaScript, no libraries. MIT licence.
//
// Method: finite volume on a staggered rectilinear mesh, explicit in time, projection for pressure.
//   u lives on vertical cell faces   u[i*ny + j]      i = 0..nx,   j = 0..ny-1
//   v lives on horizontal faces      v[i*(ny+1) + j]  i = 0..nx-1, j = 0..ny
//   p, T live at cell centres        p[i*ny + j]
// The downloaded Python file does exactly the same steps in the same order.
'use strict';

// ---------- mesh ----------
// Cell size is h away from the focus intervals and h/refine inside them, growing by 15% of the distance.
function grid1d(L, h, refine, focus) {
  const M = 2000, cum = new Float64Array(M + 1);
  const size = x => {
    let d = Infinity;
    for (const [a, b] of focus) d = Math.min(d, Math.max(a - x, x - b, 0));
    return Math.min(h, h / refine + 0.15 * d);
  };
  for (let m = 1; m <= M; m++) cum[m] = cum[m - 1] + (L / M) / size((m - 0.5) * L / M);
  const n = Math.max(4, Math.round(cum[M])), e = new Float64Array(n + 1);
  for (let k = 1, m = 0; k < n; k++) {
    const c = cum[M] * k / n;
    while (cum[m + 1] < c) m++;
    e[k] = (m + (c - cum[m]) / (cum[m + 1] - cum[m])) * L / M;
  }
  e[n] = L;
  return e;
}

// Even-odd rule: a point is inside if a ray to the right crosses the outline an odd number of times.
function inside(loops, x, y) {
  let c = false;
  for (const q of loops) for (let i = 0, k = q.length - 1; i < q.length; k = i++) {
    const [xi, yi] = q[i], [xk, yk] = q[k];
    if ((yi > y) !== (yk > y) && x < (xk - xi) * (y - yi) / (yk - yi) + xi) c = !c;
  }
  return c;
}

// Build mesh and mark solid cells. shapes: [{loops, fluid, T}]
function makeMesh(c) {
  const xe = grid1d(c.W, c.h, c.refine, c.focusX), ye = grid1d(c.H, c.h, c.refine, c.focusY);
  const nx = xe.length - 1, ny = ye.length - 1, N = nx * ny;
  const dx = new Float64Array(nx), dy = new Float64Array(ny), xc = new Float64Array(nx), yc = new Float64Array(ny);
  for (let i = 0; i < nx; i++) { dx[i] = xe[i + 1] - xe[i]; xc[i] = (xe[i] + xe[i + 1]) / 2; }
  for (let j = 0; j < ny; j++) { dy[j] = ye[j + 1] - ye[j]; yc[j] = (ye[j] + ye[j + 1]) / 2; }
  const solid = new Uint8Array(N), Ts = new Float64Array(N).fill(NaN); // Ts: wall temperature, NaN = insulated
  const ducts = c.shapes.filter(s => s.fluid);
  for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
    const k = i * ny + j;
    if (ducts.length && !ducts.some(s => inside(s.loops, xc[i], yc[j]))) { solid[k] = 1; if (ducts[0].T != null) Ts[k] = ducts[0].T; }
    for (const s of c.shapes) if (!s.fluid && inside(s.loops, xc[i], yc[j])) { solid[k] = 1; Ts[k] = s.T == null ? NaN : s.T; }
  }
  return { xe, ye, xc, yc, dx, dy, nx, ny, solid, Ts };
}

// ---------- direct solver for the pressure equation ----------
// The matrix never changes during a run, so factor it once (banded Cholesky) and reuse it every step.
class Banded {
  constructor(n, b) { this.n = n; this.b = b; this.w = b + 1; this.a = new Float64Array(n * (b + 1)); }
  add(r, c, v) { if (c <= r) this.a[r * this.w + c - r + this.b] += v; }
  factor() {
    const { n, b, w, a } = this;
    for (let i = 0; i < n; i++) {
      const ri = i * w + b - i, lo = Math.max(0, i - b);
      for (let j = lo; j <= i; j++) {
        const rj = j * w + b - j; let s = a[ri + j];
        for (let k = Math.max(lo, j - b); k < j; k++) s -= a[ri + k] * a[rj + k];
        if (j < i) a[ri + j] = s / a[rj + j];
        else { if (!(s > 0)) throw Error('matrix'); a[ri + i] = Math.sqrt(s); }
      }
    }
  }
  solve(x) {
    const { n, b, w, a } = this;
    for (let i = 0; i < n; i++) { const r = i * w + b - i; let s = x[i]; for (let k = Math.max(0, i - b); k < i; k++) s -= a[r + k] * x[k]; x[i] = s / a[r + i]; }
    for (let i = n - 1; i >= 0; i--) { const r = i * w + b - i, v = x[i] /= a[r + i]; for (let k = Math.max(0, i - b); k < i; k++) x[k] -= a[r + k] * v; }
  }
}

class Solver {
  constructor(c) {
    this.c = c; Object.assign(this, makeMesh(c));
    const { nx, ny } = this;
    this.u = new Float64Array((nx + 1) * ny); this.v = new Float64Array(nx * (ny + 1));
    this.p = new Float64Array(nx * ny); this.T = new Float64Array(nx * ny).fill(c.T0);
    this.us = new Float64Array(this.u.length); this.vs = new Float64Array(this.v.length); this.Tn = new Float64Array(nx * ny);
    this.t = 0; this.step = 0; this.hist = [];
    this.flow = c.eq !== 'heat'; this.conv = c.eq === 'ns' ? 1 : 0; this.nu = c.mu / c.rho; this.al = c.k / (c.rho * c.cp);
    if (this.flow) { this.boundary(); this.pressureMatrix(); this.start(); }
  }

  // Values on the four sides that stay fixed for the whole run.
  boundary() {
    const { nx, ny, c, solid, xe, ye, xc, yc, u, v } = this;
    const side = (b, n, cell, e, mid, set) => {
      if (b.type !== 'inlet') return;
      let lo = -1, hi = 0; for (let k = 0; k < n; k++) if (!solid[cell(k)]) { if (lo < 0) lo = e[k]; hi = e[k + 1]; }
      for (let k = 0; k < n; k++) if (!solid[cell(k)]) { const s = (mid[k] - lo) / (hi - lo); set(k, b.U * (b.profile === 'parabolic' ? 6 * s * (1 - s) : 1)); }
    };
    side(c.bc.L, ny, j => j, ye, yc, (j, q) => { u[j] = q; });
    side(c.bc.R, ny, j => (nx - 1) * ny + j, ye, yc, (j, q) => { u[nx * ny + j] = -q; });
    side(c.bc.B, nx, i => i * ny, xe, xc, (i, q) => { v[i * (ny + 1)] = q; });
    side(c.bc.T, nx, i => i * ny + ny - 1, xe, xc, (i, q) => { v[i * (ny + 1) + ny] = -q; });
  }

  pressureMatrix() {
    const { nx, ny, c, solid, dx, dy } = this, N = nx * ny;
    this.wide = nx >= ny; // number the cells along the short side to keep the band narrow
    this.id = this.wide ? (i, j) => i * ny + j : (i, j) => j * nx + i;
    const A = this.A = new Banded(N, Math.min(nx, ny)), id = this.id, out = new Uint8Array(N);
    const link = (i, j, I, J, w) => { const a = id(i, j), b = id(I, J); A.add(a, a, w); A.add(b, b, w); A.add(Math.max(a, b), Math.min(a, b), -w); };
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
      const k = i * ny + j; if (solid[k]) { A.add(id(i, j), id(i, j), 1); continue; }
      if (i + 1 < nx && !solid[k + ny]) link(i, j, i + 1, j, dy[j] / ((dx[i] + dx[i + 1]) / 2));
      if (j + 1 < ny && !solid[k + 1]) link(i, j, i, j + 1, dx[i] / ((dy[j] + dy[j + 1]) / 2));
      const o = (s, w) => { if (c.bc[s].type === 'outlet') { A.add(id(i, j), id(i, j), w); out[k] = 1; } };
      if (i === 0) o('L', dy[j] / (dx[i] / 2)); if (i === nx - 1) o('R', dy[j] / (dx[i] / 2));
      if (j === 0) o('B', dx[i] / (dy[j] / 2)); if (j === ny - 1) o('T', dx[i] / (dy[j] / 2));
    }
    // A region with no outlet only fixes pressure differences, so hold p = 0 in one of its cells.
    const seen = new Uint8Array(N);
    for (let s = 0; s < N; s++) {
      if (solid[s] || seen[s]) continue;
      const q = [s]; seen[s] = 1; let open = false, flow = 0;
      while (q.length) {
        const k = q.pop(), i = (k / ny) | 0, j = k % ny; if (out[k]) open = true;
        if (i === 0) flow += this.u[j] * dy[j]; if (i === nx - 1) flow -= this.u[nx * ny + j] * dy[j];
        if (j === 0) flow += this.v[i * (ny + 1)] * dx[i]; if (j === ny - 1) flow -= this.v[i * (ny + 1) + ny] * dx[i];
        for (const [ok, m] of [[i > 0, k - ny], [i < nx - 1, k + ny], [j > 0, k - 1], [j < ny - 1, k + 1]]) if (ok && !solid[m] && !seen[m]) { seen[m] = 1; q.push(m); }
      }
      if (!open) { if (Math.abs(flow) > 1e-9) throw Error('Fluid enters a region that has no outlet. Add an outlet, or open the blocked path.'); const a = id((s / ny) | 0, s % ny); A.add(a, a, 1); }
    }
    A.factor(); this.b = new Float64Array(N);
  }

  // First guess: main stream everywhere, made divergence free by one projection.
  start() {
    const { nx, ny, c, u, v, xc, us, vs } = this, b = c.bc;
    const U0 = (b.L.type === 'inlet' ? b.L.U : 0) - (b.R.type === 'inlet' ? b.R.U : 0), V0 = (b.B.type === 'inlet' ? b.B.U : 0) - (b.T.type === 'inlet' ? b.T.U : 0);
    for (let i = 1; i < nx; i++) for (let j = 0; j < ny; j++) if (this.openU(i, j)) u[i * ny + j] = U0;
    for (let i = 0; i < nx; i++) for (let j = 1; j < ny; j++) if (this.openV(i, j)) v[i * (ny + 1) + j] = V0 + c.kick * c.Uref * Math.sin(2 * Math.PI * xc[i] / c.Lref);
    us.set(u); vs.set(v); this.outletCopy(); this.project(1); this.p.fill(0);
    if (c.eq === 'ideal') this.bernoulli();
  }
  openU(i, j) { const k = i * this.ny + j; return !this.solid[k] && !this.solid[k - this.ny]; }
  openV(i, j) { const k = i * this.ny + j; return !this.solid[k] && !this.solid[k - 1]; }

  // One momentum cell. Written once and used for both u and v by swapping the strides.
  // a = direction of the velocity, b = the other direction. Returns convection and diffusion in this.tc, this.td.
  term(f, a, b) {
    const { A, sa, sb, C, ca, cb, ka, kb, nb, da, db, lo, hi } = f, { solid, nu, conv } = this, g = this.c.blend;
    const m = a * sa + b * sb, q = A[m], w = (da[a - 1] + da[a]) / 2;
    const face = (vel, l, r) => vel * ((1 - g) * (l + r) / 2 + g * (vel > 0 ? l : r)); // g = share of upwind
    const e = A[m + sa], l = A[m - sa], ve = (q + e) / 2, vl = (q + l) / 2;
    let cv = (face(ve, q, e) - face(vl, l, q)) / w, df = ((e - q) / da[a] - (q - l) / da[a - 1]) / w;
    for (const s of [1, -1]) {
      const edge = s > 0 ? b + 1 : b, n = b + s, vel = (C[(a - 1) * ca + edge * cb] * da[a - 1] + C[a * ca + edge * cb] * da[a]) / (2 * w);
      let val, dist = db[b] / 2, at;
      if (n < 0 || n === nb) { const gh = s > 0 ? hi : lo; val = gh === null ? q : gh; at = vel * val; } // side of the domain
      else {
        val = A[m + s * sb];
        if (!(solid[(a - 1) * ka + n * kb] && solid[a * ka + n * kb])) dist = (db[b] + db[n]) / 2; // else: solid wall half a cell away
        at = s > 0 ? face(vel, q, val) : face(vel, val, q);
      }
      cv += s * at / db[b]; df += (val - q) / (dist * db[b]);
    }
    this.tc = -conv * cv; this.td = nu * df;
  }
  frames() {
    const { nx, ny, u, v, dx, dy, c } = this, gh = s => { const b = c.bc[s]; return b.type === 'wall' ? b.U : b.type === 'inlet' ? 0 : null; };
    return [{ A: u, sa: ny, sb: 1, C: v, ca: ny + 1, cb: 1, ka: ny, kb: 1, nb: ny, da: dx, db: dy, lo: gh('B'), hi: gh('T') },
      { A: v, sa: 1, sb: ny + 1, C: u, ca: 1, cb: ny, ka: 1, kb: ny, nb: nx, da: dy, db: dx, lo: gh('L'), hi: gh('R') }];
  }

  // Largest stable time step, from the local speed, cell size and viscosity.
  timeStep() {
    const { nx, ny, u, v, dx, dy, solid, c } = this, visc = this.flow && c.eq !== 'ideal', vis = Math.max(visc ? this.nu : 0, c.energy ? this.al : 0), low = Math.min(visc ? this.nu : Infinity, c.energy ? this.al : Infinity);
    let r = 0;
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
      const k = i * ny + j; if (solid[k]) continue;
      const a = Math.max(Math.abs(u[k]), Math.abs(u[k + ny])), b = Math.max(Math.abs(v[i * (ny + 1) + j]), Math.abs(v[i * (ny + 1) + j + 1]));
      const cf = this.conv || c.energy ? a / dx[i] + b / dy[j] : 0, q = a * a + b * b;
      const g = cf ? q / (2 * low + c.blend * Math.sqrt(q) * Math.min(dx[i], dy[j])) : 0; // limit for central differencing
      r = Math.max(r, cf + 2 * vis * (1 / (dx[i] * dx[i]) + 1 / (dy[j] * dy[j])), g);
    }
    return c.cfl / r;
  }

  outletCopy() { // outflow: leave with the velocity of the face just upstream
    const { nx, ny, us, vs, solid, c } = this, o = s => c.bc[s].type === 'outlet';
    for (let j = 0; j < ny; j++) { if (o('L') && !solid[j]) us[j] = us[ny + j]; if (o('R') && !solid[(nx - 1) * ny + j]) us[nx * ny + j] = us[(nx - 1) * ny + j]; }
    for (let i = 0; i < nx; i++) { const r = i * (ny + 1); if (o('B') && !solid[i * ny]) vs[r] = vs[r + 1]; if (o('T') && !solid[i * ny + ny - 1]) vs[r + ny] = vs[r + ny - 1]; }
  }

  // Pressure step: find p so that u = u* - dt/rho grad p has zero divergence in every cell.
  project(dt) {
    const { nx, ny, dx, dy, us, vs, u, v, p, solid, b, id, A, c } = this, f = c.rho / dt;
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
      const k = i * ny + j, r = i * (ny + 1) + j;
      b[id(i, j)] = solid[k] ? 0 : -f * ((us[k + ny] - us[k]) * dy[j] + (vs[r + 1] - vs[r]) * dx[i]);
    }
    A.solve(b);
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) p[i * ny + j] = b[id(i, j)];
    for (let i = 1; i < nx; i++) for (let j = 0; j < ny; j++) if (this.openU(i, j)) { const k = i * ny + j; u[k] = us[k] - (p[k] - p[k - ny]) / (f * (dx[i] + dx[i - 1]) / 2); }
    for (let i = 0; i < nx; i++) for (let j = 1; j < ny; j++) if (this.openV(i, j)) { const k = i * ny + j, r = i * (ny + 1) + j; v[r] = vs[r] - (p[k] - p[k - 1]) / (f * (dy[j] + dy[j - 1]) / 2); }
    const o = s => c.bc[s].type === 'outlet';
    for (let j = 0; j < ny; j++) { const e = (nx - 1) * ny + j; if (o('L') && !solid[j]) u[j] = us[j] - p[j] / (f * dx[0] / 2); if (o('R') && !solid[e]) u[e + ny] = us[e + ny] + p[e] / (f * dx[nx - 1] / 2); }
    for (let i = 0; i < nx; i++) { const r = i * (ny + 1), k = i * ny; if (o('B') && !solid[k]) v[r] = vs[r] - p[k] / (f * dy[0] / 2); if (o('T') && !solid[k + ny - 1]) v[r + ny] = vs[r + ny] + p[k + ny - 1] / (f * dy[ny - 1] / 2); }
  }
  bernoulli() { const { nx, ny, u, v, p, solid, c } = this; for (let k = 0; k < nx * ny; k++) { const i = (k / ny) | 0, r = k + i; const a = (u[k] + u[k + ny]) / 2, b = (v[r] + v[r + 1]) / 2; p[k] = solid[k] ? 0 : 0.5 * c.rho * (c.Uref * c.Uref - a * a - b * b); } }

  // Advance everything by one time step. Returns the residual (how fast the solution is still changing).
  advance() {
    const { nx, ny, c, u, v, us, vs, T, solid } = this, dt = this.dt = c.eq === 'ideal' && !c.energy ? 1 : this.timeStep();
    let ru = 0, rt = 0;
    if (this.conv || c.eq === 'stokes') {
      const [fu, fv] = this.frames(); us.set(u); vs.set(v);
      for (let i = 1; i < nx; i++) for (let j = 0; j < ny; j++) if (this.openU(i, j)) { this.term(fu, i, j); us[i * ny + j] = u[i * ny + j] + dt * (this.tc + this.td); }
      for (let i = 0; i < nx; i++) for (let j = 1; j < ny; j++) if (this.openV(i, j)) {
        this.term(fv, j, i); const r = i * (ny + 1) + j, k = i * ny + j;
        vs[r] = v[r] + dt * (this.tc + this.td + (c.buoy ? c.g * c.beta * ((T[k] + T[k - 1]) / 2 - c.Tref) : 0));
      }
      const u0 = this.u0 = this.u0 || new Float64Array(u.length), v0 = this.v0 = this.v0 || new Float64Array(v.length); u0.set(u); v0.set(v);
      this.outletCopy(); this.project(dt);
      for (let k = 0; k < u.length; k++) ru = Math.max(ru, Math.abs(u[k] - u0[k]));
      for (let k = 0; k < v.length; k++) ru = Math.max(ru, Math.abs(v[k] - v0[k]));
    }
    if (c.energy) rt = this.energy(dt);
    this.t += dt; this.step++;
    return this.res = Math.max(ru / (c.Uref || 1), rt / (c.dT || 1)) * c.tref / dt;
  }

  // Temperature: what flows in minus what flows out through the four faces of each cell.
  energy(dt) {
    const { nx, ny, dx, dy, u, v, T, Tn, Ts, solid, al, c } = this, N = nx * ny; let m = 0, bodies = 0;
    // Value carried from the upwind cell U towards D; f is the cell behind U (-1 if there is none).
    // Second order where the profile is smooth, plain upwind at peaks, so no new highs or lows appear (van Leer).
    const carry = (U, D, f) => { if (f < 0 || solid[f]) return U; const F = T[f]; return (U - F) * (D - U) > 0 ? U + (U - F) * (D - U) / (D - F) : U; };
    const q = { L: 0, R: 0, B: 0, T: 0 };
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
      const k = i * ny + j; if (solid[k]) { Tn[k] = isNaN(Ts[k]) ? c.T0 : Ts[k]; continue; }
      const r = i * (ny + 1) + j, t = T[k]; let s = 0;
      const flux = (vel, d, edge, n, dn, name, b1, b2) => { // vel: outward speed, d: this cell width, n: neighbour, b1: cell behind this one, b2: cell beyond the neighbour
        if (edge) { const b = c.bc[name], w = b.T; let out = 0;
          if (b.type === 'outlet') out = vel * t; else if (w != null) { const h = al * (t - w) / (d / 2); out = vel * w + h; q[name] -= h * (name === 'L' || name === 'R' ? dy[j] : dx[i]); } else out = vel * t;
          return out / d; }
        if (solid[n]) { if (isNaN(Ts[n])) return 0; const h = al * (t - Ts[n]) / (d / 2); bodies -= h * dx[i] * dy[j] / d; return h / d; }
        return (vel * (vel > 0 ? carry(t, T[n], b1) : carry(T[n], t, b2)) + al * (t - T[n]) / ((d + dn) / 2)) / d;
      };
      s += flux(u[k + ny], dx[i], i === nx - 1, k + ny, dx[i + 1], 'R', i ? k - ny : -1, i < nx - 2 ? k + 2 * ny : -1) + flux(-u[k], dx[i], i === 0, k - ny, dx[i - 1], 'L', i < nx - 1 ? k + ny : -1, i > 1 ? k - 2 * ny : -1);
      s += flux(v[r + 1], dy[j], j === ny - 1, k + 1, dy[j + 1], 'T', j ? k - 1 : -1, j < ny - 2 ? k + 2 : -1) + flux(-v[r], dy[j], j === 0, k - 1, dy[j - 1], 'B', j < ny - 1 ? k + 1 : -1, j > 1 ? k - 2 : -1);
      Tn[k] = t - dt * s; m = Math.max(m, Math.abs(Tn[k] - t));
    }
    T.set(Tn); const rc = c.rho * c.cp; this.heat = { body: bodies * rc, L: q.L * rc, R: q.R * rc, B: q.B * rc, T: q.T * rc };
    return m;
  }

  // Force on the solid cells: pressure on the faces plus viscous shear along them (N per metre of depth).
  forces() {
    const { nx, ny, dx, dy, u, v, p, solid, c } = this, mu = c.eq === 'ideal' ? 0 : c.mu; let X = 0, Y = 0, PX = 0, PY = 0;
    if (!this.flow) return { X, Y, PX, PY };
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
      const k = i * ny + j, s = solid[k];
      if (i && s !== solid[k - ny]) PX += s ? p[k - ny] * dy[j] : -p[k] * dy[j];
      if (j && s !== solid[k - 1]) PY += s ? p[k - 1] * dx[i] : -p[k] * dx[i];
      if (s) continue; const r = i * (ny + 1) + j;
      if (j && solid[k - 1] || j < ny - 1 && solid[k + 1]) X += mu * (u[k] + u[k + ny]) / 2 / (dy[j] / 2) * dx[i] * ((j && solid[k - 1] ? 1 : 0) + (j < ny - 1 && solid[k + 1] ? 1 : 0));
      if (i && solid[k - ny] || i < nx - 1 && solid[k + ny]) Y += mu * (v[r] + v[r + 1]) / 2 / (dx[i] / 2) * dy[j] * ((i && solid[k - ny] ? 1 : 0) + (i < nx - 1 && solid[k + ny] ? 1 : 0));
    }
    return { X: X + PX, Y: Y + PY, PX, PY };
  }
  divergence() { const { nx, ny, dx, dy, u, v, solid } = this; let m = 0; for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) { const k = i * ny + j, r = i * (ny + 1) + j; if (!solid[k]) m = Math.max(m, Math.abs((u[k + ny] - u[k]) / dx[i] + (v[r + 1] - v[r]) / dy[j])); } return m; }

  // The x- and y-momentum balance of one cell, for the cell inspector.
  inspect(i, j) {
    const { nx, ny, c, p, dx, dy, u, v, T } = this, out = {}; if (c.eq === 'ideal' || !this.flow) return out;
    const [fu, fv] = this.frames(), k = i * ny + j, f = i ? i : 1, h = j ? j : 1;
    if (this.openU(f, j)) { const m = f * ny + j; this.term(fu, f, j); out.x = { conv: this.tc, visc: this.td, pres: -(p[m] - p[m - ny]) / (c.rho * (dx[f] + dx[f - 1]) / 2), buoy: 0, vel: u[m] }; }
    if (this.openV(i, h)) { const m = i * ny + h; this.term(fv, h, i); out.y = { conv: this.tc, visc: this.td, pres: -(p[m] - p[m - 1]) / (c.rho * (dy[h] + dy[h - 1]) / 2), buoy: c.buoy ? c.g * c.beta * ((T[m] + T[m - 1]) / 2 - c.Tref) : 0, vel: v[i * (ny + 1) + h] }; }
    return out;
  }
  record() {
    const f = this.forces(), q = 0.5 * this.c.rho * this.c.Uref ** 2 * this.c.Lref || 1;
    const h = { n: this.step, t: this.t, dt: this.dt, res: this.res, cd: f.X / q, cl: f.Y / q }; this.hist.push(h); return h;
  }
}

// ---------- when loaded as a Web Worker: run in short bursts and post the fields back ----------
if (typeof WorkerGlobalScope !== 'undefined' && self instanceof WorkerGlobalScope) {
  let S = null, on = false, fresh = [];
  const send = (state, msg) => {
    const c = S.c; postMessage({ state, msg, u: S.u.slice(), v: S.v.slice(), p: S.p.slice(), T: S.T.slice(), t: S.t, step: S.step, dt: S.dt, res: S.res, div: S.flow ? S.divergence() : 0, heat: S.heat, force: S.forces(), hist: fresh, eq: c.eq }); fresh = [];
  };
  const every = () => S.step < 200 ? 1 : S.step < 2000 ? 5 : 20;
  const one = () => {
    S.advance(); if (S.step % every() === 0 || S.step === 1) fresh.push(S.record());
    if (!isFinite(S.res) || S.res > 1e12) return 'diverged';
    if (S.c.eq === 'ideal' && !S.c.energy) return 'done';
    if (S.c.mode === 'steady' ? S.step > 5 && S.res < S.c.tol : S.t >= S.c.tEnd) return 'done';
    return S.step >= S.c.maxSteps ? 'limit' : '';
  };
  const burst = () => {
    if (!on) return; const t0 = performance.now(); let s = '';
    while (!s && performance.now() - t0 < 120) s = one();
    if (s) { on = false; send(s); } else { send('running'); setTimeout(burst, 0); }
  };
  onmessage = e => {
    const m = e.data;
    try {
      if (m.do === 'init') { on = false; fresh = []; S = new Solver(m.c); send('ready'); }
      if (m.do === 'run' && S && !on) { on = true; Object.assign(S.c, m.limits); burst(); }
      if (m.do === 'pause' && on) { on = false; send('paused'); }
      if (m.do === 'step' && S && !on) { const s = one(); send(s === 'diverged' ? s : 'paused'); }
      if (m.do === 'inspect' && S) postMessage({ inspect: S.inspect(m.i, m.j), i: m.i, j: m.j });
    } catch (x) { on = false; postMessage({ state: 'error', msg: x.message }); }
  };
}
if (typeof module !== 'undefined') module.exports = { Solver, makeMesh, grid1d, inside };
