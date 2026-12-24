// Bro CFD interface: the seven steps, the stage, plots and exports. The maths lives in solver.js.
'use strict';
{
const $ = id => document.getElementById(id), KEY = 'bro-cfd-1', esc = s => String(s).replace(/[&<>"']/g, c => `&#${c.charCodeAt(0)};`);
const TABS = [['geometry', 'Geometry'], ['mesh', 'Mesh'], ['equations', 'Equations'], ['boundaries', 'Boundaries'], ['solve', 'Solve'], ['results', 'Results'], ['code', 'Code']];
const SIDES = { L: 'Left side', R: 'Right side', B: 'Bottom', T: 'Top' }, MAXC = 40000;
const sig = (v, n = 3) => !isFinite(v) ? 'none' : v === 0 ? '0' : Math.abs(v) >= 1e5 || Math.abs(v) < 1e-3 ? v.toExponential(n - 1) : String(+v.toPrecision(n));
const FLUIDS = { air: ['Air at 20 °C', { rho: 1.204, mu: 1.825e-5, k: 0.0257, cp: 1006, beta: 0.00341 }], water: ['Water at 20 °C', { rho: 998.2, mu: 1.002e-3, k: 0.598, cp: 4182, beta: 2.07e-4 }], glycerine: ['Glycerine at 20 °C', { rho: 1261, mu: 1.41, k: 0.285, cp: 2400, beta: 5e-4 }] };
const still = matchMedia('(prefers-reduced-motion:reduce)').matches;

let S = load() || { ...Geo.CASES[0][3](), id: 'cylinder' }, tab = 'geometry', sel = 0, undo = [], draw = null, solid3 = null, note = '', uploadNote = '';
let R = null, hist = [], state = 'idle', errMsg = '', W = null, M = null, C = null, meshErr = '', spot = null, terms = null;
const show = { field: 'speed', lines: true, arrows: false, dots: !still, mesh: false, cells: false, dir: 'y', at: 0.5, q: 'u' };
let view = { k: 1, x: 0, y: 0 }, dl = null, saveMsg = '';
Promise.resolve(window.claude?.use?.('downloads')).then(d => { dl = d || null; if (tab === 'code' || tab === 'results') panel(); }).catch(() => {});

function load() { try { const s = JSON.parse(localStorage.getItem(KEY)); return s && s.bc && s.run && s.mesh && s.fluid ? s : null; } catch { return null; } }
const keep = () => { try { localStorage.setItem(KEY, JSON.stringify(S)); } catch {} };
const copy = o => JSON.parse(JSON.stringify(o));
function change(f, quiet) { // every edit goes through here: remember for undo, drop old results
  const was = copy(S); f(S); if (JSON.stringify(was) === JSON.stringify(S)) return;
  undo.push(was); if (undo.length > 60) undo.shift(); if (!quiet) drop(); fresh();
}
function drop() { W?.terminate(); W = null; R = null; hist = []; state = 'idle'; errMsg = ''; spot = terms = null; field = null; lines = null; dots = []; }
function fresh() { keep(); $('undo').disabled = !undo.length; compile(); panel(); paint(); }
function compile() {
  meshErr = ''; M = null; C = Geo.compile(S);
  if (!(S.W > 0 && S.H > 0 && C.h > 0)) { meshErr = 'Width, height and cell size must be above zero.'; return; }
  if (S.W / C.h > 4000 || S.H / C.h > 4000) { meshErr = 'That cell size is far too small for this domain.'; return; }
  const n = (grid1d(C.W, C.h, C.refine, C.focusX).length - 1) * (grid1d(C.H, C.h, C.refine, C.focusY).length - 1);
  if (n > MAXC) { meshErr = `This mesh would need ${n.toLocaleString('en')} cells. The limit is ${MAXC.toLocaleString('en')}. Use larger cells or less refinement.`; return; }
  M = makeMesh(C); M.fluid = M.solid.reduce((a, s) => a + !s, 0); if (!M.fluid) meshErr = 'No fluid is left. The shapes cover the whole domain.';
}

// ---------- worker ----------
function worker() {
  try { W = new Worker('solver.js'); } catch { W = new Worker(URL.createObjectURL(new Blob([`importScripts(${JSON.stringify(new URL('solver.js', location.href).href)})`], { type: 'text/javascript' }))); }
  W.onerror = e => { state = 'error'; errMsg = 'The solver could not start: ' + (e.message || 'worker blocked'); panel(); };
  W.onmessage = e => {
    const m = e.data;
    if (m.inspect) { if (spot && m.i === spot.i && m.j === spot.j) { terms = m.inspect; drawTerms(); } return; }
    if (m.state === 'ready' && state === 'running') m.state = 'running'; const was = state; state = m.state; if (m.msg) errMsg = m.msg; if (m.state === 'error') { panel(); return; }
    R = m; hist.push(...m.hist); if (hist.length > 4000) hist = hist.filter((_, i) => i % 2 === 0 || i > hist.length - 200);
    centres(); if (spot && terms) W.postMessage({ do: 'inspect', i: spot.i, j: spot.j });
    if (m.state === 'running' && tab === 'solve' && was === state && !$('plots')?.hidden && $('resP')) live(); else if (m.state === 'running' && tab === 'results') { paint(); } else panel();
    paint();
  };
}
const limits = () => ({ tol: S.run.tol, tEnd: S.run.tEnd, maxSteps: S.run.maxSteps });
function run(what) {
  if (!M || meshErr) { go('mesh'); return; }
  if (!W) { worker(); W.postMessage({ do: 'init', c: C }); hist = []; }
  if (what === 'run') state = 'running'; errMsg = ''; W.postMessage({ do: what, limits: limits() }); panel();
}
function centres() { // velocities at cell centres, used by every picture
  const { nx, ny } = M, n = nx * ny, { u, v } = R; R.uc = new Float64Array(n); R.vc = new Float64Array(n);
  for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) { const k = i * ny + j, r = k + i; R.uc[k] = (u[k] + u[k + ny]) / 2; R.vc[k] = (v[r] + v[r + 1]) / 2; }
  field = null; lines = null;
}

// ---------- fields ----------
const FIELDS = { speed: ['Speed', 'm/s', 'vir'], u: ['Velocity in x', 'm/s', 'div'], v: ['Velocity in y', 'm/s', 'div'], p: ['Pressure', 'Pa', 'div'], w: ['Vorticity', '1/s', 'div'], T: ['Temperature', '°C', 'hot'] };
const fieldsNow = () => Object.keys(FIELDS).filter(k => k === 'T' ? C.energy : C.eq !== 'heat');
function values(q) {
  const { nx, ny, dx, dy, solid } = M, { uc, vc } = R, n = nx * ny;
  if (q === 'u') return uc; if (q === 'v') return vc; if (q === 'p') return R.p; if (q === 'T') return R.T;
  const f = new Float64Array(n); if (q === 'speed') { for (let k = 0; k < n; k++) f[k] = Math.hypot(uc[k], vc[k]); return f; }
  for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) { // vorticity = dv/dx - du/dy
    const k = i * ny + j; if (solid[k]) continue; const a = i ? k - ny : k, b = i < nx - 1 ? k + ny : k, c = j ? k - 1 : k, d = j < ny - 1 ? k + 1 : k;
    f[k] = (vc[b] - vc[a]) / (M.xc[(b / ny) | 0] - M.xc[(a / ny) | 0]) - (uc[d] - uc[c]) / (M.yc[d % ny] - M.yc[c % ny]);
  }
  return f;
}
const MAPS = { vir: ['#440154', '#472d7b', '#3b528b', '#2c728e', '#21918c', '#28ae80', '#5ec962', '#addc30', '#fde725'], div: ['#2c4fc4', '#6b93ee', '#b4cdf8', '#eeeeee', '#f6bfa5', '#e67a5d', '#b3142f'], hot: ['#160b39', '#420a68', '#932667', '#dd513a', '#fca50a', '#fcffa4'] }, LUT = {};
for (const k in MAPS) { const c = MAPS[k].map(h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16))), L = LUT[k] = new Uint8Array(768); for (let i = 0; i < 256; i++) { const t = i / 255 * (c.length - 1), a = Math.min(t | 0, c.length - 2); for (let q = 0; q < 3; q++) L[3 * i + q] = c[a][q] + (c[a + 1][q] - c[a][q]) * (t - a); } }
let field = null, lines = null, dots = [];
function makeField() {
  const q = fieldsNow().includes(show.field) ? show.field : (show.field = fieldsNow()[0]), src = values(q), { nx, ny, solid, xe, ye, xc, yc } = M, n = nx * ny, ok = [];
  for (let k = 0; k < n; k++) if (!solid[k]) ok.push(src[k]); ok.sort((a, b) => a - b);
  let lo = ok[0], hi = ok.at(-1), cut = false; if (q === 'w') { lo = ok[ok.length * .02 | 0]; hi = ok[ok.length * .98 | 0]; cut = true; }
  if (FIELDS[q][2] === 'div' && q !== 'p') { hi = Math.max(Math.abs(lo), Math.abs(hi)); lo = -hi; } if (!(hi > lo)) { const z = Math.abs(lo) * .01 || 1; lo -= z; hi += z; }
  const f = Float64Array.from(src); for (let k = 0; k < n; k++) if (solid[k]) { let s = 0, c = 0; for (const [a, m] of [[k >= ny, k - ny], [k < n - ny, k + ny], [k % ny > 0, k - 1], [k % ny < ny - 1, k + 1]]) if (a && !solid[m]) { s += src[m]; c++; } f[k] = c ? s / c : lo; } // extend to the wall so colours do not bleed
  const big = S.W >= S.H, w = Math.round(big ? 800 : 800 * S.W / S.H), h = Math.max(2, Math.round(w * S.H / S.W)), cv = document.createElement('canvas'); cv.width = w; cv.height = h;
  const g = cv.getContext('2d'), im = g.createImageData(w, h), D = im.data, L = LUT[FIELDS[q][2]], s = 255 / (hi - lo);
  const at = (N, len, e, c, m) => { const I = new Int32Array(N), F = new Float32Array(N); for (let a = 0, i = 0; a < N; a++) { const x = (a + .5) / N * len; if (show.cells) { while (i < m - 1 && e[i + 1] < x) i++; I[a] = i; } else { while (i < m - 2 && c[i + 1] < x) i++; I[a] = i; F[a] = Math.max(0, Math.min(1, (x - c[i]) / (c[i + 1] - c[i]))); } } return [I, F]; };
  const [I, A] = at(w, S.W, xe, xc, nx), [J, B] = at(h, S.H, ye, yc, ny);
  for (let y = 0; y < h; y++) { const j = J[h - 1 - y], b = B[h - 1 - y]; for (let x = 0; x < w; x++) { const k = I[x] * ny + j, a = A[x], k2 = a ? k + ny : k, o = b ? 1 : 0; const z = (f[k] * (1 - a) + f[k2] * a) * (1 - b) + (f[k + o] * (1 - a) + f[k2 + o] * a) * b, c = 3 * Math.max(0, Math.min(255, (z - lo) * s | 0)), d = 4 * (y * w + x); D[d] = L[c]; D[d + 1] = L[c + 1]; D[d + 2] = L[c + 2]; D[d + 3] = 255; } }
  g.putImageData(im, 0, 0); field = { cv, lo, hi, q, cut }; bar();
}
function find(e, x) { let a = 0, b = e.length - 1; while (b - a > 1) { const m = (a + b) >> 1; e[m] <= x ? a = m : b = m; } return a; }
function sample(f, x, y) { // bilinear value at a point, from cell centres
  const { xc, yc, nx, ny } = M; let i = Math.min(Math.max(find(xc, x), 0), nx - 2), j = Math.min(Math.max(find(yc, y), 0), ny - 2);
  const a = Math.max(0, Math.min(1, (x - xc[i]) / (xc[i + 1] - xc[i]))), b = Math.max(0, Math.min(1, (y - yc[j]) / (yc[j + 1] - yc[j]))), k = i * ny + j;
  return (f[k] * (1 - a) + f[k + ny] * a) * (1 - b) + (f[k + 1] * (1 - a) + f[k + ny + 1] * a) * b;
}
const hit = (x, y) => x < 0 || y < 0 || x > S.W || y > S.H || M.solid[find(M.xe, x) * M.ny + find(M.ye, y)];
function streams() { // evenly spaced streamlines: a new line stops where another already passes
  const d = Math.min(S.H, S.W) / (S.W > S.H ? 15 : 18), gx = Math.ceil(S.W / d) + 1, gy = Math.ceil(S.H / d) + 1, own = new Int32Array(gx * gy), step = d / 6, eps = C.Uref * 1e-3; lines = []; let id = 0;
  const vel = (x, y) => { const a = sample(R.uc, x, y), b = sample(R.vc, x, y), m = Math.hypot(a, b); return m < eps ? null : [a / m, b / m]; };
  for (let s = 0; s < gx * gy; s++) {
    const i = s % gx, j = (s / gx) | 0, x0 = (i + .5) * d, y0 = (j + .5) * d; if (own[s] || hit(x0, y0)) continue; id++; const half = [[], []];
    for (const dir of [1, -1]) { let x = x0, y = y0; for (let n = 0; n < 900; n++) { const a = vel(x, y); if (!a) break; const b = vel(x + a[0] * dir * step / 2, y + a[1] * dir * step / 2); if (!b) break; x += b[0] * dir * step; y += b[1] * dir * step; if (hit(x, y)) break; const c = ((y / d) | 0) * gx + ((x / d) | 0); if (own[c] && own[c] !== id) break; own[c] = id; half[dir > 0 ? 0 : 1].push([x, y]); if (n > 40 && Math.hypot(x - x0, y - y0) < step) break; } }
    const l = half[1].reverse().concat([[x0, y0]], half[0]); if (l.length > 10) lines.push(l); else own[s] = own[s] || 0;
  }
}

// ---------- stage ----------
const cv = $('cv'), g = cv.getContext('2d'); let w = 0, h = 0, px = 1, ox = 0, oy = 0;
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n), probe = document.createElement('i'); probe.style.display = 'none'; document.body.append(probe);
const col = n => { probe.style.color = `var(${n})`; return getComputedStyle(probe).color; };
function fit() {
  const r = cv.getBoundingClientRect(), q = Math.min(devicePixelRatio || 1, 2), small = innerWidth < 900; w = r.width; h = r.height; if (cv.width !== Math.round(w * q) || cv.height !== Math.round(h * q)) { cv.width = Math.round(w * q); cv.height = Math.round(h * q); }
  g.setTransform(q, 0, 0, q, 0, 0); const top = small ? 60 : 84, bot = small ? 58 : 84, side = small ? 14 : 34;
  px = Math.min((w - 2 * side) / S.W, (h - top - bot) / S.H) * view.k; ox = w / 2 - S.W / 2 * px + view.x; oy = (h + top - bot) / 2 + S.H / 2 * px + view.y;
}
const X = x => ox + x * px, Y = y => oy - y * px, toX = a => (a - ox) / px, toY = b => (oy - b) / px;
const trace = ls => { g.beginPath(); for (const l of ls) { l.forEach(([x, y], i) => i ? g.lineTo(X(x), Y(y)) : g.moveTo(X(x), Y(y))); g.closePath(); } };
let raf = 0; function paint() { if (!raf && window.BroMode !== '3d') raf = requestAnimationFrame(now => { raf = 0; frame(now); }); }
let last = 0;
function frame(now) {
  if (window.BroMode === '3d' || !C) return;
  fit(); g.clearRect(0, 0, w, h); const on = R && M && (tab === 'solve' || tab === 'results' || tab === 'code'), ink = col('--ink'), sheet = col('--sheet'), line = col('--line');
  g.fillStyle = sheet; g.fillRect(X(0), Y(S.H), S.W * px, S.H * px); g.save(); g.beginPath(); g.rect(X(0), Y(S.H), S.W * px, S.H * px); g.clip();
  if (on) { if (!field || field.q !== show.field) makeField(); g.imageSmoothingEnabled = !show.cells; g.drawImage(field.cv, X(0), Y(S.H), S.W * px, S.H * px); }
  else if (tab !== 'mesh') { // engineering paper: fine dots, with a faint line every fifth
    const s = 10 ** Math.floor(Math.log10(S.W / 4)), d0 = S.W / s > 25 ? s * 5 : s, d = d0 * px > 70 ? d0 / 5 : d0, big = d < d0 ? d0 : d0 * 5, r = 1.1;
    g.fillStyle = '#3a4a70'; for (let x = d; x < S.W - 1e-9; x += d) for (let y = d; y < S.H - 1e-9; y += d) g.fillRect(X(x) - r, Y(y) - r, 2 * r, 2 * r);
    g.strokeStyle = '#1b2540'; g.lineWidth = 1; g.beginPath(); for (let x = big; x < S.W - 1e-9; x += big) { g.moveTo(X(x), Y(0)); g.lineTo(X(x), Y(S.H)); } for (let y = big; y < S.H - 1e-9; y += big) { g.moveTo(X(0), Y(y)); g.lineTo(X(S.W), Y(y)); } g.stroke(); }
  const meshOn = M && (tab === 'mesh' || on && show.mesh);
  if (meshOn) { const { xe, ye, nx, ny, solid } = M; if (tab === 'mesh') { g.fillStyle = '#ff6f59'; for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) if (solid[i * ny + j]) g.fillRect(X(xe[i]), Y(ye[j + 1]), (xe[i + 1] - xe[i]) * px + .5, (ye[j + 1] - ye[j]) * px + .5); }
    g.globalAlpha = tab === 'mesh' ? (innerWidth < 900 ? .35 : .55) : .3; g.strokeStyle = tab === 'mesh' ? ink : '#fff'; g.lineWidth = .6; g.beginPath(); for (const x of xe) { g.moveTo(X(x), Y(0)); g.lineTo(X(x), Y(S.H)); } for (const y of ye) { g.moveTo(X(0), Y(y)); g.lineTo(X(S.W), Y(y)); } g.stroke(); g.globalAlpha = 1; }
  if (on && C.eq !== 'heat') {
    if (show.lines) { if (!lines) streams(); g.strokeStyle = '#ffffffb0'; g.lineWidth = 1.2; g.beginPath(); for (const l of lines) l.forEach(([x, y], i) => i ? g.lineTo(X(x), Y(y)) : g.moveTo(X(x), Y(y))); g.stroke(); }
    if (show.arrows) { const d = 26 / px; g.strokeStyle = '#fff'; g.lineWidth = 1.5; g.beginPath(); for (let x = d / 2; x < S.W; x += d) for (let y = d / 2; y < S.H; y += d) { if (hit(x, y)) continue; const a = sample(R.uc, x, y) / C.Uref * 17, b = -sample(R.vc, x, y) / C.Uref * 17, m = Math.hypot(a, b); if (m < 1) continue; const p = X(x) - a / 2, q = Y(y) - b / 2, e = Math.min(5, m / 2) / m; g.moveTo(p, q); g.lineTo(p + a, q + b); g.lineTo(p + a - (a + b * .6) * e, q + b - (b - a * .6) * e); g.moveTo(p + a, q + b); g.lineTo(p + a - (a - b * .6) * e, q + b - (b + a * .6) * e); } g.stroke(); }
    if (show.dots) { // tracer particles carried by the current velocity field
      const dt = Math.min(.05, (now - last) / 1000 || 0) * Math.max(S.W, S.H) / C.Uref / 6; last = now; while (dots.length < (innerWidth < 900 ? 200 : 420)) dots.push({ a: 0 }); g.lineCap = 'round'; g.strokeStyle = '#fff'; g.lineWidth = 2; g.beginPath();
      for (const q of dots) { if (!(q.a > 0) || hit(q.x, q.y)) { q.x = Math.random() * S.W; q.y = Math.random() * S.H; q.a = 1 + Math.random() * 5; q.t = []; if (hit(q.x, q.y)) { q.a = 0; continue; } } q.t.push([q.x, q.y]); if (q.t.length > 7) q.t.shift(); q.x += sample(R.uc, q.x, q.y) * dt; q.y += sample(R.vc, q.x, q.y) * dt; q.a -= .016; q.t.forEach(([x, y], i) => i ? g.lineTo(X(x), Y(y)) : g.moveTo(X(x), Y(y))); } g.stroke();
      if (!document.hidden) paint(); }
  }
  // bodies
  S.shapes.forEach((s, i) => { const ls = Geo.loops(s), pick = tab === 'geometry' && i === sel;
    if (s.fluid) { trace([[[-1, -1], [S.W + 1, -1], [S.W + 1, S.H + 1], [-1, S.H + 1]], ...ls]); } else trace(ls);
    if (tab !== 'mesh') { if (pick && !on) { g.shadowColor = '#ff6f5999'; g.shadowBlur = 22; } g.fillStyle = on ? '#0b0f1a' : pick ? '#ff6f59' : '#33415f'; g.globalAlpha = s.fluid && !on ? .3 : 1; g.fill('evenodd'); g.globalAlpha = 1; g.shadowBlur = 0; } trace(ls); g.strokeStyle = on ? '#e8ecf4' : pick ? '#ffd3ca' : '#a9b6d0'; g.lineWidth = tab === 'mesh' ? 2 : 1.5; g.stroke(); });
  if (tab === 'results' && R) { g.strokeStyle = '#fff'; g.lineWidth = 2; g.setLineDash([7, 5]); g.beginPath(); if (show.dir === 'y') { g.moveTo(X(show.at * S.W), Y(0)); g.lineTo(X(show.at * S.W), Y(S.H)); } else { g.moveTo(X(0), Y(show.at * S.H)); g.lineTo(X(S.W), Y(show.at * S.H)); } g.stroke(); g.setLineDash([]);
    if (spot) { const { xe, ye } = M, i = spot.i, j = spot.j; g.strokeStyle = '#ff6f59'; g.lineWidth = 3; const a = Math.max(8, (xe[i + 1] - xe[i]) * px), b = Math.max(8, (ye[j + 1] - ye[j]) * px); g.strokeRect(X(M.xc[i]) - a / 2, Y(M.yc[j]) - b / 2, a, b); } }
  g.restore(); g.strokeStyle = '#2e3a57'; g.lineWidth = 1; g.strokeRect(X(0) + .5, Y(S.H) + .5, S.W * px - 1, S.H * px - 1); scale(); sides(ink);
  if (draw) { g.strokeStyle = g.fillStyle = '#ff6f59'; g.lineWidth = 3; g.beginPath(); draw.forEach(([x, y], i) => i ? g.lineTo(X(x), Y(y)) : g.moveTo(X(x), Y(y))); g.stroke(); draw.forEach(([x, y], i) => { g.beginPath(); g.arc(X(x), Y(y), i ? 5 : 8, 0, 7); g.fill(); }); }
}
function sides(ink) { // draw what each side does: hatching for walls, arrows in and out
  const b = C.bc, hw = S.W * px, hh = S.H * px; g.lineWidth = 2;
  for (const k of 'LRBT') { const v = k === 'L' || k === 'R', n = k === 'L' || k === 'B' ? -1 : 1, len = v ? hh : hw, at = t => v ? [X(n < 0 ? 0 : S.W), Y(S.H) + t] : [X(0) + t, Y(n < 0 ? 0 : S.H)], out = d => v ? [n * d, 0] : [0, -n * d], ty = b[k].type, heat = b[k].T != null;
    g.strokeStyle = g.fillStyle = heat ? '#ff8a5c' : ty === 'inlet' || ty === 'outlet' ? '#6cc6ff' : ink; const [x, y] = at(0), [x2, y2] = at(len);
    if (ty === 'wall' || ty === 'slip') { g.lineWidth = ty === 'wall' ? 3.5 : 1.5; if (ty === 'slip') g.setLineDash([6, 6]); g.beginPath(); g.moveTo(x, y); g.lineTo(x2, y2); g.stroke(); g.setLineDash([]); g.lineWidth = 2; if (ty === 'wall' && b[k].U) { const m = at(len / 2), o = out(12), s = Math.sign(b[k].U) * 26; arrow(m[0] + o[0] - (v ? 0 : s), m[1] + o[1] + (v ? s : 0), v ? 0 : 2 * s, v ? -2 * s : 0); } }
    else { const c = Math.max(2, Math.round(len / 44)), L = innerWidth < 900 ? 10 : 22; for (let i = 0; i < c; i++) { const m = at((i + .5) * len / c), o = out(L + 2), z = out(2), d = ty === 'inlet' ? [z[0] - o[0], z[1] - o[1]] : [o[0] - z[0], o[1] - z[1]], s = ty === 'inlet' ? o : z; arrow(m[0] + s[0], m[1] + s[1], d[0], d[1]); } } }
}
function scale() { // a short ruler in the lower right corner, a round number of metres long
  const want = 110 / px, p = 10 ** Math.floor(Math.log10(want)), m = [1, 2, 5, 10].map(k => k * p).filter(k => k <= want).pop() || p, L = m * px, x1 = w - 22, x0 = x1 - L, y = h - (innerWidth < 900 ? 16 : 26);
  g.strokeStyle = g.fillStyle = '#97a3ba'; g.lineWidth = 1.5; g.beginPath(); g.moveTo(x0, y - 5); g.lineTo(x0, y); g.lineTo(x1, y); g.lineTo(x1, y - 5); g.moveTo((x0 + x1) / 2, y - 3); g.lineTo((x0 + x1) / 2, y); g.stroke();
  g.font = '600 12px Archivo, system-ui, sans-serif'; g.textAlign = 'center'; g.fillText(`${sig(m)} m`, (x0 + x1) / 2, y - 9); g.textAlign = 'start';
}
function arrow(x, y, a, b) { const m = Math.hypot(a, b) || 1, e = 6 / m; g.beginPath(); g.moveTo(x, y); g.lineTo(x + a, y + b); g.moveTo(x + a - (a + b * .7) * e, y + b - (b - a * .7) * e); g.lineTo(x + a, y + b); g.lineTo(x + a - (a - b * .7) * e, y + b - (b + a * .7) * e); g.stroke(); }
function bar() {
  const b = $('bar'); b.className = ''; const on = R && field && ['solve', 'results', 'code'].includes(tab); b.hidden = !on; if (!on) return; const [n, u, m] = FIELDS[field.q];
  b.innerHTML = `<b>${n} (${u})</b>${field.cut ? ', top and bottom 2% clipped' : ''}<i style="background:linear-gradient(90deg,${MAPS[m].join()})"></i><p><span>${sig(field.lo)}</span><span>${sig((field.lo + field.hi) / 2)}</span><span>${sig(field.hi)}</span></p>`;
}
const TIP = { geometry: 'Drag a shape to move it.', mesh: 'Coral cells are solid. The outline shows your real shape.', equations: '', boundaries: 'Arrows show flow in and out. Thick lines are walls.', solve: '', results: 'Tap any cell to see its equation.', code: '' };
function heading() {
  const re = C.rho * C.Uref * C.Lref / C.mu, ra = C.buoy ? C.g * C.beta * C.dT * C.Lref ** 3 / (C.mu / C.rho * C.k / (C.rho * C.cp)) : 0;
  $('head').innerHTML = `<b>${esc(S.name)}</b><span>${[C.buoy ? 'Ra ' + sig(ra) : C.eq === 'ns' || C.eq === 'stokes' ? 'Re ' + sig(re) : '', M ? `${M.nx} × ${M.ny} cells` : '', R && ['solve', 'results'].includes(tab) ? `t = ${sig(R.t)} s` : ''].filter(Boolean).join(', ')}</span>`;
  bar(); $('tip').textContent = draw ? 'Tap to add points. Tap the first point to close.' : $('bar').hidden ? (tab === 'geometry' && !S.shapes.length ? '' : TIP[tab]) : '';
}

// ---------- pointer: move shapes, draw outlines, pan, pinch, probe ----------
const ptr = new Map(); let grab = null, moved = 0, pinch = 0;
const where = e => { const r = cv.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
cv.addEventListener('pointerdown', e => {
  cv.setPointerCapture(e.pointerId); const p = where(e); ptr.set(e.pointerId, p); moved = 0; grab = null; if (ptr.size === 2) { const [a, b] = [...ptr.values()]; pinch = Math.hypot(a[0] - b[0], a[1] - b[1]); return; }
  if (tab === 'geometry' && !draw) { const x = toX(p[0]), y = toY(p[1]); for (let i = S.shapes.length - 1; i >= 0; i--) if (inside(Geo.loops(S.shapes[i]), x, y)) { grab = { i, x: S.shapes[i].x - x, y: S.shapes[i].y - y, was: copy(S) }; if (sel !== i) { sel = i; panel(); } break; } } paint();
});
cv.addEventListener('pointermove', e => {
  if (!ptr.has(e.pointerId)) return; const p = where(e), o = ptr.get(e.pointerId); ptr.set(e.pointerId, p); moved += Math.hypot(p[0] - o[0], p[1] - o[1]);
  if (ptr.size === 2) { const [a, b] = [...ptr.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]); zoom(d / (pinch || d), (a[0] + b[0]) / 2, (a[1] + b[1]) / 2); pinch = d; return; }
  if (grab && moved > 4) { const s = S.shapes[grab.i], q = 10 ** Math.floor(Math.log10(S.W / 100)), r = v => +(Math.round(v / q) * q).toFixed(6); s.x = r(Math.max(0, Math.min(S.W, toX(p[0]) + grab.x))); s.y = r(Math.max(0, Math.min(S.H, toY(p[1]) + grab.y))); grab.moved = true; }
  else if (!grab && view.k > 1) { view.x += p[0] - o[0]; view.y += p[1] - o[1]; } paint();
});
for (const n of ['pointerup', 'pointercancel']) cv.addEventListener(n, e => {
  const p = where(e), tap = moved < 8 && ptr.size === 1 && n === 'pointerup'; ptr.delete(e.pointerId);
  if (grab?.moved) { undo.push(grab.was); drop(); fresh(); } else if (tap && draw) { const x = toX(p[0]), y = toY(p[1]); if (draw.length > 2 && Math.hypot(p[0] - X(draw[0][0]), p[1] - Y(draw[0][1])) < 20) closeDraw(); else { draw.push([+x.toFixed(4), +y.toFixed(4)]); panel(); } }
  else if (tap && tab === 'results' && R) { const x = toX(p[0]), y = toY(p[1]); if (x > 0 && y > 0 && x < S.W && y < S.H) { const i = find(M.xe, x), j = find(M.ye, y); spot = { i, j }; terms = {}; W.postMessage({ do: 'inspect', i, j }); } }
  grab = null; paint();
});
function zoom(f, a = w / 2, b = h / 2) { const k = Math.max(1, Math.min(24, view.k * f)), x = toX(a), y = toY(b); view.k = k; if (k === 1) view.x = view.y = 0; else { fit(); view.x += a - X(x); view.y += b - Y(y); } paint(); }
cv.addEventListener('wheel', e => { e.preventDefault(); zoom(Math.exp(-e.deltaY * .0015), ...where(e)); }, { passive: false });
$('zin').onclick = () => window.BroMode === '3d' || zoom(1.5); $('zout').onclick = () => window.BroMode === '3d' || zoom(1 / 1.5);
cv.addEventListener('keydown', e => { const s = tab === 'geometry' && S.shapes[sel], d = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] }[e.key]; if (!s) return; if (d) { e.preventDefault(); change(() => { s.x = +(s.x + d[0] * S.W / 100).toFixed(6); s.y = +(s.y + d[1] * S.W / 100).toFixed(6); }); } else if (e.key === 'Delete' || e.key === 'Backspace') { e.preventDefault(); ACT.del(); } });
addEventListener('keydown', e => { if (window.BroMode !== '3d' && (e.ctrlKey || e.metaKey) && e.key === 'z' && !e.shiftKey && !/INPUT|SELECT/.test(document.activeElement.tagName)) { e.preventDefault(); back(); } });
function back() { if (!undo.length) return; S = undo.pop(); sel = Math.min(sel, S.shapes.length - 1); drop(); fresh(); } $('undo').onclick = () => window.BroMode === '3d' || back();
function closeDraw() { const l = draw; draw = null; change(() => { S.shapes.push(Geo.shape({ ...Geo.normal([l]), label: 'Drawn shape' })); sel = S.shapes.length - 1; }); }

// ---------- panel building blocks ----------
let source = () => S; const get = p => p.split('.').reduce((o, k) => o?.[k], source());
const num = (label, p, unit = '', o = {}) => `<label for="${p}">${label}${unit ? ` <small>${unit}</small>` : ''}<input type="number" inputmode="decimal" id="${p}" data-p="${p}" step="any" ${o.min != null ? `min="${o.min}"` : ''} value="${get(p) ?? ''}" placeholder="${o.ph ?? ''}"></label>`;
const range = (label, id, v, a, b, st, txt) => `<div class="rg"><label class="lab" for="${id}">${label}</label><output id="${id}-o">${txt}</output><input type="range" id="${id}" min="${a}" max="${b}" step="${st}" value="${v}"></div>`;
const seg = (act, now, list) => `<div class="seg">${list.map(([v, t]) => `<button type="button" data-a="${act}" data-v="${v}" aria-pressed="${v === String(now)}">${t}</button>`).join('')}</div>`;
const tick = (act, on, t, dis) => `<label class="tick"><input type="checkbox" id="t-${act}" data-t="${act}" ${on ? 'checked' : ''} ${dis ? 'disabled' : ''}>${t}</label>`;
const sel1 = (p, list) => `<select id="${p}" data-p="${p}">${list.map(([v, t]) => `<option value="${v}" ${get(p) === v ? 'selected' : ''}>${t}</option>`).join('')}</select>`;
const stats = a => `<dl class="n">${a.filter(Boolean).map(([t, d]) => `<div><dt>${t}</dt><dd>${d}</dd></div>`).join('')}</dl>`;
const NAMES = { circle: 'Circle', rect: 'Box', ellipse: 'Ellipse', naca: 'Airfoil', poly: 'Outline' }, label = s => esc(s.label || (s.kind === 'naca' ? 'NACA ' + s.code : NAMES[s.kind]));
const ICON = {}; for (const [id, , , f] of Geo.CASES) { const s = f(), p = s.W / 60; ICON[id] = `<svg viewBox="${-p} ${-p} ${s.W + 2 * p} ${s.H + 2 * p}" aria-hidden="true"><rect width="${s.W}" height="${s.H}" fill="var(--sheet)" stroke="var(--ink)" stroke-width="${s.W / 130}"/><clipPath id="c-${id}"><rect width="${s.W}" height="${s.H}"/></clipPath><g clip-path="url(#c-${id})">${s.shapes.map(q => `<path fill="#ff6f59" d="${Geo.loops(q).map(l => 'M' + l.map(([x, y]) => x.toFixed(3) + ' ' + (s.H - y).toFixed(3)).join('L') + 'Z').join('')}"/>`).join('')}</g></svg>`; }
const ms = x => `<math display="block"><mrow>${x}</mrow></math>`, mi = x => `<mi>${x}</mi>`, mo = x => `<mo>${x}</mo>`, vec = x => `<mi mathvariant="bold">${x}</mi>`, fr = (a, b) => `<mfrac><mrow>${a}</mrow><mrow>${b}</mrow></mfrac>`, lap = x => `<msup><mo>∇</mo><mn>2</mn></msup>${x}`, ddt = x => fr(mo('∂') + x, mo('∂') + mi('t')), adv = x => `${mo('(')}${vec('u')}${mo('·')}${mo('∇')}${mo(')')}${x}`, gp = mo('−') + fr(mn1(), mi('ρ')) + mo('∇') + mi('p');
function mn1() { return '<mn>1</mn>'; }
const div0 = ms(mo('∇') + mo('·') + vec('u') + mo('=') + '<mn>0</mn>');
const EQS = [['ns', 'Navier–Stokes, laminar', 'Viscous flow with inertia. Wakes, vortices and boundary layers. The usual choice.', ms(ddt(vec('u')) + mo('+') + adv(vec('u')) + mo('=') + gp + mo('+') + mi('ν') + lap(vec('u'))) + div0],
  ['stokes', 'Stokes, creeping flow', 'Inertia is dropped. Right when Re is far below 1.', ms(ddt(vec('u')) + mo('=') + gp + mo('+') + mi('ν') + lap(vec('u'))) + div0],
  ['ideal', 'Ideal flow, no viscosity', 'Fluid slides along walls. No drag, no wake, and no lift because circulation is zero.', ms(lap(mi('φ')) + mo('=') + '<mn>0</mn>' + mo(',') + vec('u') + mo('=') + mo('∇') + mi('φ'))],
  ['heat', 'Heat conduction only', 'Nothing moves. Heat spreads through a solid plate.', ms(ddt(mi('T')) + mo('=') + mi('α') + lap(mi('T')))]];
const ENERGY = ms(ddt(mi('T')) + mo('+') + adv(mi('T')) + mo('=') + mi('α') + lap(mi('T'))), BUOY = ms(ddt(mi('v')) + mo('=') + mo('…') + mo('+') + mi('g') + mi('β') + mo('(') + mi('T') + mo('−') + '<msub><mi>T</mi><mn>0</mn></msub>' + mo(')'));

// ---------- the seven panels ----------
const P = {
  geometry() {
    const s = S.shapes[sel], f = s && { circle: num('Diameter', `shapes.${sel}.w`, 'm'), ellipse: num('Width', `shapes.${sel}.w`, 'm') + num('Height', `shapes.${sel}.h`, 'm'), rect: num('Width', `shapes.${sel}.w`, 'm') + num('Height', `shapes.${sel}.h`, 'm'), naca: `<label for="code">NACA code <small>4 digits</small><input type="text" id="code" inputmode="numeric" maxlength="4" value="${esc(s.code)}"></label>` + num('Chord', `shapes.${sel}.w`, 'm'), poly: num('Width', `shapes.${sel}.w`, 'm') }[s.kind];
    return `<h2>Draw the geometry</h2><p class="lead">A 2D slice of your problem: a rectangular domain with shapes inside it.</p>
    ${draw ? `<div class="say">${draw.length} point${draw.length === 1 ? '' : 's'} placed.</div><div class="row" style="margin-top:8px"><button type="button" class="b main" data-a="finish" ${draw.length < 3 ? 'disabled' : ''}>Finish outline</button><button type="button" class="b" data-a="unpoint" ${draw.length ? '' : 'disabled'}>Remove last point</button><button type="button" class="b" data-a="nodraw">Cancel</button></div>` : `
    <h3>Shapes</h3>${S.shapes.map((q, i) => `<button type="button" class="it" data-a="pick" data-v="${i}" aria-pressed="${i === sel}">${label(q)}<span>${sig(q.x)}, ${sig(q.y)} m</span></button>`).join('') || '<p class="lead" style="margin:0 0 10px">No shapes yet. The domain is empty.</p>'}
    ${s ? `<div class="f" style="margin:12px 0">${f}${num('Position x', `shapes.${sel}.x`, 'm')}${num('Position y', `shapes.${sel}.y`, 'm')}${s.kind === 'circle' ? '' : num(s.kind === 'naca' ? 'Angle of attack' : 'Rotation', `shapes.${sel}.a`, 'degrees')}</div>${seg('role', s.fluid ? 'fluid' : 'solid', [['solid', 'Solid body'], ['fluid', 'Fluid flows inside']])}<div class="row" style="margin-top:8px"><button type="button" class="b" data-a="dup">Duplicate</button><button type="button" class="b" data-a="del">Delete</button></div>` : ''}
    <h3>Add a shape</h3><div class="row">${[['circle', 'Circle'], ['rect', 'Box'], ['ellipse', 'Ellipse'], ['naca', 'Airfoil'], ['draw', 'Draw outline']].map(([a, t]) => `<button type="button" class="b" data-a="add" data-v="${a}">${t}</button>`).join('')}</div>
    <h3>Upload a geometry</h3><label class="file"><b>Choose a file</b><small>DXF, SVG, STL, or x y points (CSV, TXT, DAT)</small><input type="file" id="file" accept=".dxf,.svg,.stl,.csv,.txt,.dat"></label>
    ${uploadNote ? `<p class="say" role="status">${uploadNote}</p>` : ''}
    ${solid3 && S.shapes[sel]?.stl ? `<p class="lab" style="margin:14px 0 6px">Cut the 3D model across</p>${seg('axis', solid3.axis, [['0', 'x'], ['1', 'y'], ['2', 'z']])}${range('Cut position', 'cut', solid3.at, .02, .98, .01, Math.round(solid3.at * 100) + '%')}` : ''}
    <h3>Domain</h3><div class="f">${num('Width', 'W', 'm')}${num('Height', 'H', 'm')}</div>`}
    <h3>Or start from a ready case</h3><div id="cases">${Geo.CASES.map(([id, n, t]) => `<button type="button" data-a="case" data-v="${id}" aria-pressed="${S.id === id}">${ICON[id]}<b>${n}</b><small>${t}</small></button>`).join('')}</div>
    <h3>Case file</h3><div class="row"><button type="button" class="b" data-a="savecase">Save case</button><label class="b" style="position:relative;text-align:center;cursor:pointer;display:grid;place-items:center">Open case<input type="file" id="open" accept=".json" style="position:absolute;inset:0;opacity:0"></label></div>${saveMsg ? `<p class="say" role="status">${saveMsg}</p>` : ''}
    <footer style="padding:26px 0 0">Bro CFD, built by Bronin Cyriac. Part of <a href="https://bronincyriac-cell.github.io/">BroLabs</a>: <a href="https://www.brocompiler.com/">BroCompiler</a>, <a href="https://bronincyriac-cell.github.io/brodesigns/">BroDesigns</a>, <a href="https://bronincyriac-cell.github.io/BroEditor/">Bro Editor</a></footer>`;
  },
  mesh() {
    const n = Math.round(Math.max(S.W, S.H) / S.mesh.h), m = M; let t = '';
    if (m) { const mn = a => Math.min(...a), mx = a => Math.max(...a), s = Math.min(mn(m.dx), mn(m.dy)), asp = Math.max(mx(m.dx) / mn(m.dy), mx(m.dy) / mn(m.dx)), bb = S.shapes.filter(q => !q.fluid).map(q => Geo.box(Geo.loops(q))), across = bb.length ? Math.min(...bb.map(b => m.yc.filter(y => y > b.y0 && y < b.y1).length)) : 0, pe = C.rho * C.Uref * s / C.mu;
      t = stats([['Fluid cells', m.fluid.toLocaleString('en')], ['Smallest cell', sig(s) + ' m'], bb.length && ['Cells across the body', across], ['Longest to shortest side', sig(asp, 2)], C.eq === 'ns' && ['Cell Reynolds number', sig(pe, 2)]]);
      const a = []; if (bb.length && across < 8) a.push('Fewer than 8 cells cross the body, so its shape is crude. Refine near bodies.'); if (C.eq === 'ns' && pe > 12) a.push('The cell Reynolds number is high. Refine, or use more upwind in the Equations step, to avoid wiggles.'); if (m.fluid > 15000) a.push('This is a large mesh. Expect a slow run on a phone.');
      t += a.map(x => `<p class="say">${x}</p>`).join(''); }
    return `<h2>Build the mesh</h2><p class="lead">The domain is cut into rectangular cells. The solver stores one pressure per cell and one velocity per face.</p>
    <h3>Cells</h3>${range('Cells along the longer side', 'cells', Math.min(n, 200), 10, 200, 2, n)}${range('Refine near bodies and walls', 'refine', S.mesh.refine, 1, 8, .5, S.mesh.refine === 1 ? 'off' : S.mesh.refine + '× smaller')}${tick('walls', S.mesh.walls, 'Also refine at the domain walls', S.mesh.refine === 1)}
    ${meshErr ? `<p class="say warn" role="alert">${meshErr}</p>` : t}
    <h3>What the mesh does to your shape</h3><p>A cell is solid when its centre lies inside the outline. Curves become small stairs, so drag and lift are approximate. Halve the cell size and compare: if the answer barely moves, the mesh is fine enough.</p>`;
  },
  equations() {
    const f = S.fluid, flow = S.eq !== 'heat', re = C.rho * C.Uref * C.Lref / C.mu, ra = C.g * C.beta * C.dT * C.Lref ** 3 / (C.mu / C.rho * C.k / (C.rho * C.cp)), now = Object.keys(FLUIDS).find(k => Object.entries(FLUIDS[k][1]).every(([a, b]) => f[a] === b)) || 'own';
    return `<h2>Choose the equations</h2><p class="lead">These are what the solver balances in every cell.</p><h3>Flow</h3>${EQS.map(([id, n, t, m]) => `<button type="button" class="eq" data-a="eq" data-v="${id}" aria-pressed="${S.eq === id}"><b>${n}</b>${S.eq === id ? `<div>${m}</div>` : ''}<small>${t}</small></button>`).join('')}
    ${flow ? `<h3>Add to it</h3>${tick('energy', S.energy, 'Temperature (energy equation)')}${S.energy ? `<div style="overflow-x:auto">${ENERGY}</div>` : ''}${S.eq === 'ideal' ? '' : tick('buoy', S.buoy && S.energy, 'Buoyancy, hot fluid rises', !S.energy)}${S.buoy && S.energy && S.eq !== 'ideal' ? `<div style="overflow-x:auto">${BUOY}</div>` : ''}` : ''}
    <h3>Fluid</h3><label class="lab" for="fluidpick">Material</label><select id="fluidpick"><option value="own" ${now === 'own' ? 'selected' : ''}>My own values</option>${Object.entries(FLUIDS).map(([k, [n]]) => `<option value="${k}" ${now === k ? 'selected' : ''}>${n}</option>`).join('')}</select>
    <div class="f" style="margin-top:12px">${flow && S.eq !== 'ideal' ? `<label for="re">Reynolds number<input type="number" id="re" step="any" value="${+re.toPrecision(5)}"></label>` : ''}${flow ? num('Reference length', 'Lref', 'm', { ph: sig(C.autoL) }) : ''}${num('Density', 'fluid.rho', 'kg/m³')}${flow && S.eq !== 'ideal' ? num('Viscosity', 'fluid.mu', 'Pa s') : ''}${C.energy ? num('Conductivity', 'fluid.k', 'W/m K') + num('Specific heat', 'fluid.cp', 'J/kg K') : ''}${C.buoy ? num('Expansion', 'fluid.beta', '1/K') + num('Gravity', 'fluid.g', 'm/s²') : ''}</div>
    ${flow && S.eq !== 'ideal' ? '<p class="lead" style="font-size:14px">Re = ρ U L / μ. Typing a Reynolds number changes the viscosity.</p>' : ''}
    ${C.energy ? stats([flow && ['Prandtl number', sig(C.mu * C.cp / C.k)], C.buoy && ['Rayleigh number', sig(ra)]]) : ''}
    ${C.eq === 'ns' && re > 2000 ? `<p class="say warn">At Re ${sig(re)} a real flow is turbulent. Bro CFD has no turbulence model, so treat this result as a picture, not a number.</p>` : ''}${C.eq === 'stokes' && re > 1 ? `<p class="say">Stokes flow assumes Re far below 1. Yours is ${sig(re)}.</p>` : ''}
    ${C.eq === 'ns' || flow && C.energy ? `<h3>Convection scheme</h3>${seg('blend', S.run.blend, [['0', 'Central'], ['0.1', 'Blended'], ['1', 'Upwind']])}<p class="lead" style="font-size:14px">Central is the most accurate but can wiggle on coarse meshes. Upwind never wiggles but smears. Blended is 90% central. Temperature always uses a limited scheme (van Leer), so it never overshoots.</p>` : ''}`;
  },
  boundaries() {
    const flow = C.eq !== 'heat', t = p => C.energy ? num('Temperature', p, '°C', { ph: 'insulated' }) : '', ty = [['inlet', 'Inlet, fluid enters'], ['outlet', 'Outlet, pressure 0'], ['wall', 'Wall, no slip'], ['slip', 'Symmetry, slips freely']];
    const ins = 'LRBT'.split('').map(k => C.bc[k]), warn = !flow ? '' : ins.some(b => b.type === 'inlet') && !ins.some(b => b.type === 'outlet') ? 'Fluid enters but has no way out. Make one side an outlet.' : C.eq !== 'ideal' && !C.buoy && !ins.some(b => b.U) ? 'Nothing drives this flow. Add an inlet, a moving wall or buoyancy.' : C.eq === 'ideal' && !ins.some(b => b.type === 'inlet') ? 'Ideal flow needs an inlet and an outlet. A moving wall cannot drag a fluid without viscosity.' : '';
    return `<h2>Set the boundaries</h2><p class="lead">Tell the solver what happens on each side of the domain.</p>${warn ? `<p class="say warn" role="alert">${warn}</p>` : ''}<div style="margin-top:14px">${Object.entries(SIDES).map(([k, n]) => { const b = S.bc[k], q = `bc.${k}.`; return `<div class="side"><h3>${n}</h3>${flow ? `<label class="lab" for="${q}type">Type</label>${sel1(q + 'type', ty)}` : ''}<div class="f" style="margin-top:10px">${flow && b.type === 'inlet' ? num('Mean speed', q + 'U', 'm/s') + `<label for="${q}profile">Profile${sel1(q + 'profile', [['uniform', 'Uniform'], ['parabolic', 'Parabolic']])}</label>` : ''}${flow && b.type === 'wall' ? num('Sliding speed', q + 'U', 'm/s') : ''}${!flow || b.type !== 'outlet' ? t(q + 'T') : ''}</div></div>`; }).join('')}</div>
    ${C.energy && S.shapes.length ? `<h3>Temperature of the shapes</h3><div class="f">${S.shapes.map((s, i) => num(label(s), `shapes.${i}.T`, '°C', { ph: 'insulated' })).join('')}</div>` : ''}${C.energy ? '<p class="lead" style="font-size:14px">Leave a temperature empty for an insulated surface.</p>' : ''}`;
  },
  solve() {
    const r = S.run, st = { idle: 'Ready to run.', ready: 'Ready to run.', running: 'Running.', paused: 'Paused.', done: C.eq === 'ideal' && !C.energy ? 'Finished. Ideal flow needs only one pressure step.' : r.mode === 'steady' ? 'Finished. The flow has stopped changing.' : 'Finished. The end time is reached.', limit: 'Stopped at the step limit before finishing. Raise the limit and continue.', diverged: 'The solution blew up. Use a smaller time step, more upwind, or a finer mesh.', error: errMsg }[state];
    return `<h2>Run the solver</h2><p class="lead">It marches forward in small time steps, right here in your browser.</p>
    <h3>When to stop</h3>${seg('mode', r.mode, [['steady', 'When steady'], ['transient', 'At a set time']])}<div class="f" style="margin-top:10px">${r.mode === 'steady' ? num('Residual target', 'run.tol') : num('End time', 'run.tEnd', 's')}${num('Step limit', 'run.maxSteps')}${num('Time step safety', 'run.cfl', '0.1 to 0.9')}</div>
    <div class="row" style="margin-top:14px">${state === 'running' ? '<button type="button" class="b main" data-a="pause">Pause</button>' : `<button type="button" class="b main" data-a="run" ${state === 'diverged' ? 'disabled' : ''}>${R && R.step ? 'Continue' : 'Run'}</button><button type="button" class="b" data-a="step1" ${state === 'diverged' ? 'disabled' : ''}>One step</button>`}<button type="button" class="b" data-a="reset" ${R ? '' : 'disabled'}>Start over</button></div>
    <p class="say ${state === 'diverged' || state === 'error' ? 'warn' : ''}" role="status">${esc(st)}</p><div id="liveN"></div>
    <div id="plots" ${R ? '' : 'hidden'}><h3>Residual: how much the flow still changes</h3><svg class="plot" id="resP" role="img" aria-label="Residual against step number"></svg>${S.shapes.some(s => !s.fluid) && C.eq !== 'heat' ? '<h3>Drag and lift coefficient</h3><div class="key"><span><i style="background:#ff6f59"></i>Drag</span><span><i style="background:#6f62d8"></i>Lift</span></div><svg class="plot" id="cdP" role="img" aria-label="Drag and lift coefficient against time"></svg>' : ''}</div>
    <h3>What happens in each step</h3><ol class="steps">${C.eq === 'heat' ? '' : C.eq === 'ideal' ? '<li><b>Guess the stream</b>Every open face gets the inlet velocity. This breaks mass balance near the body.</li>' : '<li><b>Predict</b>Add convection and viscosity to each face velocity. Pressure is ignored for now, so mass is not balanced yet.</li>'}${C.eq === 'heat' ? '' : '<li><b>Solve for pressure</b>Find the pressure that pushes exactly enough to make every cell gain as much fluid as it loses.</li><li><b>Correct</b>Subtract the pressure gradient from the velocities. Mass is now balanced in every cell.</li>'}${C.energy ? '<li><b>Move the heat</b>Each cell gains what flows and conducts in, and loses what goes out.</li>' : ''}<li><b>Check and repeat</b>Compare with the last step. If little has changed, the flow is steady.</li></ol>`;
  },
  results() {
    if (!R) return `<h2>Results</h2><p class="lead">Nothing solved yet.</p><div class="row" style="margin-top:16px"><button type="button" class="b main" data-a="torun">Run the solver</button></div>`;
    const flow = C.eq !== 'heat', fs = fieldsNow();
    return `<h2>Read the results</h2>${state === 'running' ? '<p class="lead">Still running. The picture updates as it goes.</p>' : ''}${numbers()}
    <h3>Colour by</h3><label class="lab" for="fieldpick" style="position:absolute;clip-path:inset(50%)">Field</label><select id="fieldpick">${fs.map(k => `<option value="${k}" ${show.field === k ? 'selected' : ''}>${FIELDS[k][0]}</option>`).join('')}</select>
    <div style="display:grid;grid-template-columns:1fr 1fr;margin-top:8px">${flow ? tick('lines', show.lines, 'Streamlines') + tick('dots', show.dots, 'Moving particles') + tick('arrows', show.arrows, 'Arrows') : ''}${tick('mesh', show.mesh, 'Mesh lines')}${tick('cells', show.cells, 'Raw cell values')}</div>
    <h3>Inside one cell</h3><div id="terms"></div>
    <h3>Graph along a line</h3>${seg('dir', show.dir, [['y', 'Vertical line'], ['x', 'Horizontal line']])}${range('Position', 'at', show.at, 0.01, .99, .01, '')}<select id="qpick" aria-label="Quantity to plot">${fs.map(k => `<option value="${k}" ${show.q === k ? 'selected' : ''}>${FIELDS[k][0]}</option>`).join('')}</select><div class="key" id="refK" style="margin-top:8px"></div><svg class="plot" id="lineP" style="height:220px" role="img" aria-label="Chosen quantity along the dashed line"></svg>
    <h3>Save</h3><div class="row"><button type="button" class="b" data-a="png">Picture (PNG)</button><button type="button" class="b" data-a="csv">All cells (CSV)</button><button type="button" class="b" data-a="vtk">ParaView file (VTK)</button></div>${saveMsg ? `<p class="say" role="status">${saveMsg}</p>` : ''}`;
  },
  code() {
    const self = !window.claude;
    return `<h2>Take the code</h2><p class="lead">The whole simulation of this case in one Python file. It repeats the browser solver step by step, so the numbers should match.</p>
    <div class="row" style="margin-top:16px"><button type="button" class="b main" data-a="copy">Copy Python code</button>${self ? '<button type="button" class="b main" data-a="py">Download .py</button>' : ''}<button type="button" class="b" data-a="zip">Download everything (.zip)</button></div><p class="say" role="status" id="saved">${saveMsg || 'The zip holds bro_cfd.py, the browser solver and this case.'}</p>
    <h3>How to run it</h3><p>Install Python, then <code>pip install numpy scipy matplotlib</code> and <code>python bro_cfd.py</code>. It prints its progress, saves a picture and keeps all fields in an .npz file.</p>
    <h3>Try changing</h3><ol class="steps"><li><b>BLEND = 1.0</b>Full upwind. See how much sharp detail it smears.</li><li><b>CELL, half the size</b>A mesh study. Does the drag still move?</li><li><b>momentum()</b>Delete the convection part and you have Stokes flow.</li><li><b>CFL = 2.0</b>Break the stability limit on purpose and watch it blow up.</li></ol>
    <h3>bro_cfd.py</h3><pre tabindex="0" id="src"></pre>`;
  }
};
const off = () => window.BroMode === '3d'; let again = () => {};
function panel() {
  if (off()) return again();
  const f = document.activeElement?.id, b = $('body'), top = b.scrollTop; $('tabs').innerHTML = TABS.map(([k, n]) => `<button type="button" data-k="${k}" ${k === tab ? 'aria-current="step"' : ''}>${n}</button>`).join('');
  b.innerHTML = P[tab](); if (f && $(f) && b.contains($(f))) $(f).focus({ preventScroll: true }); b.scrollTop = top; heading();
  const i = TABS.findIndex(t => t[0] === tab); $('back').hidden = !i; $('next').hidden = tab === 'code'; $('next').textContent = tab === 'solve' ? (state === 'running' ? 'See results' : R && R.step ? 'See results' : 'Run the solver') : i < 6 ? `Next: ${TABS[i + 1][1].toLowerCase()}` : '';
  if (tab === 'solve') live(); if (tab === 'results' && R) { drawTerms(); drawLine(); } if (tab === 'code') $('src').innerHTML = code().split('\n').map(l => /^# -{10}/.test(l) ? `<span class="h">${esc(l.replace(/-{20,}/, '----'))}</span>` : esc(l).replace(/(^|\s{2,}|^\s*)(#.*)$/, '$1<span class="c">$2</span>')).join('\n');
  const t = $('tabs').querySelector('[aria-current]'), n = $('tabs'); if (t && n.scrollWidth > n.clientWidth) n.scrollLeft = t.offsetLeft - n.offsetLeft - 60;
}
function go(t) { if (draw) draw = null; tab = t; saveMsg = ''; panel(); $('body').scrollTop = 0; if (innerWidth < 900) scrollTo(0, 0); paint(); }
const code = () => makePython(S, C);

// ---------- numbers and plots ----------
function live() {
  if (!R) return; const el = $('liveN'); if (!el) return;
  el.innerHTML = stats([['Step', R.step.toLocaleString('en')], ['Time', sig(R.t) + ' s'], R.dt && ['Time step', sig(R.dt, 2) + ' s'], R.res != null && ['Residual', sig(R.res, 2)], C.eq !== 'heat' && ['Largest mass error', sig(R.div, 2) + ' 1/s']]); heading();
  const h = hist.filter(q => q.res > 0); if ($('resP')) plot($('resP'), [{ c: 'var(--ink)', p: h.map(q => [q.n, Math.log10(q.res)]) }], { log: true, x: 'step', mark: S.run.mode === 'steady' ? Math.log10(S.run.tol) : null });
  if ($('cdP')) { const z = hist.length > 60 ? hist.slice(Math.floor(hist.length * .06)) : hist; plot($('cdP'), [{ c: '#ff6f59', p: z.map(q => [q.t, q.cd]) }, { c: '#6f62d8', p: z.map(q => [q.t, q.cl]) }], { x: 's' }); }
}
const ticks = (a, b, n) => { const s = (b - a) / n, p = 10 ** Math.floor(Math.log10(s)), d = [1, 2, 5, 10].map(k => k * p).find(k => k >= s), o = []; for (let v = Math.ceil(a / d - 1e-9) * d; v <= b + d * 1e-9; v += d) o.push(Math.abs(v) < d * 1e-9 ? 0 : v); return o; };
function plot(el, ser, o = {}) {
  const w = el.clientWidth, h = el.clientHeight, all = ser.flatMap(s => s.p).filter(p => isFinite(p[0]) && isFinite(p[1])); if (all.length < 2 || !w) { el.innerHTML = ''; return; }
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity; for (const [x, y] of all) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); } if (o.mark != null) y0 = Math.min(y0, o.mark); if (y1 - y0 < 1e-12) { y0 -= .5; y1 += .5; } const pad = (y1 - y0) * .07; y0 -= pad; y1 += pad; if (x1 === x0) x1 = x0 + 1;
  const L = 52, B = 24, fx = x => L + (x - x0) / (x1 - x0) * (w - L - 10), fy = y => h - B - (y - y0) / (y1 - y0) * (h - B - 8), yt = o.log ? ticks(y0, y1, 4).filter(v => Math.abs(v - Math.round(v)) < 1e-6) : ticks(y0, y1, 4), xt = ticks(x0, x1, w > 500 ? 6 : 4);
  el.innerHTML = yt.map(v => `<path d="M${L} ${fy(v)}H${w - 10}" stroke="var(--line)"/><text x="${L - 7}" y="${fy(v) + 4}" text-anchor="end">${o.log ? '10<tspan dy="-5" font-size="10">' + Math.round(v) + '</tspan>' : sig(v)}</text>`).join('') + xt.map((v, i) => `<text x="${fx(v)}" y="${h - 5}" text-anchor="${fx(v) > w - 34 ? 'end' : 'middle'}">${sig(v)}${i === xt.length - 1 && o.x ? ' ' + o.x : ''}</text>`).join('') + (o.mark != null ? `<path d="M${L} ${fy(o.mark)}H${w - 10}" stroke="#ff6f59" stroke-width="2" stroke-dasharray="6 4"/>` : '') + ser.map(s => s.dots ? s.p.map(p => `<circle cx="${fx(p[0])}" cy="${fy(p[1])}" r="4.5" fill="${s.c}" stroke="var(--panel)" stroke-width="1.5"/>`).join('') : `<path d="M${s.p.filter(p => isFinite(p[1])).map(p => fx(p[0]).toFixed(1) + ' ' + fy(p[1]).toFixed(1)).join('L')}" fill="none" stroke="${s.c}" stroke-width="2.2" stroke-linejoin="round"/>`).join('');
}
function numbers() {
  const a = [], b = S.shapes.some(s => !s.fluid), v = values('speed'); let m = 0; for (let k = 0; k < v.length; k++) if (!M.solid[k]) m = Math.max(m, v[k]);
  if (C.eq !== 'heat') a.push(['Highest speed', sig(m) + ' m/s']); const q = .5 * C.rho * C.Uref ** 2 * C.Lref;
  if (b && C.eq !== 'heat') { let cd = R.force.X / q, cl = R.force.Y / q, st = 0, avg = '';
    const h = hist.filter(x => x.t > R.t * .6); if (h.length > 40 && S.run.mode === 'transient') { const me = h.reduce((s, x) => s + x.cl, 0) / h.length, amp = Math.max(...h.map(x => Math.abs(x.cl - me))), z = []; h.forEach((x, i) => { if (i && h[i - 1].cl < me && x.cl >= me) z.push(x.t); }); if (z.length > 2 && amp > .02) { st = (z.length - 1) / (z.at(-1) - z[0]) * C.Lref / C.Uref; const w = h.filter(x => x.t >= z[0] && x.t <= z.at(-1)); cd = w.reduce((s, x) => s + x.cd, 0) / w.length; cl = amp; avg = ', average'; } }
    a.push([`Drag coefficient${avg}`, sig(cd)], [st ? 'Lift swing, plus or minus' : 'Lift coefficient', sig(Math.abs(cl) < 1e-6 ? 0 : cl)]); if (st) a.push(['Strouhal number', sig(st)]); a.push(['Drag per metre depth', sig(R.force.X) + ' N']); }
  if (C.bc.L.type === 'inlet' && C.bc.R.type === 'outlet' && C.eq !== 'heat') { let s = 0, n = 0; for (let j = 0; j < M.ny; j++) if (!M.solid[j]) { s += R.p[j] * M.dy[j]; n += M.dy[j]; } a.push(['Pressure drop', sig(s / n) + ' Pa']); }
  if (C.energy && R.heat) { const h = R.heat; if (S.shapes.some(s => s.T != null)) { a.push(['Heat from shapes', sig(h.body) + ' W/m']); if (C.eq !== 'heat' && S.shapes.length === 1 && !S.shapes[0].fluid) { const l = Geo.loops(S.shapes[0])[0], per = l.reduce((s, p, i) => s + Math.hypot(p[0] - l[(i + 1) % l.length][0], p[1] - l[(i + 1) % l.length][1]), 0), in0 = C.T0; if (S.shapes[0].T !== in0) a.push(['Nusselt number', sig(h.body / per * C.Lref / (C.k * (S.shapes[0].T - in0)))]); } } for (const k of 'LRBT') if (C.bc[k].T != null && C.bc[k].type !== 'inlet') a.push([`Heat from ${SIDES[k].toLowerCase()}`, sig(h[k]) + ' W/m']); if (C.buoy && C.bc.L.T != null && C.bc.R.T != null && !S.shapes.length && C.bc.L.T !== C.bc.R.T) a.push(['Nusselt number', sig(h.L / (C.k * (C.bc.L.T - C.bc.R.T) * S.H / S.W))]); }
  return stats(a);
}
function drawTerms() {
  const el = $('terms'); if (!el) return; if (!spot) { el.innerHTML = '<p class="say" style="margin:0">Tap any cell on the picture to see the numbers in it and how its equation balances.</p>'; return; }
  const { i, j } = spot, k = i * M.ny + j, s = M.solid[k];
  let t = s ? '<p class="say">This cell is solid, so nothing is solved here.</p>' : stats([C.eq !== 'heat' && ['Velocity', `${sig(R.uc[k])}, ${sig(R.vc[k])}`], C.eq !== 'heat' && ['Pressure', sig(R.p[k]) + ' Pa'], C.energy && ['Temperature', sig(R.T[k]) + ' °C']]);
  for (const [d, n] of [['x', 'Forces along x, per kg'], ['y', 'Forces along y, per kg']]) { const q = terms?.[d]; if (!q || s) continue; const rows = [['Convection', q.conv, '#6f62d8'], ['Viscosity', q.visc, '#2c9c8a'], ['Pressure', q.pres, '#ff6f59'], C.buoy && ['Buoyancy', q.buoy, '#e0a100'], ['Sum', q.conv + q.visc + q.pres + q.buoy, 'var(--ink)']].filter(Boolean), m = Math.max(...rows.map(r => Math.abs(r[1]))) || 1; t += `<p class="lab" style="margin:16px 0 4px">${n} <small style="font-weight:400">(m/s²)</small></p>` + rows.map(([a, v, c]) => `<div class="term"><span>${a}</span><i style="--c:${c};--l:${v < 0 ? 50 + v / m * 50 : 50}%;--w:${Math.abs(v) / m * 50}%"></i><output>${sig(v)}</output></div>`).join(''); }
  el.innerHTML = `<p>Cell ${i + 1}, ${j + 1} at x = ${sig(M.xc[i])} m, y = ${sig(M.yc[j])} m</p>${t}${!s && terms?.x ? '<p class="lead" style="font-size:14px">The sum is how fast the velocity is changing. In a steady flow the terms cancel and it is close to zero.</p>' : ''}`;
}
const GHIA = { 100: [[0, 0], [.0547, -.03717], [.0625, -.04192], [.0703, -.04775], [.1016, -.06434], [.1719, -.1015], [.2813, -.15662], [.4531, -.2109], [.5, -.20581], [.6172, -.13641], [.7344, .00332], [.8516, .23151], [.9531, .68717], [.9609, .73722], [.9688, .78871], [.9766, .84123], [1, 1]], 1000: [[0, 0], [.0547, -.18109], [.0625, -.20196], [.0703, -.2222], [.1016, -.2973], [.1719, -.38289], [.2813, -.27805], [.4531, -.10648], [.5, -.0608], [.6172, .05702], [.7344, .18719], [.8516, .33304], [.9531, .46604], [.9609, .51117], [.9688, .57492], [.9766, .65928], [1, 1]] };
function reference() { // known answers, shown only when the case really is the textbook one
  const b = C.bc, re = C.rho * C.Uref * C.Lref / C.mu; if (S.shapes.length || C.eq !== 'ns' || C.buoy || show.dir !== 'y' || show.q !== 'u') return null;
  const G = GHIA[Math.round(re)]; if (G && Math.abs(S.W - S.H) < 1e-9 && 'LRB'.split('').every(k => b[k].type === 'wall' && !b[k].U) && b.T.type === 'wall' && b.T.U > 0 && Math.abs(show.at - .5) < .011) return ['Ghia et al., 1982', G.map(([y, u]) => [y * S.H, u * b.T.U])];
  if (b.L.type === 'inlet' && b.R.type === 'outlet' && b.T.type === 'wall' && b.B.type === 'wall' && !b.T.U && !b.B.U && show.at > .6) return ['Exact parabola, fully developed', Array.from({ length: 15 }, (_, i) => [i / 14 * S.H, 6 * b.L.U * i / 14 * (1 - i / 14)])];
  return null;
}
function drawLine() {
  const el = $('lineP'); if (!el || !R) return; if (!fieldsNow().includes(show.q)) show.q = fieldsNow()[0]; const f = values(show.q), v = show.dir === 'y', c = v ? M.yc : M.xc, at = show.at * (v ? S.W : S.H), pts = Array.from(c, s => { const x = v ? at : s, y = v ? s : at; return [s, hit(x, y) ? NaN : sample(f, x, y)]; }), r = reference();
  $('at-o').textContent = `${v ? 'x' : 'y'} = ${sig(at)} m`; $('refK').innerHTML = `<span><i style="background:var(--ink)"></i>${FIELDS[show.q][0]} (${FIELDS[show.q][1]})</span>${r ? `<span><i style="background:#ff6f59"></i>${r[0]}</span>` : ''}`;
  const runs = [[]]; for (const p of pts) isNaN(p[1]) ? runs.at(-1).length && runs.push([]) : runs.at(-1).push(p);
  plot(el, [...runs.filter(q => q.length > 1).map(p => ({ c: 'var(--ink)', p })), ...(r ? [{ c: '#ff6f59', p: r[1], dots: true }] : [])], { x: 'm' });
}

// ---------- files out ----------
function zipFile(files) { // a plain, uncompressed zip
  const E = new TextEncoder(), T = Array.from({ length: 256 }, (_, n) => { for (let k = 0; k < 8; k++) n = n & 1 ? 0xedb88320 ^ (n >>> 1) : n >>> 1; return n >>> 0; }), parts = [], dir = []; let off = 0;
  for (const [name, text] of files) { const n = E.encode(name), d = typeof text === 'string' ? E.encode(text) : text; let c = -1; for (const b of d) c = T[(c ^ b) & 255] ^ (c >>> 8); c = (c ^ -1) >>> 0;
    const h = (sig, len, ex) => { const b = new DataView(new ArrayBuffer(len)); let p = 0; b.setUint32(0, sig, true); p = 4; if (ex) { b.setUint16(4, 20, true); p = 6; } b.setUint16(p, 20, true); b.setUint16(p + 2, 0x800, true); b.setUint16(p + 8, 0x5c21, true); b.setUint32(p + 10, c, true); b.setUint32(p + 14, d.length, true); b.setUint32(p + 18, d.length, true); b.setUint16(p + 22, n.length, true); if (ex) b.setUint32(42, off, true); return new Uint8Array(b.buffer); };
    parts.push(h(0x04034b50, 30), n, d); dir.push(h(0x02014b50, 46, true), n); off += 30 + n.length + d.length; }
  const size = dir.reduce((a, b) => a + b.length, 0), e = new DataView(new ArrayBuffer(22)); e.setUint32(0, 0x06054b50, true); e.setUint16(8, files.length, true); e.setUint16(10, files.length, true); e.setUint32(12, size, true); e.setUint32(16, off, true); return new Blob([...parts, ...dir, e.buffer]);
}
async function save(filename, data) {
  try {
    if (dl) await dl.save({ filename, data }); else if (!window.claude) { const a = document.createElement('a'); a.href = URL.createObjectURL(data instanceof Blob ? data : new Blob([data])); a.download = filename; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 5000); }
    else throw { code: 'unavailable' }; saveMsg = `${esc(filename)} is ready.`;
  } catch (e) { saveMsg = e.code === 'declined' ? 'Download cancelled.' : e.code === 'rate_limited' ? 'A download is already waiting. Try again in a moment.' : 'Downloads are not available in this view. Open the page in a browser while signed in, or use Copy on the Code step.'; } panel();
}
const slug = () => S.name.toLowerCase().replace(/[^a-z0-9]+/g, '_').replace(/^_|_$/g, '') || 'case', num6 = a => Array.from(a, v => +v.toPrecision(7));
function vtk() { const { nx, ny, xe, ye, solid } = M, o = ['# vtk DataFile Version 3.0', 'Bro CFD', 'ASCII', 'DATASET RECTILINEAR_GRID', `DIMENSIONS ${nx + 1} ${ny + 1} 1`, `X_COORDINATES ${nx + 1} double`, num6(xe).join(' '), `Y_COORDINATES ${ny + 1} double`, num6(ye).join(' '), 'Z_COORDINATES 1 double', '0', `CELL_DATA ${nx * ny}`], each = f => { const l = []; for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) l.push(f(i * ny + j)); return l.join('\n'); }, n = v => +v.toPrecision(7); o.push('VECTORS velocity double', each(k => `${n(R.uc[k])} ${n(R.vc[k])} 0`)); for (const [a, f] of [['pressure', R.p], ['temperature', R.T], ['solid', solid]]) o.push(`SCALARS ${a} double 1`, 'LOOKUP_TABLE default', each(k => n(f[k]))); return o.join('\n') + '\n'; }

// ---------- actions ----------
function reslice() { const r = Geo.slice(solid3.t, solid3.axis, solid3.at); if (!r.loops.length) { uploadNote = 'This cut misses the model. Move the cut position or pick another direction.'; panel(); return; } uploadNote = told(solid3.name, r); change(() => { const s = S.shapes[sel], n = Geo.normal(r.loops); S.shapes[sel] = { ...s, loops: n.loops }; }); }
const told = (name, r) => `${esc(name)}: ${r.loops.length} closed outline${r.loops.length === 1 ? '' : 's'}.${r.open ? ` ${r.open} open piece${r.open === 1 ? ' was' : 's were'} closed or skipped.` : ''}`;
const ACT = {
  pick: v => { sel = +v; panel(); paint(); }, role: v => change(() => { S.shapes[sel].fluid = v === 'fluid'; }),
  add(v) { if (v === 'draw') { draw = []; view = { k: 1, x: 0, y: 0 }; panel(); paint(); if (innerWidth < 900) scrollTo(0, 0); return; } const d = +(Math.min(S.W, S.H) / 5).toPrecision(2), o = { kind: v, x: +(S.W * .35).toPrecision(3), y: +(S.H / 2).toPrecision(3), w: d }; if (v === 'rect') o.h = d; if (v === 'ellipse') { o.w = 2 * d; o.h = d; } if (v === 'naca') { o.code = '0012'; o.w = 2 * d; o.a = 5; } change(() => { S.shapes.push(Geo.shape(o)); sel = S.shapes.length - 1; }); },
  finish: closeDraw, unpoint: () => { draw.pop(); panel(); paint(); }, nodraw: () => { draw = null; panel(); paint(); },
  dup: () => change(() => { const s = copy(S.shapes[sel]); s.y = +(s.y + Math.min(S.H / 5, 2 * s.w)).toFixed(4); delete s.stl; S.shapes.push(s); sel = S.shapes.length - 1; }), del: () => { if (S.shapes[sel]) change(() => { S.shapes.splice(sel, 1); sel = Math.max(0, sel - 1); }); },
  case(v) { const c = Geo.CASES.find(q => q[0] === v); uploadNote = ''; view = { k: 1, x: 0, y: 0 }; sel = 0; change(s => { for (const k in s) delete s[k]; Object.assign(s, c[3](), { id: v, name: c[1] }); }); defaults(); $('body').scrollTop = 0; if (innerWidth < 900) scrollTo(0, 0); },
  axis: v => { solid3.axis = +v; reslice(); }, eq: v => change(() => { S.eq = v; }), blend: v => change(() => { S.run.blend = +v; }), mode: v => change(() => { S.run.mode = v; }),
  run: () => run('run'), pause: () => W?.postMessage({ do: 'pause' }), step1: () => run('step'), reset: () => { drop(); panel(); paint(); }, torun: () => { go('solve'); run('run'); },
  dir: v => { show.dir = v; panel(); paint(); }, savecase: () => save(slug() + '.json', JSON.stringify(S, null, 2)),
  png: () => { const was = dots; frame(performance.now()); dots = was; cv.toBlob(b => save(slug() + '.png', b)); },
  csv: () => { const r = ['x,y,solid,u,v,p' + (C.energy ? ',T' : '')]; for (let i = 0; i < M.nx; i++) for (let j = 0; j < M.ny; j++) { const k = i * M.ny + j; r.push([M.xc[i], M.yc[j], M.solid[k], R.uc[k], R.vc[k], R.p[k], ...(C.energy ? [R.T[k]] : [])].map(v => +v.toPrecision(7)).join()); } save(slug() + '.csv', r.join('\n')); },
  vtk: () => window.claude ? save(slug() + '_vtk.zip', zipFile([[slug() + '.vtk', vtk()]])) : save(slug() + '.vtk', vtk()),
  async copy() { try { await navigator.clipboard.writeText(code()); saveMsg = 'Copied. Paste it into any Python editor.'; } catch { saveMsg = 'Copying was blocked. Select the code below and copy it.'; const r = document.createRange(); r.selectNodeContents($('src')); getSelection().removeAllRanges(); getSelection().addRange(r); } $('saved').textContent = saveMsg; },
  py: () => save('bro_cfd.py', code()),
  async zip() { let js = '', geo = ''; try { js = await (await fetch('solver.js')).text(); geo = await (await fetch('geometry.js')).text(); } catch {} save(`bro_cfd_${slug()}.zip`, zipFile([['bro_cfd.py', code()], ['case.json', JSON.stringify(S, null, 2)], ...(js ? [['browser/solver.js', js], ['browser/geometry.js', geo]] : []), ['README.txt', 'Bro CFD\n\nbro_cfd.py   the full simulation of this case in Python\n             pip install numpy scipy matplotlib\n             python bro_cfd.py\ncase.json    open it again in Bro CFD: Geometry, Open case\nbrowser/     the solver that runs in the browser (same method)\n\nMIT licence: use it, change it, share it.\n']])); }
};
function defaults() { show.q = C.energy && (C.buoy || C.eq === 'heat') ? 'T' : 'u'; show.field = C.eq === 'heat' || C.energy ? 'T' : 'speed'; show.dir = C.eq === 'heat' || C.buoy ? 'x' : 'y'; show.at = S.id === 'channel' ? .9 : .5; field = null; }
$('tabs').addEventListener('click', e => { if (off()) return; const b = e.target.closest('button'); if (b) go(b.dataset.k); });
$('body').addEventListener('click', e => { if (off()) return; const b = e.target.closest('[data-a]'); if (b && !b.disabled) ACT[b.dataset.a](b.dataset.v); });
$('back').onclick = () => off() || go(TABS[TABS.findIndex(t => t[0] === tab) - 1][0]);
$('next').onclick = () => { if (off()) return; if (tab === 'solve' && !(R && R.step) && state !== 'running') return run('run'); go(TABS[TABS.findIndex(t => t[0] === tab) + 1][0]); };
$('body').addEventListener('input', e => { if (off()) return; const t = e.target;
  if (t.id === 'cells') $('cells-o').textContent = t.value; if (t.id === 'refine') $('refine-o').textContent = +t.value === 1 ? 'off' : t.value + '× smaller'; if (t.id === 'cut') $('cut-o').textContent = Math.round(t.value * 100) + '%';
  if (t.id === 'at') { show.at = +t.value; drawLine(); paint(); } });
$('body').addEventListener('change', e => off() || setTimeout(() => edit(e.target)));
function edit(t) {
  const p = t.dataset.p, v = t.value;
  if (p) { const path = p.split('.'), last = path.pop(), quiet = ['run.tol', 'run.tEnd', 'run.maxSteps'].includes(p);
    if (t.type === 'number') { const n = v.trim() === '' ? null : +v, none = last === 'T' || p === 'Lref', pos = ['W', 'H', 'w', 'h', 'rho', 'mu', 'k', 'cp', 'tol', 'tEnd', 'maxSteps', 'cfl', 'Lref'].includes(last); if (n === null ? !none : !isFinite(n) || pos && n <= 0 || last === 'cfl' && n > 5) { panel(); return; } change(s => { path.reduce((o, k) => o[k], s)[last] = last === 'maxSteps' ? Math.round(n) : n; }, quiet); if (quiet && state === 'limit' || quiet && state === 'done') { state = 'paused'; panel(); } }
    else change(s => { const o = path.reduce((o, k) => o[k], s); o[last] = v; if (last === 'type') { o.U = v === 'inlet' ? (o.U || 1) : 0; } }); return; }
  if (t.id === 'cells') change(() => { S.mesh.h = +(Math.max(S.W, S.H) / +v).toPrecision(6); }); if (t.id === 'refine') change(() => { S.mesh.refine = +v; }); if (t.id === 'cut') { solid3.at = +v; reslice(); }
  if (t.id === 're' && +v > 0) change(() => { S.fluid.mu = +(C.rho * C.Uref * C.Lref / +v).toPrecision(6); }); if (t.id === 'fluidpick' && FLUIDS[v]) change(() => { Object.assign(S.fluid, FLUIDS[v][1]); });
  if (t.id === 'code') { if (/^\d{4}$/.test(v) && +v.slice(2) > 0) change(() => { S.shapes[sel].code = v; }); else panel(); }
  if (t.id === 'fieldpick') { show.field = v; field = null; paint(); heading(); } if (t.id === 'qpick') { show.q = v; drawLine(); }
  if (t.dataset.t) { const k = t.dataset.t; if (k === 'energy' || k === 'buoy') change(() => { S[k] = t.checked; if (k === 'energy' && t.checked && !C.energy && S.shapes[0] && S.shapes.every(s => s.T == null)) S.shapes[0].T = 1; }); else if (k === 'walls') change(() => { S.mesh.walls = t.checked; }); else { show[k] = t.checked; field = null; paint(); } }
  if (t.id === 'file' && t.files[0]) upload(t.files[0]); if (t.id === 'open' && t.files[0]) open(t.files[0]);
}
async function upload(f) {
  const ext = f.name.split('.').pop().toLowerCase();
  try {
    if (f.size > 40e6) throw Error('This file is over 40 MB. Export a simpler version.'); let r, t = null;
    if (ext === 'stl') { t = Geo.stl(await f.arrayBuffer()); if (t.length < 9) throw Error('No triangles found in this STL.'); r = Geo.slice(t, 2, .5); if (!r.loops.length) r = { loops: [], open: 0 }; } else { const s = await f.text(); r = ext === 'dxf' ? Geo.dxf(s) : ext === 'svg' ? Geo.svg(s) : Geo.points(s); }
    r.loops = r.loops.filter(l => { const b = Geo.box([l]); return b.w > 0 && b.h > 0; }); if (!r.loops.length) throw Error('No closed outline found. Bro CFD needs a closed 2D shape made of lines, arcs, polylines or curves.');
    solid3 = t && { t, axis: 2, at: .5, name: f.name }; const n = Geo.normal(r.loops), b = Geo.box(n.loops), size = +(Math.min(S.W * .25, S.H * .35 / (b.h || 1))).toPrecision(2); uploadNote = told(f.name, r) + ` Scaled to ${size} m wide. Set the real width above.`;
    change(() => { S.shapes.push(Geo.shape({ ...n, x: +(S.W * .35).toPrecision(3), y: +(S.H / 2).toPrecision(3), w: size, label: f.name.slice(0, 40), ...(t ? { stl: true } : {}) })); sel = S.shapes.length - 1; });
  } catch (x) { uploadNote = esc(x.message || 'This file could not be read.'); panel(); }
}
async function open(f) { try { const s = JSON.parse(await f.text()); for (const k of ['bc', 'run', 'mesh', 'fluid', 'shapes']) if (!s[k]) throw 0; Geo.compile(s); sel = 0; saveMsg = ''; change(o => { for (const k in o) delete o[k]; Object.assign(o, s); }); defaults(); } catch { saveMsg = 'This is not a Bro CFD case file.'; panel(); } }

const size = new ResizeObserver(() => { paint(); if (tab === 'solve') live(); if (tab === 'results') drawLine(); }); size.observe($('stage'));
const theme = new MutationObserver(paint); theme.observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] }); matchMedia('(prefers-color-scheme:dark)').addEventListener('change', paint);
// Everything the 3D mode reuses.
window.BroKit = { $, esc, sig, num, range, seg, tick, sel1, stats, plot, zipFile, save, FLUIDS, EQS, ENERGY, BUOY, MAPS, LUT, TABS, downloads: () => !!dl, say: () => saveMsg, quiet: () => { saveMsg = ''; }, take(src, panel3) { source = src; again = panel3; }, give() { source = () => S; $('undo').disabled = !undo.length; saveMsg = ''; panel(); paint(); } };
const hot = window.claude?.hot; hot?.snapshot?.(() => ({ S, tab, three: window.Bro3?.state() })); const begin = d => { if (d?.S?.bc) { S = d.S; tab = d.tab || tab; } if (S.name === 'My case') { const c = Geo.CASES.find(q => q[0] === S.id); if (c) S.name = c[1]; } compile(); defaults(); panel(); paint(); let m = null; try { m = localStorage.getItem('bro-cfd-mode'); } catch {} window.Bro3?.boot(d?.three, d?.three ? d.three.on : m === '3d'); };
addEventListener('load', () => hot?.ready ? hot.ready(begin) : begin(hot?.data));
}
