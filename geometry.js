// Shapes, ready-made cases, file import, and the step that turns a case into solver input. MIT licence.
'use strict';
const Geo = (() => {
  const rot = (pts, x, y, deg) => { const a = deg * Math.PI / 180, c = Math.cos(a), s = Math.sin(a); return pts.map(([p, q]) => [x + p * c - q * s, y + p * s + q * c]); };
  const ellipse = (x, y, w, h, a) => rot(Array.from({ length: 96 }, (_, k) => [w / 2 * Math.cos(2 * Math.PI * k / 96), h / 2 * Math.sin(2 * Math.PI * k / 96)]), x, y, a);
  const rect = (x, y, w, h, a) => rot([[-w / 2, -h / 2], [w / 2, -h / 2], [w / 2, h / 2], [-w / 2, h / 2]], x, y, a);
  // NACA 4-digit section, quarter chord at (x, y). Positive angle lifts the nose.
  const naca = (code, x, y, c, a) => {
    const m = +code[0] / 100, p = +code[1] / 10, t = +code.slice(2) / 100, up = [], lo = [];
    for (let k = 0; k <= 60; k++) {
      const s = (1 - Math.cos(Math.PI * k / 60)) / 2, h = 5 * t * (0.2969 * Math.sqrt(s) - 0.126 * s - 0.3516 * s * s + 0.2843 * s ** 3 - 0.1036 * s ** 4);
      const z = !m || !p ? 0 : s < p ? m / (p * p) * (2 * p * s - s * s) : m / ((1 - p) ** 2) * (1 - 2 * p + 2 * p * s - s * s);
      up.push([(s - 0.25) * c, (z + h) * c]); lo.push([(s - 0.25) * c, (z - h) * c]);
    }
    return rot(up.concat(lo.reverse().slice(1, -1)), x, y, -a);
  };
  const loops = s => s.kind === 'circle' ? [ellipse(s.x, s.y, s.w, s.w, 0)] : s.kind === 'ellipse' ? [ellipse(s.x, s.y, s.w, s.h, s.a)] : s.kind === 'rect' ? [rect(s.x, s.y, s.w, s.h, s.a)] : s.kind === 'naca' ? [naca(s.code, s.x, s.y, s.w, s.a)]
    : s.loops.map(l => rot(l.map(([p, q]) => [p * s.w, q * s.w]), s.x, s.y, s.a));
  const box = ls => { let a = Infinity, b = -Infinity, c = Infinity, d = -Infinity; for (const l of ls) for (const [x, y] of l) { a = Math.min(a, x); b = Math.max(b, x); c = Math.min(c, y); d = Math.max(d, y); } return { x0: a, x1: b, y0: c, y1: d, w: b - a, h: d - c }; };
  const r6 = v => Math.round(v * 1e6) / 1e6;
  // Any outline to a shape of width 1 around its own centre, plus where it was.
  const normal = ls => { const b = box(ls), k = b.w || b.h || 1, x = (b.x0 + b.x1) / 2, y = (b.y0 + b.y1) / 2; return { kind: 'poly', loops: ls.map(l => l.map(([p, q]) => [r6((p - x) / k), r6((q - y) / k)])), x: r6(x), y: r6(y), w: r6(k), a: 0 }; };

  // ---------- cases ----------
  const wall = (U = 0, T = null) => ({ type: 'wall', U, profile: 'uniform', T }), inlet = (U = 1, profile = 'uniform', T = 0) => ({ type: 'inlet', U, profile, T });
  const outlet = () => ({ type: 'outlet', U: 1, profile: 'uniform', T: 0 }), slip = () => ({ type: 'slip', U: 0, profile: 'uniform', T: null });
  const shape = o => ({ a: 0, fluid: false, T: null, ...o });
  const blank = o => ({ name: 'My case', W: 10, H: 5, shapes: [], mesh: { h: 0.2, refine: 1, walls: false }, eq: 'ns', energy: false, buoy: false, fluid: { rho: 1, mu: 0.01, k: 0.014, cp: 1, beta: 0.1, g: 9.81 }, bc: { L: inlet(), R: outlet(), B: slip(), T: slip() }, run: { mode: 'steady', tol: 1e-3, tEnd: 100, maxSteps: 40000, blend: 0.1, cfl: 0.8 }, Lref: null, ...o });
  const bump = top => { const l = []; for (let k = 0; k <= 40; k++) { const s = k / 40; l.push([2 + 4 * s, (top ? 2 : 0) + (top ? -1 : 1) * 0.28 * (1 - Math.cos(2 * Math.PI * s))]); } return [l.concat([[6, top ? 2.2 : -0.2], [2, top ? 2.2 : -0.2]])]; };
  const car = [[[0, .28], [.04, .5], [.35, .62], [1.15, .72], [1.65, 1.08], [1.95, 1.17], [2.6, 1.16], [3.1, 1.0], [3.65, .8], [3.95, .76], [4, .5], [3.96, .3], [3.55, .22], [.45, .2]]];
  const CASES = [
    ['cylinder', 'Flow past a cylinder', 'Vortices peel off one side, then the other', () => blank({ W: 16, H: 8, shapes: [shape({ kind: 'circle', x: 4, y: 4, w: 1 })], mesh: { h: 0.25, refine: 4, walls: false }, run: { ...blank().run, mode: 'transient', tEnd: 80 } })],
    ['cavity', 'Lid-driven cavity', 'The classic first test of any CFD code', () => blank({ W: 1, H: 1, mesh: { h: 1 / 40, refine: 1, walls: false }, bc: { L: wall(), R: wall(), B: wall(), T: wall(1) }, run: { ...blank().run, blend: 0 } })],
    ['channel', 'Channel flow', 'Flat inlet grows into a parabola', () => blank({ W: 6, H: 1, mesh: { h: 0.05, refine: 1, walls: false }, fluid: { ...blank().fluid, mu: 0.05 }, bc: { L: inlet(), R: outlet(), B: wall(), T: wall() }, run: { ...blank().run, blend: 0 } })],
    ['step', 'Backward-facing step', 'Flow separates and reattaches', () => blank({ W: 10, H: 1, shapes: [shape({ kind: 'rect', x: 0.9, y: 0.24, w: 2.2, h: 0.52 })], mesh: { h: 0.05, refine: 1, walls: false }, bc: { L: inlet(1, 'parabolic'), R: outlet(), B: wall(), T: wall() }, Lref: 1 })],
    ['airfoil', 'Airfoil', 'NACA 2412 at 8 degrees', () => blank({ W: 8, H: 5, shapes: [shape({ kind: 'naca', code: '2412', x: 2.5, y: 2.5, w: 1, a: 8 })], mesh: { h: 0.16, refine: 6, walls: false }, fluid: { ...blank().fluid, mu: 0.002 }, run: { ...blank().run, mode: 'transient', tEnd: 20 } })],
    ['car', 'Car on a moving road', 'Side view with a rolling ground', () => blank({ W: 14, H: 5, shapes: [shape({ ...normal(car.map(l => l.map(([x, y]) => [x + 3, y]))), label: 'Car' })], mesh: { h: 0.2, refine: 4, walls: false }, fluid: { ...blank().fluid, mu: 0.005 }, bc: { L: inlet(), R: outlet(), B: wall(1), T: slip() }, run: { ...blank().run, mode: 'transient', tEnd: 40 } })],
    ['nozzle', 'Venturi', 'Speed rises and pressure drops at the throat', () => blank({ W: 9, H: 2, shapes: [shape({ ...normal(bump(false)), label: 'Lower bump' }), shape({ ...normal(bump(true)), label: 'Upper bump' })], mesh: { h: 0.08, refine: 1, walls: false }, fluid: { ...blank().fluid, mu: 0.02 }, bc: { L: inlet(1, 'parabolic'), R: outlet(), B: wall(), T: wall() }, Lref: 2 })],
    ['hotcyl', 'Heated cylinder', 'Cool stream carries heat away', () => blank({ W: 14, H: 8, shapes: [shape({ kind: 'circle', x: 4, y: 4, w: 1, T: 1 })], mesh: { h: 0.25, refine: 4, walls: false }, energy: true, fluid: { ...blank().fluid, mu: 0.025, k: 0.035 } })],
    ['tubes', 'Hot tube bank', 'Heat exchanger: each row sits in the last one\'s wake', () => { const t = []; for (let i = 0; i < 4; i++) for (let j = 0; j < (i % 2 ? 2 : 3); j++) t.push(shape({ kind: 'circle', x: 3 + i * 1.7, y: i % 2 ? 2 + 2 * j : 1 + 2 * j, w: 0.9, T: 80, label: 'Tube ' + (t.length + 1) })); return blank({ W: 15, H: 6, shapes: t, mesh: { h: 0.14, refine: 1.8, walls: false }, energy: true, fluid: { ...blank().fluid, mu: 0.01, k: 0.014 }, bc: { ...blank().bc, L: inlet(1, 'uniform', 20) }, run: { ...blank().run, mode: 'transient', tEnd: 30 }, Lref: 0.9 }); }],
    ['tandem', 'Two cylinders in line', 'The second one is shaken by the first one\'s wake', () => blank({ W: 18, H: 8, shapes: [shape({ kind: 'circle', x: 4, y: 4, w: 1 }), shape({ kind: 'circle', x: 8.5, y: 4, w: 1 })], mesh: { h: 0.25, refine: 4, walls: false }, fluid: { ...blank().fluid, mu: 0.0067 }, run: { ...blank().run, mode: 'transient', tEnd: 80 }, Lref: 1 })],
    ['natural', 'Natural convection', 'Hot wall, cold wall, gravity does the rest', () => blank({ W: 1, H: 1, mesh: { h: 1 / 32, refine: 2, walls: true }, energy: true, buoy: true, fluid: { rho: 1, mu: 0.0084261, k: 0.0118678, cp: 1, beta: 0.1019368, g: 9.81 }, bc: { L: wall(0, 1), R: wall(0, 0), B: wall(), T: wall() }, run: { ...blank().run, blend: 0 } })],
    ['plate', 'Heat conduction', 'A hot pipe through a solid plate', () => blank({ W: 2, H: 1, shapes: [shape({ kind: 'circle', x: 0.7, y: 0.5, w: 0.3, T: 100 })], mesh: { h: 1 / 40, refine: 1, walls: false }, eq: 'heat', energy: true, fluid: { rho: 1, mu: 0.01, k: 1, cp: 1, beta: 0.1, g: 9.81 }, bc: { L: wall(0, 20), R: wall(0, 20), B: wall(0, 20), T: wall() }, run: { ...blank().run, tol: 1e-4 } })],
    ['blank', 'Empty wind tunnel', 'Start from nothing and add your shapes', () => blank({})]
  ];

  // ---------- case -> solver input ----------
  function compile(s) {
    const shapes = s.shapes.map(q => ({ loops: loops(q), fluid: !!q.fluid, T: s.energy ? q.T : null })), f = s.fluid, en = s.energy || s.eq === 'heat', flow = s.eq !== 'heat';
    const bodies = shapes.filter(q => !q.fluid), bb = bodies.length ? box(bodies.flatMap(q => q.loops)) : null, foil = s.shapes.find(q => q.kind === 'naca' && !q.fluid);
    const clip = (a, b, m) => Math.max(1e-9, Math.min(b, m) - Math.max(a, 0));
    const autoL = foil ? foil.w : bb ? Math.min(clip(bb.x0, bb.x1, s.W) > 0 ? clip(bb.y0, bb.y1, s.H) : 1, 1e9) : s.H, Lref = s.Lref || autoL;
    const buoy = flow && s.buoy && en && s.eq !== 'ideal', bc = {}, Ts = [], U = [];
    for (const k of 'LRBT') { const b = s.bc[k], type = !flow ? 'wall' : s.eq === 'ideal' && b.type === 'wall' ? 'slip' : b.type; bc[k] = { type, U: flow && (type === 'inlet' || type === 'wall') ? b.U : 0, profile: b.profile, T: en ? (type === 'outlet' ? null : type === 'inlet' ? b.T ?? 0 : b.T) : null }; if (bc[k].T != null) Ts.push(bc[k].T); U.push(Math.abs(bc[k].U)); }
    for (const q of shapes) if (en && q.T != null) Ts.push(q.T);
    const hi = Math.max(...Ts), lo = Math.min(...Ts), dT = hi > lo ? hi - lo : 1, inT = ['L', 'R', 'B', 'T'].map(k => bc[k]).find(b => b.type === 'inlet');
    const T0 = !en || !Ts.length ? 0 : inT ? inT.T : (hi + lo) / 2;
    let Uref = Math.max(...U); if (buoy) Uref = Math.max(Uref, Math.sqrt(Math.abs(f.g * f.beta * dT * Lref))); if (!(Uref > 0)) Uref = 1;
    const al = f.k / (f.rho * f.cp), focusX = [], focusY = [];
    if (s.mesh.refine > 1) { for (const q of bodies) { const b = box(q.loops); focusX.push([b.x0, b.x1]); focusY.push([b.y0, b.y1]); } if (s.mesh.walls) { for (const [k, F, x] of [['L', focusX, 0], ['R', focusX, s.W], ['B', focusY, 0], ['T', focusY, s.H]]) if (s.bc[k].type === 'wall') F.push([x, x]); } }
    return { W: s.W, H: s.H, h: s.mesh.h, refine: s.mesh.refine, focusX, focusY, shapes, eq: s.eq, energy: en, buoy, ...f, Tref: T0, T0, bc, blend: s.run.blend, cfl: s.run.cfl, kick: s.run.mode === 'transient' && s.eq === 'ns' && !buoy ? 0.1 : 0, mode: s.run.mode, tol: s.run.tol, tEnd: s.run.tEnd, maxSteps: s.run.maxSteps, Uref, Lref, dT, autoL, tref: flow ? Lref / Uref : Lref * Lref / al };
  }

  // ---------- import ----------
  const thin = l => { const o = l.filter((p, i) => { const q = l[(i + l.length - 1) % l.length]; return Math.hypot(p[0] - q[0], p[1] - q[1]) > 1e-9; }), k = Math.ceil(o.length / 500); return k > 1 ? o.filter((_, i) => i % k === 0) : o; };
  function chain(segs) { // join loose pieces end to end into closed outlines
    const b = box(segs), tol = Math.hypot(b.w, b.h) * 1e-4, near = (p, q) => Math.abs(p[0] - q[0]) < tol && Math.abs(p[1] - q[1]) < tol, left = segs.slice(), out = []; let open = 0;
    while (left.length) {
      let l = left.pop().slice(), hit = true;
      while (hit && !(l.length > 2 && near(l[0], l.at(-1)))) { hit = false; const e = l.at(-1); for (let i = 0; i < left.length; i++) { const s = left[i]; if (near(s[0], e) || near(s.at(-1), e)) { l = l.concat((near(s[0], e) ? s : s.slice().reverse()).slice(1)); left.splice(i, 1); hit = true; break; } } if (!hit && !l.turned) { l = l.reverse(); l.turned = true; hit = true; } }
      if (l.length < 3) { open++; continue; } if (near(l[0], l.at(-1))) l = l.slice(0, -1); else open++;
      if (l.length > 2) out.push(thin(l));
    }
    return { loops: out, open };
  }
  const arc = (x, y, r, a, b) => { if (b <= a) b += 2 * Math.PI; const n = Math.max(6, Math.ceil((b - a) * 16)); return Array.from({ length: n + 1 }, (_, k) => [x + r * Math.cos(a + (b - a) * k / n), y + r * Math.sin(a + (b - a) * k / n)]); };
  function dxf(text) {
    const L = text.split(/\r?\n/), g = []; for (let i = 0; i + 1 < L.length; i += 2) g.push([+L[i], L[i + 1].trim()]);
    const a = g.findIndex(q => q[0] === 2 && q[1] === 'ENTITIES'), ents = []; let e = null;
    for (let i = Math.max(a, 0); i < g.length; i++) { const [c, v] = g[i]; if (c === 0) { if (v === 'ENDSEC' && a >= 0) break; e = { t: v, d: [] }; ents.push(e); } else if (e) e.d.push([c, +v]); }
    const segs = [], closed = []; let pl = null;
    const bulged = (v, shut) => { const o = [], n = v.length; for (let i = 0; i < (shut ? n : n - 1); i++) { const [x, y, b] = v[i], [X, Y] = v[(i + 1) % n]; o.push([x, y]); if (b) { const t = 4 * Math.atan(b), d = Math.hypot(X - x, Y - y), r = d / 2 / Math.sin(t / 2), m = Math.atan2(Y - y, X - x) + Math.PI / 2 - t / 2, cx = x + r * Math.cos(m), cy = y + r * Math.sin(m), s = Math.atan2(y - cy, x - cx), k = Math.max(4, Math.ceil(Math.abs(t) * 12)), R = Math.abs(r); for (let q = 1; q < k; q++) o.push([cx + R * Math.cos(s + t * q / k), cy + R * Math.sin(s + t * q / k)]); } } if (!shut) o.push(v[n - 1].slice(0, 2)); return o; };
    const put = (v, shut) => { if (v.length < 2) return; const p = bulged(v, shut); shut ? closed.push(thin(p)) : segs.push(p); };
    for (const { t, d } of ents) {
      const f = c => d.find(q => q[0] === c)?.[1] ?? 0;
      if (t === 'LINE') segs.push([[f(10), f(20)], [f(11), f(21)]]);
      else if (t === 'CIRCLE') closed.push(arc(f(10), f(20), f(40), 0, 2 * Math.PI).slice(0, -1));
      else if (t === 'ARC') segs.push(arc(f(10), f(20), f(40), f(50) * Math.PI / 180, f(51) * Math.PI / 180));
      else if (t === 'ELLIPSE') { const X = f(11), Y = f(21), r = f(40), s = f(41), z = f(42) || 2 * Math.PI, p = arc(0, 0, 1, s, z).map(([p, q]) => [f(10) + p * X - q * r * Y, f(20) + p * Y + q * r * X]); Math.abs(z - s - 2 * Math.PI) < 1e-6 ? closed.push(p.slice(0, -1)) : segs.push(p); }
      else if (t === 'LWPOLYLINE') { const v = []; for (const [c, x] of d) { if (c === 10) v.push([x, 0, 0]); else if (c === 20 && v.length) v.at(-1)[1] = x; else if (c === 42 && v.length) v.at(-1)[2] = x; } put(v, f(70) & 1); }
      else if (t === 'POLYLINE') pl = { v: [], s: f(70) & 1 }; else if (t === 'VERTEX' && pl) pl.v.push([f(10), f(20), f(42)]); else if (t === 'SEQEND' && pl) { put(pl.v, pl.s); pl = null; }
      else if (t === 'SPLINE') {
        const K = d.filter(q => q[0] === 40).map(q => q[1]), X = d.filter(q => q[0] === 10).map(q => q[1]), Y = d.filter(q => q[0] === 20).map(q => q[1]), n = f(71), o = []; if (X.length <= n || K.length < X.length + n + 1) continue;
        const M = Math.max(24, X.length * 8), A = K[n], B = K[X.length];
        for (let m = 0; m <= M; m++) { const u = Math.min(A + (B - A) * m / M, B - 1e-12 * (B - A)); let s = n; while (s < X.length - 1 && K[s + 1] <= u) s++; const q = []; for (let j = 0; j <= n; j++) q.push([X[s - n + j], Y[s - n + j]]); for (let r = 1; r <= n; r++) for (let j = n; j >= r; j--) { const z = K[j + 1 + s - r] - K[j + s - n], w = z ? (u - K[j + s - n]) / z : 0; q[j] = [q[j - 1][0] * (1 - w) + q[j][0] * w, q[j - 1][1] * (1 - w) + q[j][1] * w]; } o.push(q[n]); }
        segs.push(o);
      }
    }
    const c = segs.length ? chain(segs) : { loops: [], open: 0 }; return { loops: closed.concat(c.loops), open: c.open };
  }
  function stl(buf) { // triangles as a flat list of 9 numbers each
    const D = new DataView(buf), n = buf.byteLength > 84 ? D.getUint32(80, true) : 0;
    if (n && buf.byteLength >= 84 + 50 * n) { const t = new Float32Array(9 * n); for (let i = 0; i < n; i++) for (let k = 0; k < 9; k++) t[9 * i + k] = D.getFloat32(84 + 50 * i + 12 + 4 * k, true); return t; }
    const m = new TextDecoder().decode(buf).matchAll(/vertex\s+(\S+)\s+(\S+)\s+(\S+)/g), o = []; for (const q of m) o.push(+q[1], +q[2], +q[3]); return new Float32Array(o);
  }
  function slice(t, axis, frac) { // cut the solid with a plane; axis 0, 1, 2 = x, y, z
    let lo = Infinity, hi = -Infinity; for (let i = axis; i < t.length; i += 3) { lo = Math.min(lo, t[i]); hi = Math.max(hi, t[i]); }
    const c = lo + (hi - lo) * frac + (hi - lo) * 1.234e-5, [a, b] = [[1, 2], [0, 2], [0, 1]][axis], segs = [];
    for (let i = 0; i < t.length; i += 9) { const p = []; for (let k = 0; k < 3; k++) { const s = i + 3 * k, e = i + 3 * ((k + 1) % 3), u = t[s + axis] - c, v = t[e + axis] - c; if (u * v < 0) { const w = u / (u - v); p.push([t[s + a] + w * (t[e + a] - t[s + a]), t[s + b] + w * (t[e + b] - t[s + b])]); } } if (p.length === 2 && Math.hypot(p[0][0] - p[1][0], p[0][1] - p[1][1]) > 0) segs.push(p); }
    return segs.length ? chain(segs) : { loops: [], open: 0 };
  }
  function points(text) { // x y on each line; a blank line starts a new block; airfoil .dat files work
    const blocks = [[]]; for (const l of text.split(/\r?\n/)) { const m = l.trim().split(/[\s,;]+/).map(Number); if (m.length >= 2 && isFinite(m[0]) && isFinite(m[1]) && l.trim()) blocks.at(-1).push([m[0], m[1]]); else if (!l.trim() && blocks.at(-1).length) blocks.push([]); }
    let b = blocks.filter(q => q.length); if (b.length === 3 && b[0].length === 1) b = b.slice(1); else if (b.length && b[0].length > 2 && b[0][0][0] > 1.5 && b[0][1][0] <= 1) b[0] = b[0].slice(1);
    if (b.length === 2 && Math.hypot(b[0][0][0] - b[1][0][0], b[0][0][1] - b[1][0][1]) < 0.02 && b[0][0][0] < 0.1) b = [b[0].slice().reverse().concat(b[1].slice(1))]; // Lednicer: upper then lower surface
    return { loops: b.filter(q => q.length > 2).map(thin), open: 0 };
  }
  function svg(text) {
    const doc = new DOMParser().parseFromString(text, 'image/svg+xml').documentElement; if (doc.nodeName !== 'svg') throw Error('This is not an SVG file.');
    const host = document.createElementNS('http://www.w3.org/2000/svg', 'svg'); host.style.cssText = 'position:absolute;width:0;height:0;visibility:hidden'; document.body.append(host); const out = [];
    const NS = host.namespaceURI, OK = ['path', 'circle', 'ellipse', 'rect', 'polygon', 'polyline'];
    const copy = (n, into) => { for (const e of n.children) { if (['g', 'svg'].includes(e.localName) || OK.includes(e.localName)) { const c = document.createElementNS(NS, e.localName === 'svg' ? 'g' : e.localName); for (const a of ['d', 'points', 'x', 'y', 'width', 'height', 'cx', 'cy', 'r', 'rx', 'ry', 'transform']) if (e.hasAttribute(a) && !(e.localName === 'svg')) c.setAttribute(a, e.getAttribute(a)); into.append(c); copy(e, c); } } };
    copy(doc, host);
    for (const e of host.querySelectorAll(OK.join())) { const L = e.getTotalLength(); if (!(L > 0)) continue; const n = 600, m = e.getCTM(), base = host.getCTM?.() || null; let l = [], prev = null; for (let k = 0; k <= n; k++) { const q = e.getPointAtLength(L * k / n); if (prev && Math.hypot(q.x - prev.x, q.y - prev.y) > L / n * 1.6) { out.push(l); l = []; } prev = q; l.push(m ? [m.a * q.x + m.c * q.y + m.e, -(m.b * q.x + m.d * q.y + m.f)] : [q.x, -q.y]); } out.push(l); }
    host.remove(); return { loops: out.filter(l => l.length > 8).map(thin), open: 0 };
  }
  return { loops, box, normal, compile, CASES, blank, shape, wall, inlet, outlet, slip, dxf, stl, slice, points, svg, rot };
})();
if (typeof module !== 'undefined') module.exports = Geo;
