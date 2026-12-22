// Writes a stand-alone Python script for the current case. Same mesh, same equations, same order of steps as solver.js.
'use strict';
function makePython(s, c) { // s: the case as edited, c: the compiled solver input
  const n = v => v === null || v === undefined ? 'None' : Number.isInteger(v) ? v + (Math.abs(v) < 1e15 ? '.0' : '') : String(v), ls = a => '[' + a.map(([x, y]) => `(${n(x)}, ${n(y)})`).join(', ') + ']';
  const flow = c.eq !== 'heat', march = c.eq === 'ns' || c.eq === 'stokes', E = c.energy, ideal = c.eq === 'ideal';
  const name = { ns: 'Incompressible Navier-Stokes', stokes: 'Stokes (creeping flow, no convection)', ideal: 'Ideal flow (no viscosity)', heat: 'Heat conduction' }[c.eq] + (flow && E ? ' + energy' : '') + (c.buoy ? ' + Boussinesq buoyancy' : '');
  const shp = s.shapes.map((q, i) => {
    const t = `${q.fluid ? 'True' : 'False'}, ${n(c.shapes[i].T)}`;
    const g = q.kind === 'circle' ? `[ellipse(${n(q.x)}, ${n(q.y)}, ${n(q.w)}, ${n(q.w)}, 0.0)]` : q.kind === 'ellipse' ? `[ellipse(${[q.x, q.y, q.w, q.h, q.a].map(n).join(', ')})]` : q.kind === 'rect' ? `[rectangle(${[q.x, q.y, q.w, q.h, q.a].map(n).join(', ')})]` : q.kind === 'naca' ? `[naca("${q.code}", ${[q.x, q.y, q.w, q.a].map(n).join(', ')})]`
      : '[' + c.shapes[i].loops.map(l => '\n        np.array([' + l.map(p => `[${p[0]}, ${p[1]}]`).join(', ').replace(/((?:\[[^\]]*\], ){4})/g, '$1\n            ') + ']),').join('') + ']';
    return `    (${g}, ${t}),`;
  }).join('\n');
  const used = k => s.shapes.some(q => k.includes(q.kind));
  const bc = k => { const b = c.bc[k]; return `dict(type="${b.type}", U=${n(b.U)}, profile="${b.profile}", T=${n(b.T)})`; };
  const ghost = k => `ghost("${k}")`;
  return `"""
Bro CFD: ${s.name.replace(/["\\]/g, '')}
${name}, 2D, finite volume method on a staggered mesh.

This file does the same steps in the same order as the Bro CFD browser solver.
Install:  pip install numpy scipy matplotlib
Run:      python bro_cfd.py

MIT licence: use it, change it, share it.
"""
import numpy as np
import matplotlib.pyplot as plt
${flow ? 'import scipy.sparse as sp\nfrom scipy.sparse.linalg import splu\nfrom scipy.ndimage import label\n' : ''}
# ---------------------------------------------------------------- 1. THE CASE
W, H = ${n(c.W)}, ${n(c.H)}            # size of the domain (m)
CELL = ${n(c.h)}                 # cell size far from the body (m)
REFINE = ${n(c.refine)}               # cells are this many times smaller in the focus intervals
FOCUS_X = ${ls(c.focusX)}
FOCUS_Y = ${ls(c.focusY)}

RHO = ${n(c.rho)}                  # density (kg/m3)
${flow && !ideal ? `MU = ${n(c.mu)}                  # dynamic viscosity (Pa s)
NU = MU / RHO              # kinematic viscosity (m2/s)\n` : ''}${E ? `K, CP = ${n(c.k)}, ${n(c.cp)}         # conductivity (W/m K), specific heat (J/kg K)
ALPHA = K / (RHO * CP)     # thermal diffusivity (m2/s)
T0 = ${n(c.T0)}                   # starting temperature\n` : ''}${c.buoy ? `G, BETA, TREF = ${n(c.g)}, ${n(c.beta)}, ${n(c.Tref)}   # gravity, thermal expansion, reference temperature\n` : ''}
# The four sides: L = left, R = right, B = bottom, T = top.
# U is the inflow speed (inlet) or the sliding speed (wall). T=None means insulated.
SIDE = dict(
    L=${bc('L')},
    R=${bc('R')},
    B=${bc('B')},
    T=${bc('T')},
)

BLEND = ${n(c.blend)}                # 0 = central differences (accurate), 1 = upwind (stable, smears)
CFL = ${n(c.cfl)}                  # safety factor on the time step
U_REF, L_REF = ${n(c.Uref)}, ${n(c.Lref)}    # used for the residual and the coefficients
T_REF = ${n(c.tref)}                # time scale
DT_REF = ${n(c.dT)}               # temperature scale
MAX_STEPS = ${c.maxSteps}
${c.mode === 'steady' ? `TOL = ${n(c.tol)}                # stop when the residual falls below this` : `T_END = ${n(c.tEnd)}               # stop at this time (s)`}


# ---------------------------------------------------------------- 2. GEOMETRY
def place(x, y, cx, cy, deg):
    """Rotate points by deg, then move them to (cx, cy)."""
    a = np.radians(deg)
    return np.column_stack([cx + x * np.cos(a) - y * np.sin(a), cy + x * np.sin(a) + y * np.cos(a)])
${used(['circle', 'ellipse']) ? `
def ellipse(cx, cy, w, h, deg):
    t = 2 * np.pi * np.arange(96) / 96
    return place(w / 2 * np.cos(t), h / 2 * np.sin(t), cx, cy, deg)
` : ''}${used(['rect']) ? `
def rectangle(cx, cy, w, h, deg):
    return place(np.array([-w, w, w, -w]) / 2, np.array([-h, -h, h, h]) / 2, cx, cy, deg)
` : ''}${used(['naca']) ? `
def naca(code, cx, cy, chord, deg):
    """NACA 4-digit airfoil with its quarter chord at (cx, cy)."""
    m, p, t = int(code[0]) / 100, int(code[1]) / 10, int(code[2:]) / 100
    s = (1 - np.cos(np.pi * np.arange(61) / 60)) / 2
    half = 5 * t * (0.2969 * np.sqrt(s) - 0.126 * s - 0.3516 * s**2 + 0.2843 * s**3 - 0.1036 * s**4)
    camber = np.zeros_like(s)
    if m and p:
        camber = np.where(s < p, m / p**2 * (2 * p * s - s**2), m / (1 - p)**2 * (1 - 2 * p + 2 * p * s - s**2))
    x = np.concatenate([s, s[::-1][1:-1]]) - 0.25
    y = np.concatenate([camber + half, (camber - half)[::-1][1:-1]])
    return place(x * chord, y * chord, cx, cy, -deg)
` : ''}
# Each entry: (outlines, is the inside fluid?, wall temperature or None)
SHAPES = [
${shp}
]

def inside(outlines, x, y):
    """Even-odd rule: a ray to the right crosses the outline an odd number of times."""
    c = np.zeros(np.broadcast(x, y).shape, bool)
    for q in outlines:
        for (xi, yi), (xk, yk) in zip(q, np.roll(q, 1, axis=0)):
            if yi != yk:
                c ^= ((yi > y) != (yk > y)) & (x < (xk - xi) * (y - yi) / (yk - yi) + xi)
    return c


# ---------------------------------------------------------------- 3. MESH
def grid_1d(length, focus):
    """Cell edges along one direction. Size grows by 15% of the distance from the focus intervals."""
    M = 2000
    x = (np.arange(M) + 0.5) * length / M
    d = np.full(M, np.inf)
    for a, b in focus:
        d = np.minimum(d, np.maximum(np.maximum(a - x, x - b), 0))
    size = np.minimum(CELL, CELL / REFINE + 0.15 * d)
    count = np.concatenate([[0], np.cumsum(length / M / size)])      # how many cells fit up to here
    n = max(4, int(np.floor(count[-1] + 0.5)))
    edges = np.interp(count[-1] * np.arange(n + 1) / n, count, np.arange(M + 1) * length / M)
    edges[-1] = length
    return edges

xe, ye = grid_1d(W, FOCUS_X), grid_1d(H, FOCUS_Y)
dx, dy = np.diff(xe), np.diff(ye)
xc, yc = (xe[1:] + xe[:-1]) / 2, (ye[1:] + ye[:-1]) / 2
nx, ny = len(dx), len(dy)
X, Y = np.meshgrid(xc, yc, indexing="ij")                            # arrays are indexed [i, j] = [x, y]

solid = np.zeros((nx, ny), bool)                                     # True where the cell is not fluid
Ts = np.full((nx, ny), np.nan)                                       # wall temperature, nan = insulated
ducts = [s for s in SHAPES if s[1]]
if ducts:
    solid = ~np.any([inside(s[0], X, Y) for s in ducts], axis=0)
    if ducts[0][2] is not None:
        Ts[solid] = ducts[0][2]
for outlines, is_fluid, temp in SHAPES:
    if not is_fluid:
        m = inside(outlines, X, Y)
        solid |= m
        Ts[m] = np.nan if temp is None else temp
fluid = ~solid
print(f"mesh: {nx} x {ny} = {nx * ny} cells, {fluid.sum()} fluid")

u = np.zeros((nx + 1, ny))       # x velocity on the vertical faces
v = np.zeros((nx, ny + 1))       # y velocity on the horizontal faces
p = np.zeros((nx, ny))           # pressure at the cell centres
${flow ? `open_u = fluid[:-1] & fluid[1:]          # inner faces with fluid on both sides
open_v = fluid[:, :-1] & fluid[:, 1:]


# ---------------------------------------------------------------- 4. BOUNDARY CONDITIONS
def inflow(name, is_fluid, edges, centres):
    """Speed into the domain along one side."""
    b = SIDE[name]
    if b["type"] != "inlet" or not is_fluid.any():
        return np.zeros(len(centres))
    k = np.flatnonzero(is_fluid)
    s = (centres - edges[k[0]]) / (edges[k[-1] + 1] - edges[k[0]])
    shape = 6 * s * (1 - s) if b["profile"] == "parabolic" else 1.0
    return np.where(is_fluid, b["U"] * shape, 0.0)

u[0], u[-1] = inflow("L", fluid[0], ye, yc), -inflow("R", fluid[-1], ye, yc)
v[:, 0], v[:, -1] = inflow("B", fluid[:, 0], xe, xc), -inflow("T", fluid[:, -1], xe, xc)

def is_outlet(name):
    return SIDE[name]["type"] == "outlet"

def outlet_copy(u, v):
    """Outflow: leave with the velocity of the face just upstream."""
    if is_outlet("L"): u[0] = np.where(fluid[0], u[1], u[0])
    if is_outlet("R"): u[-1] = np.where(fluid[-1], u[-2], u[-1])
    if is_outlet("B"): v[:, 0] = np.where(fluid[:, 0], v[:, 1], v[:, 0])
    if is_outlet("T"): v[:, -1] = np.where(fluid[:, -1], v[:, -2], v[:, -1])


# ---------------------------------------------------------------- 5. PRESSURE EQUATION
# div(grad p) = rho/dt * div(u*).  Each fluid cell gives one row of the matrix A.
hx, hy = (dx[1:] + dx[:-1]) / 2, (dy[1:] + dy[:-1]) / 2              # distance between cell centres
number = np.arange(nx * ny).reshape(nx, ny)
diag = np.where(solid, 1.0, 0.0)
rows, cols, vals = [], [], []
for open_, weight, a, b in [
    (open_u, dy[None, :] / hx[:, None], (slice(None, -1), slice(None)), (slice(1, None), slice(None))),
    (open_v, dx[:, None] / hy[None, :], (slice(None), slice(None, -1)), (slice(None), slice(1, None))),
]:
    w = np.broadcast_to(weight, open_.shape)
    diag[a] += w * open_
    diag[b] += w * open_
    i, j, w = number[a][open_], number[b][open_], w[open_]
    rows += [i, j]; cols += [j, i]; vals += [-w, -w]
if is_outlet("L"): diag[0] += np.where(fluid[0], dy / (dx[0] / 2), 0)         # p = 0 on an outlet
if is_outlet("R"): diag[-1] += np.where(fluid[-1], dy / (dx[-1] / 2), 0)
if is_outlet("B"): diag[:, 0] += np.where(fluid[:, 0], dx / (dy[0] / 2), 0)
if is_outlet("T"): diag[:, -1] += np.where(fluid[:, -1], dx / (dy[-1] / 2), 0)

region, count = label(fluid)
edge = np.zeros((nx, ny), bool)
edge[0] |= is_outlet("L"); edge[-1] |= is_outlet("R"); edge[:, 0] |= is_outlet("B"); edge[:, -1] |= is_outlet("T")
for r in range(1, count + 1):
    if not (edge & (region == r)).any():                             # closed region: hold p = 0 in one cell
        diag.flat[np.flatnonzero(region == r)[0]] += 1
rows.append(number.ravel()); cols.append(number.ravel()); vals.append(diag.ravel())
A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))))
pressure_solver = splu(A)                                            # factor once, reuse every step

def project(us, vs, dt):
    """Pressure step: correct u*, v* so that no cell gains or loses mass."""
    div = (us[1:] - us[:-1]) * dy + (vs[:, 1:] - vs[:, :-1]) * dx[:, None]
    p = pressure_solver.solve(np.where(fluid, -RHO / dt * div, 0).ravel()).reshape(nx, ny)
    f = dt / RHO
    u, v = us.copy(), vs.copy()
    u[1:-1] -= f * (p[1:] - p[:-1]) / hx[:, None] * open_u
    v[:, 1:-1] -= f * (p[:, 1:] - p[:, :-1]) / hy * open_v
    if is_outlet("L"): u[0] -= f * p[0] / (dx[0] / 2) * fluid[0]
    if is_outlet("R"): u[-1] += f * p[-1] / (dx[-1] / 2) * fluid[-1]
    if is_outlet("B"): v[:, 0] -= f * p[:, 0] / (dy[0] / 2) * fluid[:, 0]
    if is_outlet("T"): v[:, -1] += f * p[:, -1] / (dy[-1] / 2) * fluid[:, -1]
    return u, v, p

` : ''}${march || E ? `
# ---------------------------------------------------------------- 6. EQUATIONS
def face_value(vel, left, right):
    """Value carried through a face: part average of both sides, part upwind side."""
    return (1 - BLEND) * (left + right) / 2 + BLEND * np.where(vel > 0, left, right)
` : ''}${march ? `
def ghost(name):
    """Velocity along a side: a number at a wall or inlet, None for zero gradient."""
    b = SIDE[name]
    return b["U"] if b["type"] == "wall" else 0.0 if b["type"] == "inlet" else None

def momentum(a, c, solid, da, db, low, high):
    """Convection and diffusion of velocity a, on its inner faces.
    First index runs along a, second across it; c is the other velocity.
    Call it with transposed arrays to get the other direction."""
    w = (da[1:] + da[:-1])[:, None] / 2                              # width of the momentum cell
    # faces in front and behind: they sit at the pressure cell centres
    vel = (a[1:] + a[:-1]) / 2
    flux = vel * face_value(vel, a[:-1], a[1:])
    slope = (a[1:] - a[:-1]) / da[:, None]
    conv, diff = (flux[1:] - flux[:-1]) / w, (slope[1:] - slope[:-1]) / w
    # faces on the two sides
    q = a[1:-1]
    first = q[:, :1] if low is None else np.full((len(q), 1), low)
    last = q[:, -1:] if high is None else np.full((len(q), 1), high)
    q = np.hstack([first, q, last])
    vel = (c[:-1] * da[:-1, None] + c[1:] * da[1:, None]) / (2 * w)
    val = face_value(vel, q[:, :-1], q[:, 1:])
    val[:, 0], val[:, -1] = q[:, 0], q[:, -1]
    dist = np.tile(np.concatenate([[db[0]], db[1:] + db[:-1], [db[-1]]]) / 2, (len(q), 1))
    wall = solid[:-1] & solid[1:]                                    # a solid wall is only half a cell away
    inner = dist[:, 1:-1]
    inner[:] = np.where(wall[:, 1:] & ~wall[:, :-1], db[:-1] / 2, inner)
    inner[:] = np.where(wall[:, :-1] & ~wall[:, 1:], db[1:] / 2, inner)
    flux, slope = vel * val, (q[:, 1:] - q[:, :-1]) / dist
    conv += (flux[:, 1:] - flux[:, :-1]) / db
    diff += (slope[:, 1:] - slope[:, :-1]) / db
    return ${c.eq === 'ns' ? '-conv + NU * diff' : 'NU * diff                                                 # Stokes: convection is dropped'}
` : ''}${E ? `
# Conductance of every face (1 / distance). Zero means no heat crosses it.
def conductance(solid, Ts, d):
    g = np.zeros((len(d) + 1, solid.shape[1]))
    g[1:-1] = (2 / (d[1:] + d[:-1]))[:, None]
    for near, far, width in [(slice(None, -1), slice(1, None), d[:-1]), (slice(1, None), slice(None, -1), d[1:])]:
        hit = ~solid[near] & solid[far]
        g[1:-1] = np.where(hit, np.where(np.isnan(Ts[far]), 0, (2 / width)[:, None]), g[1:-1])
    g[1:-1][solid[1:] & solid[:-1]] = 0
    g[0], g[-1] = 2 / d[0], 2 / d[-1]
    return g

gx, gy = conductance(solid, Ts, dx), conductance(solid.T, Ts.T, dy).T
T_solid = np.where(np.isnan(Ts), T0, Ts)
T = np.where(solid, T_solid, T0)

def carried(vel, T, ok):
    """Temperature carried through every inner face along the first index (van Leer).
    Second order where the profile is smooth, plain upwind at peaks, so no new highs or lows appear."""
    P, F = np.pad(T, ((1, 1), (0, 0))), np.pad(ok, ((1, 1), (0, 0)))
    value = lambda up, down, far, good: up + np.divide((up - far) * (down - up), down - far, out=np.zeros_like(up),
                                                       where=good & ((up - far) * (down - up) > 0))
    return np.where(vel > 0, value(P[1:-2], P[2:-1], P[:-3], F[:-3]), value(P[2:-1], P[1:-2], P[3:], F[3:]))

def energy(T, u, v):
    """Rate of change of temperature: heat carried in plus heat conducted in."""
    def ring(name, cells):
        t = SIDE[name]["T"]
        return cells if t is None else np.full(cells.shape, t)
    Tx = np.vstack([ring("L", T[:1]), T, ring("R", T[-1:])])
    Ty = np.hstack([ring("B", T[:, :1]), T, ring("T", T[:, -1:])])
    fx = np.vstack([Tx[:1], carried(u[1:-1], T, fluid), Tx[-1:]])          # on a side, use the outside value
    fy = np.hstack([Ty[:, :1], carried(v[:, 1:-1].T, T.T, fluid.T).T, Ty[:, -1:]])
    qx = u * fx - ALPHA * gx * (Tx[1:] - Tx[:-1])
    qy = v * fy - ALPHA * gy * (Ty[:, 1:] - Ty[:, :-1])
    return -(qx[1:] - qx[:-1]) / dx[:, None] - (qy[:, 1:] - qy[:, :-1]) / dy
` : ''}${march || E ? `
def time_step(u, v):
    """Largest stable step, from the local speed, cell size and viscosity."""
    a = np.maximum(abs(u[1:]), abs(u[:-1]))
    b = np.maximum(abs(v[:, 1:]), abs(v[:, :-1]))
    coef = [${[flow && !ideal ? 'NU' : '', E ? 'ALPHA' : ''].filter(Boolean).join(', ')}]
    speed = ${c.eq === 'ns' || E ? 'a / dx[:, None] + b / dy' : '0 * a'}
    rate = speed + 2 * max(coef) * (1 / dx[:, None]**2 + 1 / dy**2)
    q = a**2 + b**2
    low = 2 * min(coef) + BLEND * np.sqrt(q) * np.minimum(dx[:, None], dy)
    central = np.divide(q, low, out=np.zeros_like(q), where=(speed > 0) & (low > 0))
    return CFL / np.maximum(rate, central)[fluid].max()
` : ''}${flow ? `
def forces(u, v, p):
    """Pressure plus viscous force on the solid cells (N per metre of depth)."""
    fx = ((p[:-1] * (fluid[:-1] & solid[1:]) - p[1:] * (solid[:-1] & fluid[1:])) * dy).sum()
    fy = ((p[:, :-1] * (fluid[:, :-1] & solid[:, 1:]) - p[:, 1:] * (solid[:, :-1] & fluid[:, 1:])) * dx[:, None]).sum()
${ideal ? '' : `    uc, vc = (u[1:] + u[:-1]) / 2, (v[:, 1:] + v[:, :-1]) / 2
    s = np.pad(solid, 1).astype(int)
    fx += (MU * uc / (dy / 2) * dx[:, None] * fluid * (s[1:-1, :-2] + s[1:-1, 2:])).sum()
    fy += (MU * vc / (dx[:, None] / 2) * dy * fluid * (s[:-2, 1:-1] + s[2:, 1:-1])).sum()
`}    return fx, fy
` : ''}

# ---------------------------------------------------------------- 7. SOLVE
${flow ? `# First guess: the main stream everywhere, made divergence free by one pressure step.
stream = lambda a, b: SIDE[a]["U"] * (SIDE[a]["type"] == "inlet") - SIDE[b]["U"] * (SIDE[b]["type"] == "inlet")
u[1:-1] = stream("L", "R") * open_u
v[:, 1:-1] = (stream("B", "T")${c.kick ? ` + ${c.kick} * U_REF * np.sin(2 * np.pi * xc / L_REF)[:, None]` : ''}) * open_v${c.kick ? '      # the sine is a small kick, so vortex shedding starts sooner' : ''}
outlet_copy(u, v)
u, v, p = project(u, v, 1.0)
${ideal ? `speed2 = ((u[1:] + u[:-1]) / 2)**2 + ((v[:, 1:] + v[:, :-1]) / 2)**2
p = np.where(fluid, 0.5 * RHO * (U_REF**2 - speed2), 0)              # Bernoulli: ideal flow is finished here
` : 'p[:] = 0\n'}` : ''}t, history = 0.0, []
${march || E ? `for step in range(1, MAX_STEPS + 1):
    dt = time_step(u, v)
${march ? `    us, vs = u.copy(), v.copy()
    # 1. predict the velocity without pressure
    us[1:-1] += dt * momentum(u, v, solid, dx, dy, ${ghost('B')}, ${ghost('T')}) * open_u
    vs[:, 1:-1] += dt * momentum(v.T, u.T, solid.T, dy, dx, ${ghost('L')}, ${ghost('R')}).T * open_v
${c.buoy ? '    vs[:, 1:-1] += dt * G * BETA * ((T[:, 1:] + T[:, :-1]) / 2 - TREF) * open_v    # hot fluid rises\n' : ''}    outlet_copy(us, vs)
    # 2. find the pressure and correct the velocity
    un, vn, p = project(us, vs, dt)
    change = max(abs(un - u).max(), abs(vn - v).max()) / U_REF
    u, v = un, vn
` : '    change = 0.0\n'}${E ? `    # ${march ? '3. ' : ''}move the temperature with the flow
    Tn = np.where(solid, T_solid, T + dt * energy(T, u, v))
    change = max(change, abs(Tn - T)[fluid].max() / DT_REF)
    T = Tn
` : ''}    t += dt
    residual = change * T_REF / dt
${flow ? `    fx, fy = forces(u, v, p)
    q = 0.5 * RHO * U_REF**2 * L_REF
    history.append((t, residual, fx / q, fy / q))
    if step % 200 == 0:
        print(f"step {step:6d}  t = {t:8.3f}  residual = {residual:.2e}  Cd = {fx / q:.4f}  Cl = {fy / q:.4f}")
` : `    history.append((t, residual, 0, 0))
    if step % 200 == 0:
        print(f"step {step:6d}  t = {t:8.3f}  residual = {residual:.2e}")
`}    if not np.isfinite(residual):
        raise SystemExit("The solution blew up. Try a smaller CFL, more upwind BLEND or a finer mesh.")
    if ${c.mode === 'steady' ? 'step > 5 and residual < TOL' : 't >= T_END'}:
        break
print(f"finished: {step} steps, t = {t:.3f}, residual = {residual:.2e}")
` : 'print("finished: ideal flow needs only one pressure step")\n'}${flow ? `div = (u[1:] - u[:-1]) / dx[:, None] + (v[:, 1:] - v[:, :-1]) / dy
print(f"largest mass error in any cell: {abs(div[fluid]).max():.1e} 1/s")
` : ''}

# ---------------------------------------------------------------- 8. RESULTS
uc, vc = (u[1:] + u[:-1]) / 2, (v[:, 1:] + v[:, :-1]) / 2            # velocity at the cell centres
hide = lambda f: np.ma.masked_array(f, solid)
fields = [${[flow ? '("Speed (m/s)", np.hypot(uc, vc), "viridis"), ("Pressure (Pa)", p, "coolwarm")' : '', E ? '("Temperature", T, "inferno")' : ''].filter(Boolean).join(', ')}]
fig, axes = plt.subplots(len(fields), 1, figsize=(9, ${c.W / c.H > 1.5 ? '3.4' : '6'} * len(fields)), constrained_layout=True, squeeze=False)
for ax, (title, f, cmap) in zip(axes[:, 0], fields):
    image = ax.pcolormesh(xe, ye, hide(f).T, cmap=cmap)
    fig.colorbar(image, ax=ax)
${flow ? `    if title.startswith("Speed"):
        gx_, gy_ = np.linspace(xc[0], xc[-1], 200), np.linspace(yc[0], yc[-1], 120)    # streamplot needs even spacing
        even = lambda f: np.array([np.interp(gx_, xc, row) for row in np.array([np.interp(gy_, yc, col) for col in f]).T])
        ax.streamplot(gx_, gy_, even(uc), even(vc), color="white", linewidth=0.6, arrowsize=0.7, density=1.3)
` : ''}    for outlines, is_fluid, _ in SHAPES:
        for o in outlines:
            ax.fill(*o.T, facecolor="none" if is_fluid else "0.25", edgecolor="0.1")
    ax.set(title=title, aspect="equal", xlim=(0, W), ylim=(0, H))
fig.savefig("bro_cfd_result.png", dpi=160)
np.savez("bro_cfd_result.npz", xc=xc, yc=yc, u=uc, v=vc, p=p, solid=solid${E ? ', T=T' : ''}, history=np.array(history))
plt.show()
`;
}
if (typeof module !== 'undefined') module.exports = { makePython };
