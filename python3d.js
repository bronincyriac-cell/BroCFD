// Writes a stand-alone 3D Python script for the current case. Same mesh, equations and order of steps as solver3.js.
'use strict';
function makePython3(s, c) {
  const n = v => v === null || v === undefined ? 'None' : Number.isInteger(v) ? v + (Math.abs(v) < 1e15 ? '.0' : '') : String(v), tu = a => '(' + a.map(n).join(', ') + ')', fl = c.eq !== 'heat', march = ['ns', 'les', 'stokes'].includes(c.eq), E = c.energy, ideal = c.eq === 'ideal', les = c.eq === 'les';
  const K = ['x0', 'x1', 'y0', 'y1', 'z0', 'z1'], used = k => s.shapes.some(q => k.includes(q.kind)), pr = used(['wing', 'extrude']), stl = used(['stl']), files = {}; let nf = 0;
  const name = { ns: 'Incompressible Navier-Stokes', les: 'Large-eddy simulation, Smagorinsky model', stokes: 'Stokes flow (no convection)', ideal: 'Ideal flow (no viscosity)', heat: 'Heat conduction' }[c.eq] + (fl && E ? ' + energy' : '') + (c.buoy ? ' + Boussinesq buoyancy' : '');
  const shp = s.shapes.map((q, i) => {
    const at = `at=${tu([q.x, q.y, q.z])}, turn=${tu([q.rx || 0, q.ry || 0, q.rz || 0])}, fluid=${q.fluid ? 'True' : 'False'}, T=${n(c.shapes[i].T)}`;
    if (q.kind === 'sphere') return `    sphere(${n(q.w)}, ${at}),`; if (q.kind === 'box') return `    box(${n(q.w)}, ${n(q.d)}, ${n(q.h)}, ${at}),`; if (q.kind === 'cylinder') return `    cylinder(${n(q.w)}, ${n(q.h)}, ${at}),`;
    if (q.kind === 'wing') return `    extrude([naca("${q.code}")], ${n(q.w)}, ${n(q.d)}, ${at}),`;
    if (q.kind === 'stl') { if (!files[q.tri]) files[q.tri] = `model_${++nf}.stl`; return `    stl("${files[q.tri]}", ${n(q.w)}, ${at}),`; }
    return `    extrude([${q.loops.map(l => '[' + l.map(p => `(${p[0]}, ${p[1]})`).join(', ').replace(/((?:\([^)]*\), ){6})/g, '$1\n        ') + ']').join(', ')}], ${n(q.w)}, ${n(q.d)}, ${at}),`;
  }).join('\n');
  const code = `"""
Bro CFD 3D: ${s.name.replace(/["\\]/g, '')}
${name}, finite volume method on a staggered mesh.

This file does the same steps in the same order as the Bro CFD browser solver.
x = along the stream, y = sideways, z = up.
Install:  pip install numpy scipy matplotlib
Run:      python bro_cfd_3d.py${nf ? `\nKeep ${Object.values(files).join(', ')} in the same folder.` : ''}

MIT licence: use it, change it, share it.
"""
import numpy as np
import matplotlib.pyplot as plt
${fl ? 'import scipy.sparse as sp\nfrom scipy.sparse.linalg import bicgstab, spilu, LinearOperator\nfrom scipy.ndimage import label\n' : ''}
# ---------------------------------------------------------------- 1. THE CASE
SIZE = ${tu(c.size)}          # domain (m)
CELL, REFINE = ${n(c.h)}, ${n(c.refine)}              # cell size far from the bodies, and how many times smaller near them
FOCUS = [                              # where the mesh is refined, along x, y and z
${c.focus.map(f => '    [' + f.map(tu).join(', ') + '],').join('\n')}
]
RHO = ${n(c.rho)}                              # density (kg/m3)
${fl && !ideal ? `MU = ${n(c.mu)}                              # dynamic viscosity (Pa s)
NU = MU / RHO
` : ''}${les ? `CS = ${n(c.cs)}                              # Smagorinsky constant of the turbulence model\n` : ''}${E ? `K, CP = ${n(c.k)}, ${n(c.cp)}                  # conductivity (W/m K), specific heat (J/kg K)
ALPHA = K / (RHO * CP)
T0 = ${n(c.T0)}                                # starting temperature\n` : ''}${c.buoy ? `G, BETA, TREF = ${n(c.g)}, ${n(c.beta)}, ${n(c.Tref)}   # gravity, thermal expansion, reference temperature\n` : ''}
# The six sides. U = inflow speed (inlet) or sliding speed (wall). T=None means insulated.
SIDE = dict(
${K.map(k => { const b = c.bc[k]; return `    ${k}=dict(type="${b.type}", U=${n(b.U)}, profile="${b.profile}", T=${n(b.T)}),`; }).join('\n')}
)
BLEND = ${n(c.blend)}                            # 0 = central differences (accurate), 1 = upwind (stable, smears)
CFL = ${n(c.cfl)}                              # safety factor on the time step
PRESSURE_TOL = ${c.ptol}                   # accuracy of the pressure solver
U_REF, L_REF, A_REF = ${n(c.Uref)}, ${n(c.Lref)}, ${n(c.Aref)}
T_REF, DT_REF = ${n(c.tref)}, ${n(c.dT)}              # time and temperature scales for the residual
MAX_STEPS = ${c.maxSteps}
${c.mode === 'steady' ? `TOL = ${n(c.tol)}                            # stop when the residual falls below this` : `T_END = ${n(c.tEnd)}                           # stop at this time (s)`}


# ---------------------------------------------------------------- 2. SHAPES
# Every shape is a small function: which of these points lie inside?
def rotation(turn):
    """Turn about x, then y, then z (degrees)."""
    (a, b, g) = np.radians(turn)
    X = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])
    Y = np.array([[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]])
    Z = np.array([[np.cos(g), -np.sin(g), 0], [np.sin(g), np.cos(g), 0], [0, 0, 1]])
    return Z @ Y @ X

def shape(test, at, turn, fluid, T):
    R = rotation(turn)
    def inside(x, y, z):                               # bring the points into the shape's own axes
        p = np.stack([x - at[0], y - at[1], z - at[2]])
        return test(*np.tensordot(R.T, p, 1))
    return dict(inside=inside, fluid=fluid, T=T)
${used(['sphere']) ? `
def sphere(d, **k):
    return shape(lambda a, b, c: a * a + b * b + c * c < (d / 2)**2, **k)
` : ''}${used(['box']) ? `
def box(length, width, height, **k):
    return shape(lambda a, b, c: (abs(a) < length / 2) & (abs(b) < width / 2) & (abs(c) < height / 2), **k)
` : ''}${used(['cylinder']) ? `
def cylinder(d, height, **k):
    return shape(lambda a, b, c: (a * a + b * b < (d / 2)**2) & (abs(c) < height / 2), **k)
` : ''}${pr ? `
def in_outline(outlines, x, y):
    """Even-odd rule: a ray to the right crosses the outline an odd number of times."""
    c = np.zeros(x.shape, bool)
    for q in outlines:
        for (xi, yi), (xk, yk) in zip(q, np.roll(q, 1, axis=0)):
            if yi != yk:
                c ^= ((yi > y) != (yk > y)) & (x < (xk - xi) * (y - yi) / (yk - yi) + xi)
    return c

def extrude(outlines, scale, width, **k):
    """An outline in the x-z plane, pulled out sideways."""
    q = [np.array(o) * scale for o in outlines]
    return shape(lambda a, b, c: (abs(b) < width / 2) & in_outline(q, a, c), **k)
` : ''}${used(['wing']) ? `
def naca(code):
    """NACA 4-digit airfoil of chord 1 with its quarter chord at the origin."""
    m, p, t = int(code[0]) / 100, int(code[1]) / 10, int(code[2:]) / 100
    s = (1 - np.cos(np.pi * np.arange(41) / 40)) / 2
    half = 5 * t * (0.2969 * np.sqrt(s) - 0.126 * s - 0.3516 * s**2 + 0.2843 * s**3 - 0.1036 * s**4)
    camber = np.zeros_like(s)
    if m and p:
        camber = np.where(s < p, m / p**2 * (2 * p * s - s**2), m / (1 - p)**2 * (1 - 2 * p + 2 * p * s - s**2))
    x = np.concatenate([s, s[::-1][1:-1]]) - 0.25
    return np.column_stack([x, np.concatenate([camber + half, (camber - half)[::-1][1:-1]])])
` : ''}${stl ? `
def stl(path, length, at, turn, fluid, T):
    """A closed surface from a binary STL file, scaled to the given length in x."""
    data = open(path, "rb").read()
    count = int.from_bytes(data[80:84], "little")
    record = np.dtype([("normal", "<f4", 3), ("tri", "<f4", (3, 3)), ("extra", "<u2")])
    tri = np.frombuffer(data, record, count, 84)["tri"].astype(float)
    tri = tri * length @ rotation(turn).T + np.array(at)
    def inside(x, y, z):                               # count surface crossings above each point
        c = np.zeros(x.shape, int)
        xs, ys, zs = x[:, 0, 0] + 1.37e-6 * length, y[0, :, 0] + 2.11e-6 * length, z[0, 0, :]
        for a, b, d in tri:
            D = (b[0] - a[0]) * (d[1] - a[1]) - (d[0] - a[0]) * (b[1] - a[1])
            if D == 0:
                continue
            i = slice(*np.searchsorted(xs, [min(a[0], b[0], d[0]), max(a[0], b[0], d[0])]))
            j = slice(*np.searchsorted(ys, [min(a[1], b[1], d[1]), max(a[1], b[1], d[1])]))
            X, Y = xs[i, None] - a[0], ys[None, j] - a[1]
            u = (X * (d[1] - a[1]) - (d[0] - a[0]) * Y) / D
            v = ((b[0] - a[0]) * Y - X * (b[1] - a[1])) / D
            hit = (u >= 0) & (v >= 0) & (u + v <= 1)
            height = a[2] + u * (b[2] - a[2]) + v * (d[2] - a[2])
            c[i, j] += hit[:, :, None] & (height[:, :, None] > zs)
        return c % 2 == 1
    return dict(inside=inside, fluid=fluid, T=T)
` : ''}
SHAPES = [
${shp}
]


# ---------------------------------------------------------------- 3. MESH
def grid_1d(length, focus):
    """Cell edges along one direction. Size grows by 15% of the distance from the focus intervals."""
    M = 2000
    x = (np.arange(M) + 0.5) * length / M
    d = np.full(M, np.inf)
    for a, b in focus:
        d = np.minimum(d, np.maximum(np.maximum(a - x, x - b), 0))
    size = np.minimum(CELL, CELL / REFINE + 0.15 * d)
    count = np.concatenate([[0], np.cumsum(length / M / size)])
    n = max(4, int(np.floor(count[-1] + 0.5)))
    edges = np.interp(count[-1] * np.arange(n + 1) / n, count, np.arange(M + 1) * length / M)
    edges[-1] = length
    return edges

# One layer of ghost cells surrounds the domain, so cell [i, j, k] with i = 1..nx is inside.
# u[i, j, k] is the velocity on the LOW x face of that cell; v and w likewise in y and z.
edges = [grid_1d(SIZE[a], FOCUS[a]) for a in range(3)]
n = [len(e) - 1 for e in edges]
width, centre = [], []
for e in edges:
    d, x = np.diff(e), (e[1:] + e[:-1]) / 2
    width.append(np.concatenate([d[:1], d, d[-1:]]))
    centre.append(np.concatenate([-x[:1], x, 2 * e[-1] - x[-1:]]))
full = tuple(m + 2 for m in n)
core = (slice(1, -1),) * 3
along = lambda f, a: f.reshape([-1 if b == a else 1 for b in range(3)])      # 1D array -> broadcast along axis a
D = [along(width[a], a) for a in range(3)]
shift = lambda f, a, k: np.roll(f, -k, axis=a)                              # value k cells further along axis a

X, Y, Z = np.meshgrid(*[c[1:-1] for c in centre], indexing="ij")
solid = np.ones(full, bool)                                                 # True where nothing flows
Ts = np.full(full, np.nan)                                                  # wall temperature, nan = insulated
ducts = [s for s in SHAPES if s["fluid"]]
solid[core] = ~np.any([s["inside"](X, Y, Z) for s in ducts], axis=0) if ducts else False
if ducts and ducts[0]["T"] is not None:
    Ts[core] = np.where(solid[core], ducts[0]["T"], np.nan)
for s in SHAPES:
    if not s["fluid"]:
        hit = s["inside"](X, Y, Z)
        solid[core] |= hit
        Ts[core] = np.where(hit, np.nan if s["T"] is None else s["T"], Ts[core])
fluid = ~solid
volume = D[0] * D[1] * D[2]
print(f"mesh: {n[0]} x {n[1]} x {n[2]}, {fluid.sum()} fluid cells")

def outside(q):
    """Index of the first cell layer inside side q, and of the ghost layer beyond it."""
    a, high = q // 2, q % 2
    inner, ghost = [slice(None)] * 3, [slice(None)] * 3
    inner[a], ghost[a] = (n[a], n[a] + 1) if high else (1, 0)
    return a, high, tuple(inner), tuple(ghost)

names = list(SIDE)
vel = [np.zeros(full) for _ in range(3)]                                    # u, v, w
p = np.zeros(full)
${fl ? `active = [fluid & shift(fluid, a, -1) for a in range(3)]                    # faces with fluid on both sides


# ---------------------------------------------------------------- 4. BOUNDARY CONDITIONS
# flag: 0 = fluid face, 1 = wall (its speed is in wall), 2 = slips freely
flag, wall = [], []
for a in range(3):
    f = (solid & shift(solid, a, -1)).astype(int)
    w = np.zeros(full)
    for q in range(6):
        b, high, inner, ghost = outside(q)
        if b == a:
            continue
        side = SIDE[names[q]]
        if side["type"] == "wall":
            if a == (2 if b == 0 else 0):                                   # walls slide along x (or z on the x sides)
                w[ghost] = side["U"]
        elif side["type"] != "inlet":
            f[ghost] = np.where(f[ghost] == 1, 2, 0)
    flag.append(f)
    wall.append(w)

outlets = []
for q in range(6):
    a, high, inner, ghost = outside(q)
    side, open_ = SIDE[names[q]], fluid[inner]
    face = ghost if high else inner                                         # where the velocity of this side is stored
    upstream = inner if high else tuple(2 if b == a else slice(None) for b in range(3))
    if side["type"] == "outlet":
        outlets.append((a, high, inner, face, upstream, open_))
    if side["type"] == "inlet" and open_.any():
        b, g = [r for r in range(3) if r != a]
        area = np.outer(width[b], width[g])
        f = np.ones(open_.shape)
        if side["profile"] == "parabolic":
            def unit(r, ax):
                i = np.flatnonzero(open_.any(axis=1 - ax))
                return (centre[r] - edges[r][i[0] - 1]) / (edges[r][i[-1]] - edges[r][i[0] - 1])
            r, t = unit(b, 0)[:, None], unit(g, 1)[None, :]
            f = r * (1 - r) * t * (1 - t)
        f = f * open_
        vel[a][face] = (-1 if high else 1) * side["U"] * f * (area * open_).sum() / (area * f).sum()

def outlet_copy(u):
    """Outflow: leave with the speed just upstream, and never come back in."""
    for a, high, inner, face, upstream, open_ in outlets:
        v = u[a][upstream]
        u[a][face] = np.where(open_, np.maximum(v, 0) if high else np.minimum(v, 0), u[a][face])


# ---------------------------------------------------------------- 5. PRESSURE EQUATION
# div(grad p) = rho/dt * div(u*).  One row of the matrix per fluid cell.
number = np.full(full, -1)
number[fluid] = np.arange(fluid.sum())
diag = np.zeros(full)
rows, cols, vals = [], [], []
for a in range(3):
    gap = (D[a] + shift(D[a], a, -1)) / 2                                   # distance between the two cell centres
    link = np.broadcast_to(volume / D[a] / gap, full) * active[a]
    diag += link + shift(link, a, 1)
    i, j, w = number[active[a]], shift(number, a, -1)[active[a]], link[active[a]]
    rows += [i, j]; cols += [j, i]; vals += [-w, -w]
has_outlet = np.zeros(full, bool)
for a, high, inner, face, upstream, open_ in outlets:                       # p = 0 on an outlet
    diag[inner] += np.where(open_, np.broadcast_to(volume / D[a]**2 * 2, full)[inner], 0)
    has_outlet[inner] |= open_
region, count = label(fluid)
for r in range(1, count + 1):                                               # closed region: hold p = 0 in one cell
    if not has_outlet[region == r].any():
        i = np.flatnonzero(region == r)[0]
        diag.flat[i] = diag.flat[i] * 2 or 1
size = fluid.sum()
rows.append(np.arange(size)); cols.append(np.arange(size)); vals.append(diag[fluid])
A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(size, size))
ilu = spilu(A, drop_tol=1e-3, fill_factor=8, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0, options=dict(SymmetricMode=True))   # approximate inverse
helper = LinearOperator(A.shape, ilu.solve)
guess = [np.zeros(size), np.zeros(size)]

def project(star, dt):
    """Pressure step: correct u* so that no cell gains or loses mass."""
    div = sum((shift(star[a], a, 1) - star[a]) / D[a] for a in range(3)) * volume
    b = -RHO / dt * div[fluid]
    try:
        x, _ = bicgstab(A, b, x0=2 * guess[0] - guess[1], rtol=PRESSURE_TOL, atol=0, M=helper, maxiter=500)
    except TypeError:                                                       # older SciPy
        x, _ = bicgstab(A, b, x0=2 * guess[0] - guess[1], tol=PRESSURE_TOL, atol=0, M=helper, maxiter=500)
    guess[:] = [x, guess[0]]
    p = np.zeros(full)
    p[fluid] = x
    new = [star[a] - dt / RHO * grad(p, a) for a in range(3)]
    for a, high, inner, face, upstream, open_ in outlets:
        half = width[a][n[a] if high else 1] / 2
        new[a][face] += np.where(open_, (1 if high else -1) * dt / RHO * p[inner] / half, 0)
    return new, p

def grad(p, a):
    return (p - shift(p, a, -1)) / ((D[a] + shift(D[a], a, -1)) / 2) * active[a]
` : ''}${march || E ? `

# ---------------------------------------------------------------- 6. EQUATIONS
def face_value(vel, low, high):
    """Value carried through a face: part average of both sides, part upwind side."""
    return (1 - BLEND) * (low + high) / 2 + BLEND * np.where(vel > 0, low, high)

eddy = np.zeros(full)                                                       # extra viscosity from turbulence
` : ''}${les ? `
def eddy_viscosity(u):
    """Smagorinsky: eddies smaller than a cell act like viscosity (Cs * cell size)^2 * strain rate."""
    c = [np.where(fluid, (u[a] + shift(u[a], a, 1)) / 2, 0) for a in range(3)]
    d = lambda f, b: (shift(f, b, 1) - shift(f, b, -1)) / (shift(along(centre[b], b), b, 1) - shift(along(centre[b], b), b, -1))
    with np.errstate(divide="ignore", invalid="ignore"):
        s2 = sum(2 * ((shift(u[a], a, 1) - u[a]) / D[a])**2 for a in range(3))
        s2 = s2 + sum((d(c[a], b) + d(c[b], a))**2 for a, b in [(0, 1), (0, 2), (1, 2)])
    return np.where(fluid, CS**2 * volume**(2 / 3) * np.sqrt(np.where(fluid, s2, 0)), 0)
` : ''}${march ? `
def momentum(u, a):
    """Convection and diffusion of velocity u[a] on its own faces."""
    q, da, low = u[a], D[a], shift(D[a], a, -1)
    w = (da + low) / 2                                                      # width of the momentum cell
    # the faces in front and behind sit at the cell centres
    c = (q + shift(q, a, 1)) / 2
    flux = c * face_value(c, q, shift(q, a, 1)) - (NU + eddy) * (shift(q, a, 1) - q) / da
    total = -(flux - shift(flux, a, -1)) / w
    for b in range(3):                                                      # the four faces at the sides
        if b == a:
            continue
        h = D[b]
        carry = (shift(u[b], a, -1) * low + u[b] * da) / (low + da)         # speed through the low b face
        around = (eddy + shift(eddy, a, -1) + shift(eddy, b, -1) + shift(shift(eddy, a, -1), b, -1)) / 4
        for k in (1, -1):
            c = shift(carry, b, 1) if k == 1 else carry
            e = shift(around, b, 1) if k == 1 else around
            o, f, wa = shift(q, b, k), shift(flag[a], b, k), shift(wall[a], b, k)
            through = face_value(c * k, q, o)
            gap = (h + shift(h, b, k)) / 2
            value = np.choose(f, [through, wa, q])
            slope = np.choose(f, [(NU + e) * (o - q) / gap, NU * (wa - q) / (h / 2), np.zeros(full)])
            total += (slope - k * c * value) / h
    return total * active[a]
`.replace(/^ *flux = c \* face.*$/m, m => c.eq === 'stokes' ? '    flux = -(NU + eddy) * (shift(q, a, 1) - q) / da                       # Stokes: convection is dropped' : m).replace('(slope - k * c * value) / h', c.eq === 'stokes' ? 'slope / h' : '(slope - k * c * value) / h') : ''}${E ? `
# Conductance of every low face (1 / distance). Zero means no heat crosses it.
conduct, is_edge = [], []
T = np.where(np.isnan(Ts), T0, Ts)
copies = []
for a in range(3):
    back, here = shift(solid, a, -1), solid
    g = np.broadcast_to(2 / (D[a] + shift(D[a], a, -1)), full).copy()
    Tb = shift(Ts, a, -1)
    g = np.where(~here & back, np.where(np.isnan(Tb), 0, 2 / D[a]), g)
    g = np.where(here & ~back, np.where(np.isnan(Ts), 0, 2 / shift(D[a], a, -1)), g)
    g[here & back] = 0
    conduct.append(g)
    is_edge.append(np.zeros(full, bool))
for q in range(6):
    a, high, inner, ghost = outside(q)
    face, t = ghost if high else inner, SIDE[names[q]]["T"]
    is_edge[a][face] |= fluid[inner]
    if t is None:
        conduct[a][face] = np.where(fluid[inner], 0, conduct[a][face])
        copies.append((ghost, inner))
    else:
        conduct[a][face] = np.where(fluid[inner], 2 / width[a][n[a] if high else 1], conduct[a][face])
        T[ghost] = t

def carry(up, down, far, far_fluid):
    """Value between the upwind cell and the next one. Second order where the profile is smooth,
    plain upwind at peaks, so no new highs or lows appear (van Leer)."""
    rise = (up - far) * (down - up)
    smooth = far_fluid & (rise > 0)
    return up + np.divide(rise, down - far, out=np.zeros(full), where=smooth)

def energy(T, u):
    """Rate of change of temperature: heat carried in plus heat conducted in."""
    for ghost, inner in copies:
        T[ghost] = np.where(fluid[inner], T[inner], T[ghost])
    rate = np.zeros(full)
    for a in range(3):
        low = shift(T, a, -1)
        border = np.where(shift(fluid, a, -1), T, low)                      # on a domain side use the outside value
        value = np.where(u[a] > 0, carry(low, T, shift(T, a, -2), shift(fluid, a, -2)), carry(T, low, shift(T, a, 1), shift(fluid, a, 1)))
        mix = np.where(fluid & shift(fluid, a, -1), (eddy + shift(eddy, a, -1)) / 1.8, 0)
        flux = u[a] * np.where(is_edge[a], border, value) - (ALPHA + mix) * conduct[a] * (T - low)
        rate -= (shift(flux, a, 1) - flux) / D[a]
    return rate * fluid
` : ''}${march || E ? `
def time_step(u):
    """Largest stable step for the three-stage Runge-Kutta scheme."""
    speed = ${c.eq === 'stokes' && !E ? 'np.zeros(full)' : 'sum(np.maximum(abs(u[a]), abs(shift(u[a], a, 1))) / D[a] for a in range(3))'}
    spread = ${march && E ? 'np.maximum(NU + eddy, ALPHA + eddy / 0.9)' : march ? 'NU + eddy' : 'ALPHA + eddy / 0.9'}
    return CFL / (speed / 1.5 + 1.6 * spread * sum(1 / D[a]**2 for a in range(3)))[fluid].max()
` : ''}${fl ? `
def forces(u, p):
    """Pressure plus viscous force on the solid cells (N)."""
    total = np.zeros(3)
    pad = np.zeros(full, bool); pad[core] = True                            # the domain sides do not count
    body = solid & pad
    for a in range(3):
        area = volume / D[a]
        total[a] = (p * area * (fluid & shift(body, a, 1))).sum() - (p * area * (fluid & shift(body, a, -1))).sum()
${ideal ? '' : `        w = (D[a] + shift(D[a], a, -1)) / 2
        for b in range(3):
            if b != a:
                near = (flag[a] == 1) & np.broadcast_to(along((np.arange(full[b]) > 0) & (np.arange(full[b]) <= n[b]), b), full)
                sides = shift(near, b, 1).astype(int) + shift(near, b, -1)
                total[a] += (MU * u[a] / (D[b] / 2) * w * volume / D[a] / D[b] * sides * active[a]).sum()
`}    return total
` : ''}

# ---------------------------------------------------------------- 7. SOLVE
${fl ? `# First guess: the main stream everywhere, made divergence free by one pressure step.
inflow = lambda q: SIDE[q]["U"] if SIDE[q]["type"] == "inlet" else 0.0
for a in range(3):
    vel[a] = np.where(active[a], inflow(names[2 * a]) - inflow(names[2 * a + 1]), vel[a])
${c.kick ? `vel[2] += ${c.kick} * U_REF * np.sin(2 * np.pi * along(centre[0], 0) / L_REF) * active[2]     # a small kick, so vortices start sooner\n` : ''}outlet_copy(vel)
vel, p = project(vel, 1.0)
${ideal ? 'p = np.where(fluid, 0.5 * RHO * (U_REF**2 - sum(((vel[a] + shift(vel[a], a, 1)) / 2)**2 for a in range(3))), 0)    # Bernoulli\n' : 'p[:] = 0\nguess = [np.zeros(size), np.zeros(size)]\n'}` : ''}t, history = 0.0, []
${march || E ? `for step in range(1, MAX_STEPS + 1):
${les ? '    eddy = eddy_viscosity(vel)\n' : ''}    dt = time_step(vel)
${march ? `    # 1. predict the velocity: two trial steps with the last pressure, then the full step without it
    star = [f.copy() for f in vel]
    for part in (1 / 3, 1 / 2, 1):
        rate = [momentum(star, a) for a in range(3)]
${c.buoy ? '        rate[2] += G * BETA * ((T + shift(T, 2, -1)) / 2 - TREF) * active[2]              # hot fluid rises\n' : ''}        for a in range(3):
            push = grad(p, a) / RHO if part < 1 else 0
            star[a] = np.where(active[a], vel[a] + dt * part * (rate[a] - push), star[a])
        outlet_copy(star)
    # 2. find the pressure and correct the velocity
    new, p = project(star, dt)
    change = max(abs(new[a] - vel[a])[active[a]].max(initial=0) for a in range(3)) / U_REF
    vel = new
` : '    change = 0.0\n'}${E ? `    # ${march ? '3. ' : ''}move the heat, with the same three stages
    old = T.copy()
    for part in (1 / 3, 1 / 2, 1):
        T = np.where(fluid, old + dt * part * energy(T, vel), T)
    change = max(change, abs(T - old)[fluid].max() / DT_REF)
` : ''}    t += dt
    residual = change * T_REF / dt
${fl ? `    coef = forces(vel, p) / (0.5 * RHO * U_REF**2 * A_REF)
    history.append((t, residual, *coef))
    if step % 20 == 0:
        print(f"step {step:5d}  t = {t:7.3f}  residual = {residual:.2e}  Cd = {coef[0]:.4f}  Cl = {coef[2]:.4f}", flush=True)
` : `    history.append((t, residual))
    if step % 20 == 0:
        print(f"step {step:5d}  t = {t:7.3f}  residual = {residual:.2e}", flush=True)
`}    if not np.isfinite(residual):
        raise SystemExit("The solution blew up. Try a smaller CFL, more upwind BLEND or a finer mesh.")
    if ${c.mode === 'steady' ? 'step > 5 and residual < TOL' : 't >= T_END'}:
        break
print(f"finished: {step} steps, t = {t:.3f}")
` : 'print("finished: ideal flow needs only one pressure step")\n'}

# ---------------------------------------------------------------- 8. RESULTS
c = [((vel[a] + shift(vel[a], a, 1)) / 2)[core] for a in range(3)]          # velocity at the cell centres
speed = np.sqrt(sum(f * f for f in c))
np.savez("bro_cfd_3d_result.npz", x=centre[0][1:-1], y=centre[1][1:-1], z=centre[2][1:-1], u=c[0], v=c[1], w=c[2], p=p[core], solid=solid[core]${E ? ', T=T[core]' : ''}, history=np.array(history))
fields = [${[fl ? '("Speed (m/s)", speed, "viridis"), ("Pressure (Pa)", p[core], "coolwarm")' : '', E ? '("Temperature", T[core], "inferno")' : ''].filter(Boolean).join(', ')}]
fig, axes = plt.subplots(len(fields), 2, figsize=(13, 4 * len(fields)), constrained_layout=True, squeeze=False)
j, k = n[1] // 2, ${s.id === 'city' || s.id === 'car3' || s.id === 'sink' ? 'int(np.searchsorted(edges[2], 0.5)) - 1' : 'n[2] // 2'}                                                # the side view and the top view are cut here
for row, (title, f, cmap) in zip(axes, fields):
    f = np.ma.masked_array(f, solid[core])
    for ax, g, e, name in [(row[0], f[:, j], edges[2], "side view"), (row[1], f[:, :, k], edges[1], "top view")]:
        ax.set_facecolor("0.25")
        fig.colorbar(ax.pcolormesh(edges[0], e, g.T, cmap=cmap), ax=ax)
        ax.set(title=f"{title}, {name}", aspect="equal")
fig.savefig("bro_cfd_3d_result.png", dpi=150)
plt.show()
`;
  return { code, files };
}
if (typeof module !== 'undefined') module.exports = { makePython3 };
