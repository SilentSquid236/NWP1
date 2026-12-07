"""
Variable-resolution spherical centroidal Voronoi mesh (stage V3a).

Builds the NWP1 Voronoi target mesh: 1.5 km over the Lake Ontario box,
graded to 12 km over the Northeast domain, coarse elsewhere on the globe.
The regional cut is done separately (stage V3b).

Method (Ringler et al. 2008; Du et al. 1999): a density rho = h^-4, where h
is the wanted spacing, makes the cell spacing of a centroidal Voronoi
tessellation follow h. Points are drawn per 0.25-degree tile with the
expected count, then moved by density-weighted Lloyd iteration. Every
`retri` iterations the Delaunay triangulation is recomputed as the convex
hull of the points, which on the sphere is exactly the Delaunay
triangulation.

GENERATION ONLY needs SciPy (scipy.spatial.ConvexHull). Run it on the
desktop or in the cloud, save the .npz, and ship that: the model reads the
mesh with mesh.VoronoiMesh.load, which is numpy only.

    python mesh_vr.py OUT.npz [ITERATIONS] [SEEDING] [TRANSITION_KM]
        SEEDING: lattice (default), rows, random, or a saved mesh .npz to
        continue from
"""

import sys
import time

import numpy as np

from mesh import VoronoiMesh, _kite_pieces, _normalize, _orient_ccw, \
    arc_length, EARTH_RADIUS

# --- target spacing (km); docs/VORONOI_DESIGN.md, user decisions 2026-12-05
PATCH = (42.829864, -80.221209, 44.115425, -75.493747)   # lat1, lon1, lat2, lon2
DOMAIN = (37.0, -85.0, 47.5, -66.0)
H_FINE, H_DOMAIN, H_MAX = 1.5, 12.0, 240.0
TRANSITION_KM = 200.0
BUFFER_KM = 300.0          # 12 km kept this far outside the domain
GROWTH = 0.15              # km of spacing per km of distance beyond that


def box_distance_km(lat, lon, box):
    """Distance (km) from points to a lat/lon box; 0 inside. Local flat
    approximation, adequate for a density function."""
    la1, lo1, la2, lo2 = box
    dy = np.maximum(0, np.maximum(la1 - lat, lat - la2)) * 111.2
    dlo = np.maximum(0, np.maximum(lo1 - lon, lon - lo2))
    dlo = np.minimum(dlo, 360 - dlo)
    dx = dlo * 111.2 * np.cos(np.radians(lat))
    return np.hypot(dx, dy)


def target_spacing(lat, lon):
    t = np.clip(box_distance_km(lat, lon, PATCH) / TRANSITION_KM, 0, 1)
    t = 0.5 - 0.5 * np.cos(np.pi * t)
    h_in = H_FINE + (H_DOMAIN - H_FINE) * t
    d2 = box_distance_km(lat, lon, DOMAIN)
    h_out = np.minimum(H_MAX, H_DOMAIN + np.maximum(0, d2 - BUFFER_KM) * GROWTH)
    return np.where(d2 > 0, h_out, h_in)


def spacing_at(x):
    lat = np.degrees(np.arcsin(np.clip(x[:, 2], -1, 1)))
    lon = np.degrees(np.arctan2(x[:, 1], x[:, 0]))
    return target_spacing(lat, lon)


# --- initial points ---------------------------------------------------------
def initial_points(seed=20261205, tile=0.25, radius_km=EARTH_RADIUS / 1e3):
    rng = np.random.default_rng(seed)
    lat0 = np.arange(-90, 90, tile)
    lon0 = np.arange(-180, 180, tile)
    LA, LO = np.meshgrid(lat0, lon0, indexing="ij")
    s1, s2 = np.sin(np.radians(LA)), np.sin(np.radians(LA + tile))
    area = radius_km ** 2 * np.radians(tile) * (s2 - s1)
    h = target_spacing(LA + tile / 2, LO + tile / 2)
    expect = area / (np.sqrt(3) / 2 * h * h)
    n = np.floor(expect).astype(int)
    n += rng.random(n.shape) < (expect - n)
    rep = n.ravel()
    zlo = np.repeat(s1.ravel(), rep)
    zhi = np.repeat(s2.ravel(), rep)
    lo = np.repeat(LO.ravel(), rep)
    z = zlo + (zhi - zlo) * rng.random(rep.sum())         # uniform in area
    lon = np.radians(lo + tile * rng.random(rep.sum()))
    r = np.sqrt(1 - z * z)
    return np.stack([r * np.cos(lon), r * np.sin(lon), z], 1)


def _hex_lattice(center_lat, center_lon, spacing_km, half_extent_km,
                 radius_km=EARTH_RADIUS / 1e3):
    """Hexagonal lattice (nearest-neighbour distance = spacing) on the
    gnomonic plane tangent at the centre, mapped onto the unit sphere.
    Over a few hundred km the gnomonic distortion is ~(r/a)^2, under 2 %
    at 900 km; Lloyd removes it."""
    la, lo = np.radians(center_lat), np.radians(center_lon)
    c = np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    e = np.array([-np.sin(lo), np.cos(lo), 0.0])
    n = np.cross(c, e)
    dy = spacing_km * np.sqrt(3) / 2
    nx = int(half_extent_km / spacing_km) + 1
    ny = int(half_extent_km / dy) + 1
    j, i = np.mgrid[-ny:ny + 1, -nx:nx + 1]
    X = (i + 0.5 * (j % 2)) * spacing_km
    Y = j * dy
    P = c + (X.ravel()[:, None] * e + Y.ravel()[:, None] * n) / radius_km
    return _normalize(P)


def _latlon(x):
    return (np.degrees(np.arcsin(np.clip(x[:, 2], -1, 1))),
            np.degrees(np.arctan2(x[:, 1], x[:, 0])))


def initial_points_lattice(seed=20261205):
    """Hexagonal lattices where the target spacing is uniform (the 1.5 km
    box, and the 12 km part of the domain), random tiles elsewhere.

    A purely random start left 12 % of the cells in the 1.5 km box as
    5-7 pairs (dislocations) after 3000 Lloyd iterations (V3a run 1); Lloyd
    does not remove them in any practical number of iterations."""
    # 1.5 km box
    la1, lo1, la2, lo2 = PATCH
    xp = _hex_lattice((la1 + la2) / 2, (lo1 + lo2) / 2, H_FINE, 260.0)
    lat, lon = _latlon(xp)
    xp = xp[box_distance_km(lat, lon, PATCH) == 0]
    # 12 km part of the domain
    da1, do1, da2, do2 = DOMAIN
    xd = _hex_lattice((da1 + da2) / 2, (do1 + do2) / 2, H_DOMAIN, 1000.0)
    lat, lon = _latlon(xd)
    keep = (box_distance_km(lat, lon, DOMAIN) == 0) & \
        (box_distance_km(lat, lon, PATCH) >= TRANSITION_KM)
    xd = xd[keep]
    # everything else: random tiles
    xr = initial_points(seed)
    lat, lon = _latlon(xr)
    dp = box_distance_km(lat, lon, PATCH)
    dd = box_distance_km(lat, lon, DOMAIN)
    xr = xr[~((dp == 0) | ((dd == 0) & (dp >= TRANSITION_KM)))]
    return np.concatenate([xp, xd, xr])


def _ramp_spacing(d):
    t = np.clip(d / TRANSITION_KM, 0, 1)
    return H_FINE + (H_DOMAIN - H_FINE) * (0.5 - 0.5 * np.cos(np.pi * t))


def _box_contour(d, n=2000):
    """Closed polyline (lat, lon) at distance d km outside the 1.5 km box,
    in the same local metric as box_distance_km: straight offsets of the
    four sides joined by quarter circles round the corners."""
    la1, lo1, la2, lo2 = PATCH
    dd = d / 111.2
    km_lon = lambda lat: 111.2 * np.cos(np.radians(lat))     # noqa: E731
    segs = []
    lon = np.linspace(lo1, lo2, n)                             # north side
    segs.append(np.c_[np.full(n, la2 + dd), lon])
    th = np.linspace(np.pi / 2, 0, n // 4)                     # NE corner
    la = la2 + dd * np.sin(th)
    segs.append(np.c_[la, lo2 + d * np.cos(th) / km_lon(la)])
    lat = np.linspace(la2, la1, n)                             # east side
    segs.append(np.c_[lat, lo2 + d / km_lon(lat)])
    th = np.linspace(0, -np.pi / 2, n // 4)                    # SE corner
    la = la1 + dd * np.sin(th)
    segs.append(np.c_[la, lo2 + d * np.cos(th) / km_lon(la)])
    lon = np.linspace(lo2, lo1, n)                             # south side
    segs.append(np.c_[np.full(n, la1 - dd), lon])
    th = np.linspace(-np.pi / 2, -np.pi, n // 4)               # SW corner
    la = la1 + dd * np.sin(th)
    segs.append(np.c_[la, lo1 + d * np.cos(th) / km_lon(la)])
    lat = np.linspace(la1, la2, n)                             # west side
    segs.append(np.c_[lat, lo1 - d / km_lon(lat)])
    th = np.linspace(np.pi, np.pi / 2, n // 4)                 # NW corner
    la = la2 + dd * np.sin(th)
    segs.append(np.c_[la, lo1 + d * np.cos(th) / km_lon(la)])
    return np.concatenate(segs)


def ring_rows():
    """Seeds for the transition ring as rows that follow the box outline,
    each row at the local target spacing, alternate rows staggered by half
    a spacing (variant D of test V3c)."""
    out = []
    d = 0.5 * H_FINE
    k = 0
    while d < TRANSITION_KM:
        h = _ramp_spacing(d)
        c = _box_contour(d)
        lat_m = 0.5 * (c[1:, 0] + c[:-1, 0])
        ds = np.hypot(np.diff(c[:, 0]) * 111.2,
                      np.diff(c[:, 1]) * 111.2 * np.cos(np.radians(lat_m)))
        s = np.concatenate([[0], np.cumsum(ds)])
        n = max(3, int(round(s[-1] / h)))
        sp = (np.arange(n) + 0.5 * (k % 2)) * s[-1] / n
        la = np.interp(sp, s, c[:, 0])
        lo = np.interp(sp, s, c[:, 1])
        out.append(np.c_[la, lo])
        d += _ramp_spacing(d + 0.5 * h) * np.sqrt(3) / 2
        k += 1
    ll = np.concatenate(out)
    la, lo = np.radians(ll[:, 0]), np.radians(ll[:, 1])
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo),
                     np.sin(la)], 1)


def initial_points_rows(seed=20261205):
    """As initial_points_lattice, but the transition ring is seeded with
    ring_rows() instead of random points."""
    x = initial_points_lattice(seed)
    lat, lon = _latlon(x)
    dp = box_distance_km(lat, lon, PATCH)
    dd = box_distance_km(lat, lon, DOMAIN)
    ring = (dp > 0) & (dp < TRANSITION_KM) & (dd == 0)
    return np.concatenate([x[~ring], ring_rows()])


# --- Lloyd with density -----------------------------------------------------
def delaunay(x):
    from scipy.spatial import ConvexHull
    return _orient_ccw(x, ConvexHull(x).simplices)


def lloyd_density(x, iterations=2000, retri=10, log_every=100, tol=1e-4,
                  retri_move=0.02):
    """Density-weighted Lloyd. Stops when the largest move is below `tol`
    of the local target spacing, or after `iterations`.

    The triangulation is recomputed every iteration while any point still
    moves more than `retri_move` of its spacing, and every `retri` iterations
    after that. Holding it fixed for 10 iterations from the random start made
    the largest move grow to 9 spacings within 20 iterations (stale,
    non-Delaunay triangles give wild circumcentres); re-triangulating every
    iteration converged (probe, 2026-12-05)."""
    n = len(x)
    t0 = time.time()
    hist = []
    last = np.inf
    for it in range(1, iterations + 1):
        if it == 1 or last > retri_move or it % retri == 0:
            f = delaunay(x)
        cell, area, cent = _kite_pieces(x, f)
        cn = _normalize(cent)
        w = area * spacing_at(cn) ** -4.0
        acc = np.stack([np.bincount(cell, w * cn[:, d], minlength=n)
                        for d in range(3)], 1)
        xn = _normalize(acc)
        move = arc_length(x, xn) * EARTH_RADIUS / 1e3 / spacing_at(x)
        x = xn
        last = float(move.max())
        if it % log_every == 0 or it == 1:
            hist.append((it, float(move.max()), float(np.median(move)),
                         time.time() - t0))
            print(f"  lloyd {it}: max move {move.max():.2e} h, median "
                  f"{np.median(move):.2e} h, {time.time()-t0:.0f} s",
                  flush=True)
        if move.max() < tol:
            break
    return x, delaunay(x), it, hist


def build(iterations=2000, seeding="lattice"):
    if seeding == "lattice":
        x = initial_points_lattice()
    elif seeding == "rows":
        x = initial_points_rows()
    elif seeding.endswith(".npz"):               # continue from a saved mesh
        x = np.load(seeding)["xCell"]
    else:
        x = initial_points()
    print(f"initial points: {len(x)}", flush=True)
    x, f, it, hist = lloyd_density(x, iterations)
    return VoronoiMesh(x, f), it, hist


if __name__ == "__main__":
    out = sys.argv[1]
    its = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    seeding = sys.argv[3] if len(sys.argv) > 3 else "lattice"
    if len(sys.argv) > 4:                        # transition width, km
        TRANSITION_KM = float(sys.argv[4])
    t0 = time.time()
    m, it, hist = build(its, seeding)
    m.save(out)
    print(f"saved {out}: {m.nCells} cells, {it} iterations, "
          f"{time.time()-t0:.0f} s")
