"""
shapes.py - 3D point clouds for the MiniDisk -> MaxDist pipeline.

    create_set(shape, size, ...)   dispatcher: one shape, optional prism extrusion, elongation
    <shape>_case(size, ...)        one procedure per shape
    read_points_pts / write_points_pts   gener-points file format (shared with M&B)

All clouds are 3D. Planar shapes (PRISM_BASES) exist only as the base of a prism
(z uniform in [-z_height/2, z_height/2]).
Randomness: np.random global state only (seeded by the caller for each repetition).
Every procedure returns a list of tuples of np.float64.
The sequence of np.random calls of each shape is part of its definition: changing it
changes the clouds drawn from a given seed.
"""
import math
import os
from itertools import combinations
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

Point = Tuple[float, ...]

# ---------------------------------------------------------------- shape names
# The string values appear in result files, file names and .pts headers: keep them.
square, Gaussian, disk, annulus, ring = 'square', 'Gaussian', 'disk', 'annulus', 'ring'
triangle, pentagon, hexagon, triangle_creux = 'triangle', 'pentagon', 'hexagon', 'triangle_creux'
tetrahedron, octahedron, cone, cone_creux = 'tetrahedron', 'octahedron', 'cone', 'cone_creux'
reuleaux, faces, worst, worst_tetra, worst_tetra_without = 'reuleaux', 'faces', 'worst', 'worst_tetra', 'worst_tetra_without'
meissner_sommet, meissner_face, reuleaux_rev = 'meissner_sommet', 'meissner_face', 'reuleaux_rev'
sphere_tetra, sphere_paires = 'sphere_tetra', 'sphere_paires'
hexagone_creux, cube_peau, octaedre_peau = 'hexagone_creux', 'cube_peau', 'octaedre_peau'
cercle, cercle_apex = 'cercle', 'cercle_apex'
fou = 'fou'           # surface of revolution of a profile of REVOLUTION_PROFILES (17/11/2026)
fichier = 'fichier'   # pseudo-shape: points read from a .pts file

WIDTH_SHAPES = {annulus, ring, reuleaux, faces, cone_creux, triangle_creux,
                meissner_sommet, meissner_face, reuleaux_rev,
                hexagone_creux, cube_peau, octaedre_peau, cercle, cercle_apex, fou}
RADIUS_SHAPES = {worst, worst_tetra, worst_tetra_without,
                 sphere_tetra, sphere_paires}   # sphere_*: 'radius' = cap half-angle in degrees
PRISM_BASES = {square, Gaussian, disk, annulus, ring, triangle, pentagon, hexagon, triangle_creux,
               hexagone_creux}
PLANAR_ONLY = {triangle, pentagon, hexagon, triangle_creux, hexagone_creux}   # no 3D version: prism required
Z_CIRC = 'circ'            # z_height value: prism height = diameter of the circle circumscribed to the base
NO_ELONGATION = {worst, worst_tetra, fichier}

DIM = 3                    # theoretical invariant: every cloud produced here is 3D
_TOL = 1.000000000001      # empirical, tunable: relative tolerance of membership tests (= pipeline Precision)
_AXIS_MIN_NORM = 1.e-6     # empirical, tunable: smallest accepted norm of the elongation axis
_BATCH_MIN = 1000          # empirical, tunable: minimum batch size of rejection sampling

_SIMPLEX_2D = [(0.0, 1 / np.sqrt(3)), (-0.5, -1 / (2 * np.sqrt(3))), (0.5, -1 / (2 * np.sqrt(3)))]
_SIMPLEX_3D = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]   # regular tetrahedron, centroid 0
_HEXAGON_R = 0.5                                  # circumradius of 'hexagon' and 'hexagone_creux'
_PENTAGON_R = 0.6 / (2 * np.sin(np.pi / 5))       # circumradius of 'pentagon' (side 0.6)
_RING_R = 0.4                                     # nominal radius of 'annulus', 'ring', 'cercle'
_APEX_Z = 2 * _RING_R                             # 'cercle_apex': apex height = 2 x radius, as 'cone_creux'


# ================================================================ dispatcher
def create_set(shape: str, size: int, width: Optional[float] = None, radius: Optional[float] = None,
               z_height: Optional[Union[float, str]] = None, elongation: float = 1,
               elong_axis: Sequence[float] = (1.0, 0.0, 0.0),
               points_path: Optional[str] = None) -> List[Point]:
    """
    Draws (or reads) one 3D cloud of 'size' points.
      width       shapes of WIDTH_SHAPES (relative thickness / noise)
      radius      shapes of RADIUS_SHAPES (cluster radius; cap half-angle in degrees for sphere_*)
      z_height    prism height for PRISM_BASES (None: no prism) and for 'reuleaux'
                  (None or 0: tetrahedral Reuleaux, otherwise extruded Reuleaux triangle);
                  Z_CIRC: height = nominal circumscribed diameter of the base (prism_circ_height)
      elongation  factor along elong_axis, applied to every shape except NO_ELONGATION
      points_path 'fichier' only: file to read
    Parameters:
        shape, size, width, radius, z_height, elongation, elong_axis, points_path   as above
    Returns:
        list of 'size' 3D points (tuples of np.float64)
    Raises ValueError on unknown shape or missing/inconsistent parameters.
    Side effects: consumes np.random; reads points_path for 'fichier'.
    """
    _check_size(size)
    if shape in WIDTH_SHAPES:
        _check_nonneg(width, "width", shape)
    if shape in RADIUS_SHAPES:
        _check_nonneg(radius, "radius", shape)

    if shape in PRISM_BASES:
        prism = z_height is not None
    elif shape == reuleaux:
        prism = z_height not in (None, 0)
    else:
        prism = False
    if shape in PLANAR_ONLY and not prism:
        raise ValueError(f"create_set: '{shape}' is planar, it needs z_height (prism)")
    if isinstance(z_height, str):
        if z_height != Z_CIRC:
            raise ValueError(f"create_set: z_height must be a number, None or {Z_CIRC!r}, got {z_height!r}")
        if prism:
            z_height = prism_circ_height(shape)
    dim = 2 if prism else DIM

    if shape == square:
        points = square_case(size, dim)
    elif shape == Gaussian:
        points = gaussian_case(size, dim)
    elif shape == disk:
        points = disk_case(size, dim)
    elif shape == annulus:
        points = annulus_case(size, dim, width)
    elif shape == ring:
        points = ring_case(size, dim, width)
    elif shape == triangle:
        points = triangle_case(size)
    elif shape == triangle_creux:
        points = hollow_triangle_case(size, width)
    elif shape == pentagon:
        points = polygon_case(size, 5, _PENTAGON_R)
    elif shape == hexagon:
        points = polygon_case(size, 6, _HEXAGON_R)
    elif shape == tetrahedron:
        points = tetrahedron_case(size)
    elif shape == octahedron:
        points = octahedron_case(size)
    elif shape == cone:
        points = cone_case(size)
    elif shape == cone_creux:
        points = hollow_cone_case(size, width)
    elif shape == reuleaux:
        points = reuleaux_case(size, width, planar=prism)
    elif shape == faces:
        points = faces_case(size, width)
    elif shape == worst:
        # planar configuration embedded in z = 0 (its 3D minimum ball is its 2D minimum circle)
        points = [(np.float64(x), np.float64(y), np.float64(0.0)) for x, y in worst_case(size, radius)]
    elif shape == worst_tetra:
        points = worst_tetra_case(size, radius)
    elif shape == worst_tetra_without:
        points = worst_tetra_without_case(size, radius)
    elif shape in (meissner_sommet, meissner_face):
        points = meissner_case(size, 'vertex' if shape == meissner_sommet else 'face', width)
    elif shape == reuleaux_rev:
        points = reuleaux_revolution_case(size, width)
    elif shape == sphere_tetra:
        points = sphere_caps_case(size, _TETRA_AXES, radius, max_half_angle=_TETRA_MAX_HALF_ANGLE)
    elif shape == sphere_paires:
        points = sphere_caps_case(size, _PAIRS_AXES, radius)
    elif shape == hexagone_creux:
        points = hollow_polygon_case(size, 6, _HEXAGON_R, width)
    elif shape == cube_peau:
        points = cube_skin_case(size, width)
    elif shape == octaedre_peau:
        points = octahedron_skin_case(size, width)
    elif shape in (cercle, cercle_apex):
        points = circle_case(size, width, apex=(shape == cercle_apex))
    elif shape in REVOLUTION_PROFILES:
        profile, closed_bottom = REVOLUTION_PROFILES[shape]
        points = revolution_case(size, profile, closed_bottom, width)
    elif shape == fichier:
        if points_path is None:
            raise ValueError("create_set: shape 'fichier' needs points_path")
        if elongation != 1:
            # theoretical invariant: points read must stay bit-identical to the file (M&B comparison)
            raise ValueError(f"create_set: shape 'fichier' needs elongation 1, got {elongation}")
        points = read_points_pts(points_path, size)
    else:
        raise ValueError(f"create_set: unknown shape {shape!r}")

    if prism:
        z = np.random.uniform(-z_height / 2.0, z_height / 2.0, size)
        points = [(x, y, zc) for (x, y), zc in zip(points, z)]

    # Applied even for elongation == 1 (may change the last bits): kept as is, part of the clouds.
    if shape not in NO_ELONGATION:
        points = apply_elongation(points, elongation, elong_axis)
    return points


def reuleaux_variant(z_height: Optional[Union[float, str]]) -> str:
    """
    Text of the 'reuleaux' variant drawn for z_height (results header).
    Parameters:
        z_height    prism height (None or 0: tetrahedral variant)
    Returns:
        description string
    No side effects.
    """
    return "3D (tetrahedral)" if z_height in (None, 0) else "prism (2D Reuleaux triangle extruded along z)"


def prism_circ_height(shape: str) -> float:
    """
    Prism height for z_height = Z_CIRC: diameter of the circle circumscribed to the base,
    nominal (width ignored: a band of width W widens the shape by W at most).
    Parameters:
        shape   a shape of PRISM_BASES, or 'reuleaux'
    Returns:
        the height
    Raises ValueError for 'Gaussian' (unbounded base) and for any other shape.
    No side effects.
    """
    heights = {
        square: math.sqrt(2.0),                   # [-0.5, 0.5]^2
        disk: 1.0,                                # radius 0.5
        annulus: 2 * _RING_R,
        ring: 2 * _RING_R,
        triangle: 2 / math.sqrt(3.0),             # _SIMPLEX_2D: unit side, circumradius 1/sqrt 3
        triangle_creux: 2 / math.sqrt(3.0),
        reuleaux: 2 / math.sqrt(3.0),             # Reuleaux triangle on _SIMPLEX_2D: vertices farthest
        pentagon: 2 * float(_PENTAGON_R),
        hexagon: 2 * _HEXAGON_R,
        hexagone_creux: 2 * _HEXAGON_R,
    }
    if shape not in heights:
        raise ValueError(f"prism_circ_height: no circumscribed height for {shape!r} "
                         f"(z_height={Z_CIRC!r} needs a bounded prism base)")
    return heights[shape]


def _check_size(size: int) -> None:
    """
    Parameters:
        size    value to check
    Returns: nothing; raises ValueError unless size is an integer >= 0.
    No side effects.
    """
    if not isinstance(size, (int, np.integer)) or size < 0:
        raise ValueError(f"size must be an integer >= 0, got {size!r}")


def _check_nonneg(x: Optional[float], name: str, shape: str) -> None:
    """
    Parameters:
        x       value to check
        name    parameter name (message)
        shape   shape name (message)
    Returns: nothing; raises ValueError unless x is a finite real >= 0.
    No side effects.
    """
    if not (isinstance(x, (int, float, np.floating)) and math.isfinite(x) and x >= 0):
        raise ValueError(f"create_set: shape '{shape}' needs a finite {name} >= 0, got {x!r}")


# ================================================================ elongation
def apply_elongation(points: List[Point], elongation: float, axis: Sequence[float]) -> List[Point]:
    """
    Multiplies the component of each point along 'axis' (normalized here) by 'elongation';
    the perpendicular component is unchanged.
    Parameters:
        points      3D points
        elongation  factor along the axis
        axis        3 components, any norm >= _AXIS_MIN_NORM
    Returns:
        new list of points (tuples)
    Raises ValueError if axis is not 3D or (near) zero. No side effects (new list).
    """
    if len(axis) != DIM:
        raise ValueError(f"apply_elongation: axis has {len(axis)} components, expected {DIM}")
    axis = np.array(axis, dtype=float)
    norm = np.linalg.norm(axis)
    if norm < _AXIS_MIN_NORM:
        raise ValueError("apply_elongation: axis must not be zero")
    axis = axis / norm
    result = []
    for P in points:
        p = np.array(P, dtype=float)
        par = np.dot(p, axis) * axis
        perp = p - par
        result.append(tuple(perp + par * elongation))
    return result


# ================================================================ boxes and balls (dim 2: prism base)
def square_case(size: int, dim: int) -> List[Point]:
    """
    Uniform in the cube [-0.5, 0.5]^dim.
    Parameters:
        size    number of points
        dim     2 (prism base) or 3
    Returns:
        list of 'size' tuples of dim values
    Side effect: consumes np.random.
    """
    array = np.zeros((size, dim), dtype=float)
    for d in range(dim):
        array[:, d] = list(np.random.random(size) - 0.5)
    return [tuple(array[i, :]) for i in range(size)]


def gaussian_case(size: int, dim: int) -> List[Point]:
    """
    Isotropic normal, standard deviation 0.15.
    Parameters:
        size    number of points
        dim     2 (prism base) or 3
    Returns:
        list of 'size' tuples of dim values
    Side effect: consumes np.random.
    """
    array = np.zeros((size, dim), dtype=float)
    for d in range(dim):
        array[:, d] = list(np.random.normal(0, 0.15, size))
    return [tuple(array[i, :]) for i in range(size)]


def disk_case(size: int, dim: int) -> List[Point]:
    """
    Uniform in the ball of radius 0.5, by rejection from the cube (one full batch per round).
    Parameters:
        size    number of points
        dim     2 (prism base) or 3
    Returns:
        list of 'size' tuples of dim values
    Side effect: consumes np.random.
    """
    points = []
    array = np.zeros((size, dim), dtype=float)
    while len(points) < size:
        for d in range(dim):
            array[:, d] = list(np.random.random(size) - 0.5)
        for i in range(size):
            if len(points) >= size:
                break
            r_squared = 0
            for d in range(dim):
                r_squared += array[:, d][i] ** 2   # '** 2' kept: x*x may differ by 1 ulp at the boundary
            if r_squared <= 0.25:
                points += [tuple(array[:, d][i] for d in range(dim))]
    return points


def annulus_case(size: int, dim: int, width: float) -> List[Point]:
    """
    Thick spherical shell: isotropic direction, radius ~ N(0.4, 0.4 * width).
    Parameters:
        size    number of points
        dim     2 (prism base) or 3
        width   relative standard deviation of the radius
    Returns:
        list of 'size' tuples of dim values
    Side effect: consumes np.random.
    """
    direction = np.random.normal(0, 1, (size, dim))
    direction /= np.linalg.norm(direction, axis=1, keepdims=True)
    radius = np.random.normal(0.4, 0.4 * width, size)
    return [tuple(p) for p in radius[:, None] * direction]


def ring_case(size: int, dim: int, width: float) -> List[Point]:
    """
    Thin spherical shell: isotropic direction, radius ~ U(0.4 - width/2, 0.4 + width/2).
    Parameters:
        size    number of points
        dim     2 (prism base) or 3
        width   thickness of the shell
    Returns:
        list of 'size' tuples of dim values
    Side effect: consumes np.random.
    """
    direction = np.random.normal(0, 1, (size, dim))
    direction /= np.linalg.norm(direction, axis=1, keepdims=True)
    radius = np.random.random(size) * width + 0.4 - width / 2
    return [tuple(p) for p in radius[:, None] * direction]


def circle_case(size: int, width: float, apex: bool) -> List[Point]:
    """
    Circle of 'ring' (2D, radius _RING_R, thickness width) in the plane z = 0; with apex, the
    last point is the apex (0, 0, _APEX_Z) and the size - 1 others are on the circle.
    theoretical invariant: with width 0 every circle point is at the same distance
    sqrt(_RING_R^2 + _APEX_Z^2) > 2 _RING_R from the apex (diameter apex - circle).
    Parameters:
        size    number of points (>= 2 with apex)
        width   thickness of the circle (as ring_case)
        apex    add the apex as last point
    Returns:
        list of 'size' 3D tuples
    Raises ValueError if apex and size < 2.
    Side effect: consumes np.random (ring_case on the circle points only).
    """
    if apex and size < 2:
        raise ValueError(f"circle_case: the apex needs size >= 2, got {size}")
    n = size - 1 if apex else size
    points = [(x, y, np.float64(0.0)) for x, y in ring_case(n, 2, width)]
    if apex:
        points.append((np.float64(0.0), np.float64(0.0), np.float64(_APEX_Z)))
    return points


# ================================================================ planar polygons (prism bases)
def triangle_case(size: int) -> List[Point]:
    """
    Uniform in the unit equilateral triangle (2D).
    Parameters:
        size    number of points
    Returns:
        list of 'size' 2D tuples
    Side effect: consumes np.random.
    """
    A, B, C = _SIMPLEX_2D
    u = np.random.random(size)
    v = np.random.random(size)
    mask = (u + v) > 1
    u[mask] = 1 - u[mask]
    v[mask] = 1 - v[mask]
    xs = A[0] + u * (B[0] - A[0]) + v * (C[0] - A[0])
    ys = A[1] + u * (B[1] - A[1]) + v * (C[1] - A[1])
    return list(zip(xs, ys))


def hollow_triangle_case(size: int, width: float) -> List[Point]:
    """
    Band along the 3 edges of 'triangle' (2D): random edge, uniform position on it,
    perpendicular offset ~ U(-width/2, width/2).
    Parameters:
        size    number of points
        width   width of the band
    Returns:
        list of 'size' 2D tuples
    Side effect: consumes np.random.
    """
    A, B, C = (np.array(v) for v in _SIMPLEX_2D)
    edges = [(A, B), (A, C), (B, C)]
    edge_idx = np.random.randint(0, 3, size)
    t = np.random.random(size)
    offset = (np.random.random(size) - 0.5) * width
    xs = np.empty(size)
    ys = np.empty(size)
    for e, (P, Q) in enumerate(edges):
        mask = edge_idx == e
        if mask.sum() == 0:
            continue
        edge_vec = Q - P
        tangent = edge_vec / np.linalg.norm(edge_vec)
        normal = np.array([-tangent[1], tangent[0]])
        pts = P + t[mask, None] * edge_vec + offset[mask, None] * normal
        xs[mask] = pts[:, 0]
        ys[mask] = pts[:, 1]
    return list(zip(xs, ys))


def polygon_case(size: int, n_sides: int, circumradius: float) -> List[Point]:
    """
    Uniform in a regular polygon (2D, first vertex on +y): random fan triangle
    (centre, V_k, V_k+1), uniform point in it.
    Parameters:
        size            number of points
        n_sides         number of sides
        circumradius    distance from the centre to a vertex
    Returns:
        list of 'size' 2D tuples
    Side effect: consumes np.random.
    """
    angles = np.pi / 2 + np.arange(n_sides) * 2 * np.pi / n_sides
    Vx = circumradius * np.cos(angles)
    Vy = circumradius * np.sin(angles)
    idx = np.random.randint(0, n_sides, size)
    idx_next = (idx + 1) % n_sides
    u = np.random.random(size)
    v = np.random.random(size)
    mask = (u + v) > 1
    u[mask] = 1 - u[mask]
    v[mask] = 1 - v[mask]
    xs = u * Vx[idx] + v * Vx[idx_next]
    ys = u * Vy[idx] + v * Vy[idx_next]
    return list(zip(xs, ys))


def hollow_polygon_case(size: int, n_sides: int, circumradius: float, width: float) -> List[Point]:
    """
    Band along the sides of the regular polygon of polygon_case (2D, first vertex on +y):
    random side (all of the same length), uniform position on it, perpendicular offset
    ~ U(-width/2, width/2); np.random calls in the order of hollow_triangle_case.
    Parameters:
        size            number of points
        n_sides         number of sides
        circumradius    distance from the centre to a vertex
        width           width of the band
    Returns:
        list of 'size' 2D tuples
    Side effect: consumes np.random.
    """
    angles = np.pi / 2 + np.arange(n_sides) * 2 * np.pi / n_sides
    V = np.stack([circumradius * np.cos(angles), circumradius * np.sin(angles)], axis=1)
    edge_idx = np.random.randint(0, n_sides, size)
    t = np.random.random(size)
    offset = (np.random.random(size) - 0.5) * width
    P = V[edge_idx]
    edge_vec = V[(edge_idx + 1) % n_sides] - P
    tangent = edge_vec / np.linalg.norm(edge_vec, axis=1, keepdims=True)
    normal = np.stack([-tangent[:, 1], tangent[:, 0]], axis=1)
    pts = P + t[:, None] * edge_vec + offset[:, None] * normal
    return list(zip(pts[:, 0], pts[:, 1]))


# ================================================================ 3D solids
def tetrahedron_case(size: int) -> List[Point]:
    """
    Uniform in the regular tetrahedron _SIMPLEX_3D (circumradius sqrt 3), one rejection per point.
    Parameters:
        size    number of points
    Returns:
        list of 'size' 3D tuples
    Side effect: consumes np.random.
    """
    R = math.sqrt(3)
    verts = [np.array(v, dtype=float) for v in _SIMPLEX_3D]
    half_spaces = []
    for face_idx in combinations(range(4), 3):
        A, B, C = (verts[i] for i in face_idx)
        n = np.cross(B - A, C - A)
        offset = np.dot(n, A)
        if np.dot(n, np.zeros(3)) > offset:          # orient so that the centroid (0) is inside
            n, offset = -n, -offset
        half_spaces.append((n, offset))
    points = []
    while len(points) < size:
        p = np.random.uniform(-R, R, 3)
        if np.dot(p, p) > R * R:
            continue
        if all(np.dot(n, p) <= off for n, off in half_spaces):
            points.append(tuple(p))
    return points


def octahedron_case(size: int) -> List[Point]:
    """
    Uniform in the L1 unit ball |x|+|y|+|z| <= 1, one rejection per point.
    Parameters:
        size    number of points
    Returns:
        list of 'size' 3D tuples
    Side effect: consumes np.random.
    """
    R = 1.0
    points = []
    while len(points) < size:
        p = np.random.uniform(-R, R, 3)
        if np.dot(p, p) > R * R:
            continue
        if abs(p[0]) + abs(p[1]) + abs(p[2]) <= R:
            points.append(tuple(p))
    return points


def cone_case(size: int) -> List[Point]:
    """
    Uniform in a solid cone, axis z, base radius 1, height 2, centred on its centroid
    (base at z = -H/4). Rejection by batches.
    Parameters:
        size    number of points
    Returns:
        list of 'size' 3D tuples
    Side effect: consumes np.random.
    """
    R_base, H = 1.0, 2.0
    z_base = -H / 4.0
    points = []
    while len(points) < size:
        p = np.random.uniform([-R_base, -R_base, z_base], [R_base, R_base, z_base + H], (size, 3))
        z_rel = p[:, 2] - z_base
        r_max = R_base * (1 - z_rel / H)
        within = (z_rel >= 0) & (z_rel <= H) & (p[:, 0] ** 2 + p[:, 1] ** 2 <= r_max ** 2)
        points.extend(p[within].tolist())
    return [tuple(np.float64(c) for c in p) for p in points[:size]]


def hollow_cone_case(size: int, width: float) -> List[Point]:
    """
    Surface of 'cone' (lateral side + base disk, chosen in proportion to their areas),
    area-uniform, plus isotropic noise N(0, width * R_base).
    Parameters:
        size    number of points
        width   relative standard deviation of the noise
    Returns:
        list of 'size' 3D tuples
    Side effect: consumes np.random.
    """
    R_base, H = 1.0, 2.0
    z_base = -H / 4.0
    side_area = np.pi * R_base * np.hypot(R_base, H)
    base_area = np.pi * R_base ** 2
    on_side = np.random.random(size) < side_area / (side_area + base_area)
    theta = np.random.uniform(0, 2 * np.pi, size)
    t = np.sqrt(np.random.random(size))                # side: 0 = apex, 1 = base
    r_side = R_base * t
    z_side = z_base + H * (1 - t)
    r_base = R_base * np.sqrt(np.random.random(size))
    r = np.where(on_side, r_side, r_base)
    z = np.where(on_side, z_side, np.full(size, z_base))
    base_pts = np.stack([r * np.cos(theta), r * np.sin(theta), z], axis=1)
    noise = np.random.normal(0.0, width * R_base, (size, 3))
    return [tuple(p) for p in (base_pts + noise)]


# ================================================================ polyhedron skins (uniform normal offset)
def cube_skin_case(size: int, width: float) -> List[Point]:
    """
    The 6 faces of the cube [-0.5, 0.5]^3 of 'square' (3D), area-uniform (random face, uniform
    point on it), plus an outward normal offset ~ U(-width/2, width/2).
    np.random calls: face, then the 3 coordinates, then the offset.
    Parameters:
        size    number of points
        width   thickness of the skin
    Returns:
        list of 'size' 3D tuples
    Side effect: consumes np.random.
    """
    face = np.random.randint(0, 6, size)               # axis = face // 2, side = face % 2
    q = np.random.random((size, DIM)) - 0.5
    offset = (np.random.random(size) - 0.5) * width
    axis = face // 2
    sign = np.where(face % 2 == 0, -1.0, 1.0)
    q[np.arange(size), axis] = sign * (0.5 + offset)
    return _to_tuples(q)


def octahedron_skin_case(size: int, width: float) -> List[Point]:
    """
    The 8 faces |x| + |y| + |z| = 1 of 'octahedron', area-uniform (random face = octant,
    uniform barycentric coordinates as faces_case), plus an outward normal offset
    ~ U(-width/2, width/2) (normal = signs / sqrt 3).
    np.random calls: face, then the barycentric coordinates, then the offset.
    Parameters:
        size    number of points
        width   thickness of the skin
    Returns:
        list of 'size' 3D tuples
    Side effect: consumes np.random.
    """
    face = np.random.randint(0, 8, size)               # bit k: sign of coordinate k
    bary = np.random.exponential(1.0, (size, DIM))
    bary /= bary.sum(axis=1, keepdims=True)            # uniform on the triangle (e1, e2, e3)
    offset = (np.random.random(size) - 0.5) * width
    signs = np.stack([np.where((face >> k) & 1, -1.0, 1.0) for k in range(DIM)], axis=1)
    q = signs * bary + offset[:, None] * signs / math.sqrt(3.0)
    return _to_tuples(q)


# ================================================================ hollow simplex shapes
def reuleaux_case(size: int, width: float, planar: bool) -> List[Point]:
    """
    Naive Reuleaux shell: intersection of the balls of radius w (edge) centred at the
    simplex vertices, surface only, radial thickness N(0, width) relative to w.
    Not of exactly constant width (~2.5 % defect in 3D, see meissner_case).
    planar=True: Reuleaux triangle (2D, prism base); otherwise tetrahedral (3D).
    Parameters:
        size    number of points
        width   relative standard deviation of the radius
        planar  2D (prism base) or 3D
    Returns:
        list of 'size' tuples (2D or 3D)
    Side effect: consumes np.random.
    """
    verts_arr = np.array(_SIMPLEX_2D if planar else _SIMPLEX_3D, dtype=float)
    n_verts, dim = verts_arr.shape
    w = np.linalg.norm(verts_arr[1] - verts_arr[0])
    points = []
    batch = max(size, _BATCH_MIN)
    while len(points) < size:
        idx = np.random.randint(0, n_verts, batch)                  # vertex generating the patch
        direction = np.random.normal(0, 1, (batch, dim))
        direction /= np.linalg.norm(direction, axis=1, keepdims=True)
        radius = w * (1 + np.random.normal(0, width, batch))
        candidates = verts_arr[idx] + radius[:, None] * direction
        dists = np.linalg.norm(candidates[:, None, :] - verts_arr[None, :, :], axis=2)
        # kept if inside the balls of the OTHER vertices (its own ball sets the radius)
        other_ok = np.ones(batch, dtype=bool)
        for j in range(n_verts):
            other_ok &= (idx == j) | (dists[:, j] <= w * _TOL)
        for k in range(batch):
            if other_ok[k]:
                if len(points) < size:
                    points.append(tuple(candidates[k]))
                else:
                    break
    return points


def faces_case(size: int, width: float) -> List[Point]:
    """
    The 4 triangular faces of the tetrahedron _SIMPLEX_3D, area-uniform, plus
    isotropic noise N(0, width * w) (w = edge).
    Parameters:
        size    number of points
        width   relative standard deviation of the noise
    Returns:
        list of 'size' 3D tuples
    Side effect: consumes np.random.
    """
    verts_arr = np.array(_SIMPLEX_3D, dtype=float)
    n_verts = len(verts_arr)
    w = np.linalg.norm(verts_arr[1] - verts_arr[0])
    facets = list(combinations(range(n_verts), n_verts - 1))
    facets_lookup = np.array([[verts_arr[i] for i in f] for f in facets])   # (n_facets, 3, 3)
    facet_verts = facets_lookup[np.random.randint(0, len(facets), size)]
    bary = np.random.exponential(1.0, (size, n_verts - 1))
    bary /= bary.sum(axis=1, keepdims=True)                     # uniform barycentric coordinates
    base = np.einsum('sd,sdk->sk', bary, facet_verts)
    noise = np.random.normal(0.0, width * w, (size, DIM))
    return [tuple(p) for p in (base + noise)]


# ================================================================ adversarial clusters
def worst_case(size: int, radius: float) -> List[Tuple[float, float]]:
    """
    Planar worst case: 3 uniform disk clusters of radius 'radius' near an equilateral
    triangle, plus the isolated pair that sets the diameter. Returns 2D points
    (create_set embeds them in z = 0). Beyond radius ~0.0198 a cluster point may exceed
    the pair by < 3e-4 (accepted, no guard).
    Parameters:
        size    number of points (pair included)
        radius  cluster radius
    Returns:
        list of 'size' 2D tuples
    Side effect: consumes np.random.
    """
    dx = 0.0500
    v = math.sqrt(3) / 2
    centers = [(5 - v - dx, 4.5), (5, 6.05), (5 + v + dx, 4.5)]
    points = []
    for i in range(3):
        count = 0
        while count < size / 3 and len(points) < size - 2:
            angle = np.random.random() * 2 * math.pi
            r = radius * math.sqrt(np.random.random())
            points += [(centers[i][0] + r * math.cos(angle), centers[i][1] + r * math.sin(angle))]
            count += 1
    points += [(4, 5), (6, 5)]
    return [(x / 2 - 2.5, y / 2 - 2.65) for x, y in points]


def worst_tetra_case(size: int, radius: float) -> List[Point]:
    """
    3D worst case: 4 uniform ball clusters of radius 'radius' at the vertices of
    _SIMPLEX_3D, plus 2 isolated points +-R*u on the circumsphere (same minimum ball).
    u is rejected near any vertex direction or its antipode, so that the isolated
    pair stays the diameter.
    Parameters:
        size    number of points (pair included)
        radius  cluster radius
    Returns:
        list of 'size' 3D tuples
    Side effect: consumes np.random.
    """
    cos_threshold = 0.95   # empirical, tunable: strict safety needs ~0.977
    R = math.sqrt(3)
    verts = np.array(_SIMPLEX_3D, dtype=float)
    verts_dir = verts / R
    points = []
    for i in range(4):
        count = 0
        while count < size / 4 and len(points) < size - 2:
            direction = np.random.normal(0, 1, 3)
            direction /= np.linalg.norm(direction)
            r = radius * np.random.random() ** (1.0 / 3.0)
            points.append(tuple(verts[i] + r * direction))
            count += 1
    while True:
        u = np.random.normal(0, 1, 3)
        u /= np.linalg.norm(u)
        if all(abs(np.dot(u, v)) < cos_threshold for v in verts_dir):
            break
    points += [tuple(R * u), tuple(-R * u)]
    return points


def worst_tetra_without_case(size: int, radius: float) -> List[Point]:
    """
    worst_tetra without the isolated pair: 4 uniform ball clusters of radius 'radius'
    at the vertices of _SIMPLEX_3D (diameter between two clusters).
    Parameters:
        size    number of points
        radius  cluster radius
    Returns:
        list of 'size' 3D tuples
    Side effect: consumes np.random.
    """
    verts = np.array(_SIMPLEX_3D, dtype=float)
    points = []
    for i in range(4):
        count = 0
        while count < size / 4 and len(points) < size:
            direction = np.random.normal(0, 1, 3)
            direction /= np.linalg.norm(direction)
            r = radius * np.random.random() ** (1.0 / 3.0)
            points.append(tuple(verts[i] + r * direction))
            count += 1
    return points


# ================================================================ caps on a perfect sphere
# Test of the antipodal-pair argument: same sphere, same caps, with or without antipodes.
SPHERE_R = 0.5             # theoretical invariant: sphere radius (diameter ~1, as the gener-points sphere)
_TETRA_AXES = [tuple(np.array(v, dtype=float) / math.sqrt(3)) for v in _SIMPLEX_3D]   # no antipodal pair
_PAIRS_AXES = [(1.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, -1.0, 0.0)]   # two antipodal pairs
# theoretical invariant: two tetrahedral caps contain antipodal points iff arccos(-1/3) + 2 alpha >= 180 deg
_TETRA_MAX_HALF_ANGLE = (180.0 - math.degrees(math.acos(-1.0 / 3.0))) / 2.0   # ~35.26 deg


def sphere_caps_case(size: int, axes: Sequence[Tuple[float, float, float]], half_angle: float,
                     max_half_angle: Optional[float] = None) -> List[Point]:
    """
    Points on the sphere of radius SPHERE_R centred at 0, area-uniform on caps of half-angle
    'half_angle' (degrees) around the unit directions 'axes'; size // len(axes) points per cap,
    the remainder on the first caps. For each cap in turn: cos(theta) ~ U(cos(alpha), 1), then
    azimuth ~ U(0, 2 pi) (order of the np.random calls). Each direction is renormalized, so the
    points lie on the sphere up to rounding.
    Parameters:
        size            number of points
        axes            unit directions of the cap centres
        half_angle      cap half-angle in degrees, > 0
        max_half_angle  exclusive upper bound on half_angle (None: 90 degrees)
    Returns:
        list of 'size' 3D tuples
    Raises ValueError if half_angle is out of range.
    Side effect: consumes np.random.
    """
    upper = 90.0 if max_half_angle is None else max_half_angle
    if not (0.0 < half_angle < upper):
        raise ValueError(f"sphere_caps_case: half-angle {half_angle} deg out of ]0, {upper:.4f}[")
    cos_a = math.cos(math.radians(half_angle))
    k = len(axes)
    blocks = []
    for i, axis in enumerate(axes):
        n = size // k + (1 if i < size % k else 0)
        e = np.array(axis, dtype=float)
        ref = np.array([1.0, 0.0, 0.0]) if abs(e[2]) > 0.9 else np.array([0.0, 0.0, 1.0])
        u, v = _orthonormal_basis(e, ref)
        c = np.random.uniform(cos_a, 1.0, n)
        phi = np.random.uniform(0.0, 2 * math.pi, n)
        s = np.sqrt(np.maximum(0.0, 1.0 - c * c))
        d = c[:, None] * e + (s * np.cos(phi))[:, None] * u + (s * np.sin(phi))[:, None] * v
        d /= np.linalg.norm(d, axis=1, keepdims=True)
        blocks.append(SPHERE_R * d)
    return _to_tuples(np.vstack(blocks)) if blocks else []


# ================================================================ constant width shapes
# Width W = 1 (theoretical diameter 1). Surface only, area-uniform, optional normal noise.
# Spherical piece: part of a sphere of radius W centred at a vertex p; outward normal (q - p) / W.
# Spindle: inner part of a spindle torus of axis e, centre M, generating circle radius rho < W:
#   r(z) = sqrt(W^2 - z^2) - rho; antipode of q (azimuth theta) is y = M + rho * dir(theta + pi),
#   at distance exactly W; outward normal (q - y) / W; area element W (1 - rho / sqrt(W^2 - z^2)) dz dtheta.
W = 1.0                    # theoretical invariant: constant width = theoretical diameter


def _sample_spindle_z(n: int, rho: float, z_min: float, z_max: float) -> np.ndarray:
    """
    n values of z in [z_min, z_max] with density proportional to 1 - rho / sqrt(W^2 - z^2),
    by rejection. Needs 0 <= rho < W and |z| < W.
    Parameters:
        n               number of values
        rho             radius of the generating circle
        z_min, z_max    interval of z
    Returns:
        array of n values
    Raises ValueError if the density is zero at its maximum.
    Side effect: consumes np.random.
    """
    def f(z):
        """
        Parameters:
            z   array of heights (|z| < W)
        Returns: unnormalized density 1 - rho / sqrt(W^2 - z^2).
        No side effects.
        """
        return 1.0 - rho / np.sqrt(W * W - z * z)
    z0 = 0.0 if z_min <= 0.0 <= z_max else min(abs(z_min), abs(z_max))
    f_max = float(f(np.array([z0]))[0])
    if not f_max > 0:
        raise ValueError(f"_sample_spindle_z: zero density (rho={rho}, z0={z0})")
    out = np.empty(0)
    while out.size < n:
        m = max(2 * (n - out.size), _BATCH_MIN)
        z = np.random.uniform(z_min, z_max, m)
        u = np.random.random(m)
        out = np.concatenate([out, z[u * f_max <= f(z)]])
    return out[:n]


def _orthonormal_basis(e: np.ndarray, u0: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Orthonormal basis of the plane orthogonal to e.
    Parameters:
        e   unit axis
        u0  reference direction, not parallel to e
    Returns:
        (u, v): u = normalized part of u0 orthogonal to e, v = e x u
    Raises ValueError if u0 is parallel to e. No side effects.
    """
    u = u0 - np.dot(u0, e) * e
    nu = np.linalg.norm(u)
    if nu == 0:
        raise ValueError("_orthonormal_basis: u0 parallel to the axis")
    u = u / nu
    return u, np.cross(e, u)


def _normal_noise(q: np.ndarray, normals: np.ndarray, width: float) -> np.ndarray:
    """
    Moves each point along its normal by N(0, width * W).
    Parameters:
        q       points (n x 3 array)
        normals unit normals (n x 3 array)
        width   relative standard deviation
    Returns:
        new array (q itself if width == 0)
    Side effect: consumes np.random unless width == 0.
    """
    if width == 0:
        return q
    return q + normals * np.random.normal(0.0, width * W, (q.shape[0], 1))


def _to_tuples(q: np.ndarray) -> List[Point]:
    """
    Parameters:
        q   n x 3 array
    Returns:
        rows of q as tuples of np.float64
    No side effects.
    """
    return [tuple(row) for row in q]


def reuleaux_revolution_case(size: int, width: float = 0.0) -> List[Point]:
    """
    Reuleaux triangle of width W rotated about its symmetry axis (z):
    spherical cap (centre at apex A, radius W, half-angle 30 deg) + spindle (rho = W/2).
    Bounding box centred: z in [-W/2, W/2].
    Parameters:
        size    number of points
        width   relative standard deviation of the normal noise
    Returns:
        list of 'size' 3D tuples
    Side effect: consumes np.random.
    """
    _check_size(size)
    _check_nonneg(width, "width", reuleaux_rev)
    rho = W / 2.0                                  # theoretical invariant: |BC|/2, B and C on the generating circle
    h_a = W * math.sqrt(3.0) / 2.0                 # theoretical invariant: height of A above plane BC
    dz = (2.0 * h_a - W) / 2.0                     # shift: z_A = W/2, bottom of cap = -W/2
    a_cap = 2.0 * math.pi * W * W * (1.0 - math.cos(math.pi / 6.0))
    a_spi = 2.0 * math.pi * W * (h_a - rho * math.asin(h_a / W))
    # theoretical invariant: a_cap + a_spi = 2 pi (1 - pi/6) W^2 (known area)

    n_cap = int(np.random.binomial(size, a_cap / (a_cap + a_spi))) if size > 0 else 0
    n_spi = size - n_cap

    # cap: cos(alpha) uniform on [cos 30 deg, 1], alpha measured from -z
    ca = np.random.uniform(math.cos(math.pi / 6.0), 1.0, n_cap)
    sa = np.sqrt(1.0 - ca * ca)
    th = np.random.uniform(0.0, 2.0 * math.pi, n_cap)
    n1 = np.stack([sa * np.cos(th), sa * np.sin(th), -ca], axis=1)
    q1 = np.array([0.0, 0.0, h_a - dz]) + W * n1

    # spindle: z' (from plane BC) in [0, h_a]
    zp = _sample_spindle_z(n_spi, rho, 0.0, h_a)
    th = np.random.uniform(0.0, 2.0 * math.pi, n_spi)
    r = np.sqrt(W * W - zp * zp) - rho
    q2 = np.stack([r * np.cos(th), r * np.sin(th), zp - dz], axis=1)
    y2 = np.stack([-rho * np.cos(th), -rho * np.sin(th), np.full(n_spi, -dz)], axis=1)   # antipode
    n2 = (q2 - y2) / W

    q = np.concatenate([_normal_noise(q1, n1, width), _normal_noise(q2, n2, width)])
    q = q[np.random.permutation(size)]             # shuffle: no cap-then-spindle order
    return _to_tuples(q)


_MEISSNER_VERTS = np.array(_SIMPLEX_3D, dtype=float) / (2.0 * math.sqrt(2.0))
# theoretical invariant: regular tetrahedron of edge W = 1, centred at 0

_ROUNDED_EDGES = {
    'vertex': [(0, 1), (0, 2), (0, 3)],    # Meissner I: 3 edges from vertex 0
    'face':   [(1, 2), (2, 3), (1, 3)],    # Meissner II: 3 edges of face (1, 2, 3)
}


def _meissner_spindle(a: int, b: int) -> Dict[str, object]:
    """
    Geometry of the spindle replacing rounded edge (a, b); the opposite edge (c, d) stays sharp.
    Parameters:
        a, b    vertex indices of the rounded edge
    Returns:
        dict with e, m, rho, u, v, phi_lo, phi_hi, c, d
    Raises RuntimeError if the sharp arc angle is inconsistent. No side effects.
    """
    c, d = [k for k in range(4) if k not in (a, b)]
    pa, pb, pc, pd = _MEISSNER_VERTS[a], _MEISSNER_VERTS[b], _MEISSNER_VERTS[c], _MEISSNER_VERTS[d]
    e = (pb - pa) / np.linalg.norm(pb - pa)
    m = (pa + pb) / 2.0
    rho = W * math.sqrt(3.0) / 2.0          # theoretical invariant: radius of the circle at distance W from a and b
    u, v = _orthonormal_basis(e, pc - m)    # azimuth 0 = vertex c
    phi_d = math.atan2(float(np.dot(pd - m, v)), float(np.dot(pd - m, u)))
    # theoretical invariant: |phi_d| = 2 asin(1/sqrt 3) (chord |cd| = W); sharp arc cd = small arc [0, phi_d]
    if abs(abs(phi_d) - 2.0 * math.asin(1.0 / math.sqrt(3.0))) > 1e-12:
        raise RuntimeError(f"_meissner_spindle: inconsistent sharp arc angle ({phi_d})")
    return dict(e=e, m=m, rho=rho, u=u, v=v, phi_lo=min(0.0, phi_d), phi_hi=max(0.0, phi_d), c=c, d=d)


def _in_arc(ang: np.ndarray, lo: float, hi: float) -> np.ndarray:
    """
    Parameters:
        ang     angles (radians, array)
        lo, hi  arc bounds (hi - lo < 2 pi)
    Returns:
        boolean array: ang in [lo, hi] modulo 2 pi
    No side effects.
    """
    return np.mod(ang - lo, 2.0 * math.pi) <= (hi - lo)


def _in_meissner(q: np.ndarray, spindles: List[Dict[str, object]]) -> np.ndarray:
    """
    Membership in the Meissner body: distance <= W to the 4 vertices AND maximum distance
    <= W to each of the 3 sharp arcs. For an arc, if the azimuth opposite q falls in the arc
    the maximum is sqrt(h^2 + (s + rho)^2), otherwise it is reached at an endpoint (vertex,
    already tested).
    Parameters:
        q           points (n x 3 array)
        spindles    output of _meissner_spindle for the 3 rounded edges
    Returns:
        boolean array: point in the body
    No side effects.
    """
    lim2 = (W * _TOL) ** 2
    ok = np.ones(q.shape[0], dtype=bool)
    for p in _MEISSNER_VERTS:
        ok &= np.sum((q - p) ** 2, axis=1) <= lim2
    for f in spindles:
        qm = q - f['m']
        h = qm @ f['e']
        qp = qm - np.outer(h, f['e'])
        s = np.linalg.norm(qp, axis=1)
        psi = np.arctan2(qp @ f['v'], qp @ f['u'])
        opposite = _in_arc(psi + math.pi, f['phi_lo'], f['phi_hi'])
        ok &= ~opposite | (h * h + (s + f['rho']) ** 2 <= lim2)
    return ok


def meissner_case(size: int, variant: str, width: float = 0.0) -> List[Point]:
    """
    Meissner body of width W: Reuleaux tetrahedron with 3 rounded edges
    (variant 'vertex': edges from one vertex; 'face': edges of one face).
    Surface = 4 spherical pieces (radius W, centred at vertices) + 3 spindles (rho = W sqrt(3)/2).
    Sampling: mixture of the 4 whole spheres and the 3 spindles weighted by area; a sphere
    point is kept if it belongs to the body, a spindle point always.
    Parameters:
        size    number of points
        variant 'vertex' or 'face'
        width   relative standard deviation of the normal noise
    Returns:
        list of 'size' 3D tuples
    Raises ValueError on an unknown variant.
    Side effect: consumes np.random.
    """
    _check_size(size)
    _check_nonneg(width, "width", "meissner")
    if variant not in _ROUNDED_EDGES:
        raise ValueError(f"meissner_case: unknown variant {variant!r} (expected {sorted(_ROUNDED_EDGES)})")
    if size == 0:
        return []
    spindles = [_meissner_spindle(a, b) for a, b in _ROUNDED_EDGES[variant]]
    rho = spindles[0]['rho']
    delta = spindles[0]['phi_hi'] - spindles[0]['phi_lo']
    a_sph = 4.0 * math.pi * W * W                                   # whole sphere (proposal)
    a_spi = delta * W * (W - rho * math.pi / 3.0)                   # exact spindle piece
    weights = np.array([a_sph] * 4 + [a_spi] * 3)
    weights /= weights.sum()

    pts = []
    nrm = []
    n_ok = 0
    while n_ok < size:
        m = max(4 * (size - n_ok), _BATCH_MIN)
        k = np.random.choice(7, m, p=weights)
        for j in range(4):                                          # spheres
            nj = int(np.sum(k == j))
            if nj == 0:
                continue
            dirs = np.random.normal(0.0, 1.0, (nj, 3))
            dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
            q = _MEISSNER_VERTS[j] + W * dirs
            ok = _in_meissner(q, spindles)
            pts.append(q[ok])
            nrm.append(dirs[ok])
            n_ok += int(ok.sum())
        for i, f in enumerate(spindles):                            # spindles
            ni = int(np.sum(k == 4 + i))
            if ni == 0:
                continue
            z = _sample_spindle_z(ni, f['rho'], -W / 2.0, W / 2.0)
            phi = np.random.uniform(f['phi_lo'], f['phi_hi'], ni)    # azimuth of the antipode on the sharp arc
            r = np.sqrt(W * W - z * z) - f['rho']
            dir_y = np.outer(np.cos(phi), f['u']) + np.outer(np.sin(phi), f['v'])
            y = f['m'] + f['rho'] * dir_y
            q = f['m'] + np.outer(z, f['e']) - r[:, None] * dir_y   # azimuth phi + pi
            pts.append(q)
            nrm.append((q - y) / W)
            n_ok += ni

    q = np.concatenate(pts)
    n = np.concatenate(nrm)
    sel = np.random.permutation(q.shape[0])[:size]                  # unbiased shuffle + truncation
    return _to_tuples(_normal_noise(q[sel], n[sel], width))


# ================================================================ surfaces of revolution (17/11/2026)
# A profile is a polyline of points (z, r), r >= 0, z non-decreasing, traversed from the bottom
# to the top of the outer surface; it is rotated about the z axis (each segment gives a frustum).
# With closed_bottom, the disk z = z_0, r <= r_0 (first point) closes the object.
def _arc_profile(zc: float, radius: float, r_start: float, n_seg: int) -> List[Tuple[float, float]]:
    """
    Points (z, r) of the meridian of the sphere of centre (0, 0, zc) and radius 'radius', from the
    point of radius r_start below the centre up to the top (r = 0), in n_seg equal angular steps.
    Parameters:
        zc, radius  centre height and radius of the sphere
        r_start     radius of the first point (0 < r_start <= radius)
        n_seg       number of segments (>= 1)
    Returns:
        n_seg + 1 points (z, r), the first at z = zc - sqrt(radius^2 - r_start^2), the last (zc + radius, 0)
    Raises ValueError on inconsistent arguments. No side effects.
    """
    if not (0.0 < r_start <= radius) or n_seg < 1:
        raise ValueError(f"_arc_profile: needs 0 < r_start <= radius and n_seg >= 1, "
                         f"got r_start={r_start}, radius={radius}, n_seg={n_seg}")
    a0 = math.pi - math.asin(r_start / radius)     # polar angle from +z; > pi/2: below the centre
    pts = []
    for i in range(n_seg + 1):
        a = a0 * (1.0 - i / n_seg)
        pts.append((zc + radius * math.cos(a), radius * math.sin(a)))
    pts[-1] = (zc + radius, 0.0)                   # exact top on the axis
    return pts


# Staunton bishop (17/11/2026, proportions read on a photo of a wooden set: approximate).
# Base radius 0.5, height 2.0; top ball of radius 0.06 centred at z = 1.94.
_FOU_PROFILE = tuple([
    (0.00, 0.50), (0.08, 0.50),                    # base disk edge
    (0.10, 0.47), (0.14, 0.44),                    # first ring
    (0.17, 0.40), (0.20, 0.42), (0.24, 0.38),      # groove, second ring
    (0.30, 0.33), (0.55, 0.26), (0.95, 0.20),      # conical body
    (1.00, 0.22), (1.05, 0.30), (1.12, 0.32), (1.16, 0.22),   # small ring, collar
    (1.20, 0.18),                                  # neck
    (1.30, 0.22), (1.45, 0.25), (1.60, 0.23), (1.75, 0.16), (1.85, 0.07),   # mitre (slit omitted)
] + _arc_profile(1.94, 0.06, 0.04, 8))             # neck r = 0.04, then the top ball

REVOLUTION_PROFILES = {fou: (_FOU_PROFILE, True)}   # shape -> (profile, closed_bottom)


def _check_profile(profile: Sequence[Tuple[float, float]], closed_bottom: bool) -> None:
    """
    Parameters:
        profile         points (z, r)
        closed_bottom   a bottom disk is required (first radius > 0)
    Returns: nothing; raises ValueError on fewer than 2 points, non-finite value, r < 0,
    decreasing z, two equal consecutive points, or closed_bottom with a first radius 0.
    No side effects.
    """
    if len(profile) < 2:
        raise ValueError(f"revolution profile: at least 2 points needed, got {len(profile)}")
    for i, (z, r) in enumerate(profile):
        if not (math.isfinite(z) and math.isfinite(r)) or r < 0:
            raise ValueError(f"revolution profile: bad point {i} ({z}, {r})")
        if i > 0:
            z0, r0 = profile[i - 1]
            if z < z0:
                raise ValueError(f"revolution profile: z decreases at point {i} ({z0} -> {z})")
            if (z, r) == (z0, r0):
                raise ValueError(f"revolution profile: points {i - 1} and {i} are equal")
    if closed_bottom and not profile[0][1] > 0:
        raise ValueError("revolution profile: closed_bottom needs a first radius > 0")


def revolution_parts(profile: Sequence[Tuple[float, float]],
                     closed_bottom: bool) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Pieces of the surface: the bottom disk (if closed_bottom) then one frustum per segment.
    theoretical invariant: lateral area of the frustum (r1, r2, slant L) = pi (r1 + r2) L;
    area of the bottom disk = pi r0^2.
    Parameters:
        profile         points (z, r), checked by _check_profile
        closed_bottom   add the bottom disk
    Returns:
        (seg, areas, is_disk): seg = k x 4 array (z1, r1, z2, r2) (the disk: (z0, 0, z0, r0)),
        areas = k areas, is_disk = k booleans
    Raises ValueError on a bad profile. No side effects.
    """
    _check_profile(profile, closed_bottom)
    seg, areas, is_disk = [], [], []
    if closed_bottom:
        z0, r0 = profile[0]
        seg.append((z0, 0.0, z0, r0))
        areas.append(math.pi * r0 * r0)
        is_disk.append(True)
    for (z1, r1), (z2, r2) in zip(profile[:-1], profile[1:]):
        seg.append((z1, r1, z2, r2))
        areas.append(math.pi * (r1 + r2) * math.hypot(z2 - z1, r2 - r1))
        is_disk.append(False)
    return np.array(seg, dtype=float), np.array(areas, dtype=float), np.array(is_disk, dtype=bool)


def revolution_case(size: int, profile: Sequence[Tuple[float, float]], closed_bottom: bool,
                    width: float = 0.0) -> List[Point]:
    """
    Surface of revolution of 'profile' about z, area-uniform, plus normal noise N(0, width * W).
    np.random calls: piece (in proportion to its area), then u ~ U(0, 1), then the azimuth
    ~ U(0, 2 pi), then the noise (width > 0 only). The pieces are drawn independently for each
    point, so the cloud has no order.
    Frustum (z1, r1) -> (z2, r2): position t in [0, 1] of density proportional to r(t)
    (area-uniform), t = u (r1 + r2) / (r1 + sqrt(r1^2 + u (r2^2 - r1^2))) (inverse CDF, stable
    for r1 = r2); outward normal (dz, -dr) / L in the meridian plane (profile traversed upwards).
    Bottom disk: r = r0 sqrt(u), normal -z.
    Parameters:
        size            number of points
        profile         points (z, r) (see _check_profile)
        closed_bottom   include the bottom disk
        width           relative standard deviation of the normal noise
    Returns:
        list of 'size' 3D tuples
    Raises ValueError on a bad size, width or profile.
    Side effect: consumes np.random.
    """
    _check_size(size)
    _check_nonneg(width, "width", fou)
    seg, areas, is_disk = revolution_parts(profile, closed_bottom)
    total = float(areas.sum())
    if not total > 0:
        raise ValueError("revolution_case: surface of zero area")
    k = np.random.choice(len(areas), size, p=areas / total)
    u = np.random.random(size)
    theta = np.random.uniform(0.0, 2.0 * math.pi, size)

    z1, r1, z2, r2 = seg[k, 0], seg[k, 1], seg[k, 2], seg[k, 3]
    den = r1 + np.sqrt(r1 * r1 + u * (r2 * r2 - r1 * r1))
    t = np.where(den > 0, u * (r1 + r2) / np.where(den > 0, den, 1.0), 0.0)
    disk_pt = is_disk[k]
    r = np.where(disk_pt, r2 * np.sqrt(u), r1 + (r2 - r1) * t)
    z = np.where(disk_pt, z1, z1 + (z2 - z1) * t)
    q = np.stack([r * np.cos(theta), r * np.sin(theta), z], axis=1)

    length = np.hypot(z2 - z1, r2 - r1)
    n_r = np.where(disk_pt, 0.0, (z2 - z1) / length)
    n_z = np.where(disk_pt, -1.0, -(r2 - r1) / length)
    normals = np.stack([n_r * np.cos(theta), n_r * np.sin(theta), n_z], axis=1)
    return _to_tuples(_normal_noise(q, normals, width))


# ================================================================ .pts files (gener-points format)
def read_points_pts(path: str, size: int) -> List[Point]:
    """
    Reads a cloud: '#' and empty lines skipped, then "n dim", then n lines of dim values.
    float() restores exactly the doubles written with 17 significant digits.
    Raises ValueError (file and line number) on missing/bad header, n != size, dim != 3,
    wrong line length, non-numeric or non-finite value, missing or extra points.
    Parameters:
        path    file to read
        size    expected number of points
    Returns:
        list of 'size' 3D tuples of np.float64
    Side effect: reads the file.
    """
    points = []
    n_expected = None
    with open(path, "r", encoding="ascii") as f:
        for num, line in enumerate(f, 1):
            fields = line.split()
            if not fields or fields[0].startswith('#'):
                continue
            if n_expected is None:
                if len(fields) != 2:
                    raise ValueError(f"{path}:{num}: header 'n dim' expected, read {line.strip()!r}")
                n_expected, dim = int(fields[0]), int(fields[1])
                if dim != DIM:
                    raise ValueError(f"{path}:{num}: dim={dim} in file, expected {DIM}")
                if n_expected != size:
                    raise ValueError(f"{path}:{num}: n={n_expected} in file, requested size {size}")
                continue
            if len(points) >= n_expected:
                raise ValueError(f"{path}:{num}: more than {n_expected} points")
            if len(fields) != DIM:
                raise ValueError(f"{path}:{num}: {len(fields)} values instead of {DIM}")
            try:
                p = tuple(np.float64(float(c)) for c in fields)
            except ValueError as e:
                raise ValueError(f"{path}:{num}: non-numeric value ({e})") from e
            if not all(math.isfinite(c) for c in p):
                raise ValueError(f"{path}:{num}: non-finite value {line.strip()!r}")
            points.append(p)
    if n_expected is None:
        raise ValueError(f"{path}: header 'n dim' not found")
    if len(points) != n_expected:
        raise ValueError(f"{path}: {len(points)} points read instead of {n_expected}")
    return points


def write_points_pts(path: str, points: List[Point], header: List[str]) -> None:
    """
    Writes a cloud: '# ...' header lines, "n dim", one line per point in %.17g
    (read back exactly by float() and fscanf %lg).
    # empirical, tunable: comment lines < 1024 chars with '#' in column 1 -
    # M&B _ReadPTSModel (read.c) reads with fgets(1024) and only skips lines starting with '#'.
    Raises FileExistsError if path exists (never overwrites), ValueError on empty cloud,
    inconsistent dimension, non-finite value or header line too long.
    All checks are done before the file is created: no partial file on error.
    Parameters:
        path    file to create
        points  the cloud
        header  comment lines (without '#')
    Returns: nothing.
    Side effects: creates the directory of path if needed, creates the file.
    """
    if not points:
        raise ValueError(f"write_points_pts: empty cloud ({path})")
    dim = len(points[0])
    for line in header:
        if len(line) + 3 >= 1024 or "\n" in line:
            raise ValueError(f"write_points_pts: header line too long or multiline: {line[:60]!r}")
    for p in points:
        if len(p) != dim:
            raise ValueError(f"write_points_pts: point of dimension {len(p)} instead of {dim} ({path})")
        if not all(math.isfinite(c) for c in p):
            raise ValueError(f"write_points_pts: non-finite value {p!r} ({path})")
    if os.path.exists(path):
        raise FileExistsError(f"write_points_pts: {path} already exists (no overwrite)")
    folder = os.path.dirname(path)
    if folder:
        os.makedirs(folder, exist_ok=True)
    with open(path, "x", encoding="ascii", newline="\n") as f:   # "x": fails if created meanwhile
        for line in header:
            f.write(f"# {line}\n")
        f.write(f"{len(points)} {dim}\n")
        for p in points:
            f.write(" ".join(f"{c:.17g}" for c in p) + "\n")
