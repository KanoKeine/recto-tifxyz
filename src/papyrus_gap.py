"""Propose repairs for small enclosed voids in a TIFXYZ papyrus mesh.

The input is immutable. Results are geometry estimates in volume voxels, not
evidence that a particular fiber layer exists. Inspect proposals against CT.
"""
from __future__ import annotations

import numpy as np
from scipy import linalg, ndimage
from scipy.spatial.distance import cdist

SQUARE = np.ones((3, 3), dtype=bool)
MAX_AREA = 128
RINGS = 4
LENGTH = 7.
NUGGET = 1.e-9


def present(points):
    """Valid positions in scan coordinates. A zero coordinate is allowed."""
    return np.isfinite(points).all(axis=2) & (points >= 0).all(axis=2)


def principal_lengths(points, known, hole):
    """Shorten correlation in directions that bend sharply.

    Use only intact 3x3 windows within six cells of the gap. Each entry
    measures how the patch bends in its local normal direction. Clip the
    impact of high curvature, then cap the ratio of the two length scales.
    """
    nearby = ndimage.distance_transform_edt(~hole) <= 6
    i, j = np.where(nearby & ndimage.binary_erosion(known, SQUARE))
    if i.size < 16:
        return np.eye(2)
    q = points[i, j]
    u, d = points[i-1, j], points[i+1, j]
    r, l = points[i, j+1], points[i, j-1]
    n = np.cross(d-u, r-l)
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1.e-12)
    twist = (points[i+1, j+1]+points[i-1, j-1]-points[i-1, j+1]-points[i+1, j-1])/4.
    curvature = np.stack([d+u-2*q, twist, twist, r+l-2*q], axis=1)
    h = np.einsum('nki,ni->nk', curvature, n).reshape(-1, 2, 2)
    energy = h @ h.transpose(0, 2, 1)
    lengths = np.trace(energy, axis1=1, axis2=2)
    cut = 5*np.median(lengths)
    if cut < 1.e-12:
        return np.eye(2)
    weights = np.minimum(1., cut/np.maximum(lengths, 1.e-12))
    g = np.einsum('n,nij->ij', weights, energy)
    eigenvalues, axes = np.linalg.eigh(g)
    ratio = min(2.5, (eigenvalues[1]/max(eigenvalues[0], 1.e-12))**.12)
    return (axes*np.sqrt([1./ratio, ratio])) @ axes.T


def kernel(a, b):
    """Unit variance Matérn covariance with smoothness 5/2."""
    d = cdist(a, b) * (np.sqrt(5.) / LENGTH)
    return (1+d+d*d/3.)*np.exp(-d)


def predict(observed, hole, directional=True):
    """Return coordinates, a model uncertainty per site and the fitted metric.

    hole is a single component. Its previous values are never used. Index
    order in the returned rows is NumPy boolean-mask order. The affine drift
    is not penalized. Variance accounts for the fitted trend, and should be
    interpreted as a relative ranking instead of a confidence guarantee.
    """
    samples = np.asarray(observed, dtype=np.float64)
    if samples.ndim != 3 or samples.shape[-1] != 3:
        raise ValueError("Expected XYZ coordinates in a rows by columns by 3 array")
    if hole.shape != samples.shape[:2] or hole.dtype != bool:
        raise ValueError("Expected a boolean mask of the same size as the grid")
    if not (0 < np.count_nonzero(hole) <= MAX_AREA):
        raise ValueError("Footprint size out of range")
    if ndimage.label(hole, structure=SQUARE)[1] != 1:
        raise ValueError("Process one component at a time")
    known = present(samples) & ~hole
    rc = np.argwhere(hole)
    if rc.min() < 2 or np.any(rc.max(axis=0) >= np.array(hole.shape)-2):
        raise ValueError("Touches outer edge")
    collar = ndimage.binary_dilation(hole, SQUARE, iterations=2) & ~hole
    if not np.all(known[collar]):
        raise ValueError("Needs two intact rings")
    mask = ndimage.binary_dilation(hole, SQUARE, iterations=RINGS) & known
    points = np.argwhere(mask)
    if len(points) > 960:
        raise ValueError("Too many nearby samples")
    rot = principal_lengths(samples, known, hole) if directional else np.eye(2)
    center = rc.mean(axis=0)
    a = (points-center) @ rot
    b = (rc-center) @ rot
    xyz0 = samples[mask].mean(axis=0)
    y = samples[mask] - xyz0
    X = np.column_stack([np.ones(len(a)), a])
    Z = np.column_stack([np.ones(len(b)), b])
    K = kernel(a, a)
    K.flat[::len(a)+1] += NUGGET
    C = kernel(a, b)
    L = linalg.cho_factor(K, lower=True, check_finite=False)
    solved = linalg.cho_solve(L, np.column_stack([X, y, C]), check_finite=False)
    P, Q, U = solved[:, :3], solved[:, 3:6], solved[:, 6:]
    trend = linalg.cho_factor(X.T@P, check_finite=False)
    beta = linalg.cho_solve(trend, X.T@Q, check_finite=False)
    alpha = Q - P@beta
    fitted = xyz0 + Z@beta + C.T@alpha
    resid = Z - C.T@P
    correction = linalg.cho_solve(trend, resid.T, check_finite=False)
    var = 1.-np.sum(C*U, axis=0)+np.sum(resid.T*correction, axis=0)
    scale = max(float(np.sum((y-X@beta)*alpha)/(len(a)-3)), 0.)
    uncertainty = np.sqrt(scale*np.maximum(var, 0.))
    if not (np.isfinite(fitted).all() and np.isfinite(uncertainty).all()):
        raise ValueError("Invalid estimate")
    return fitted, uncertainty, rot


def diagnostics(observed, hole, fitted, uncertainty):
    """Inspect lengths and fold-backs of quads touching a proposed point."""
    x = observed.astype(float, copy=True)
    x[hole] = fitted
    usable = present(x)
    ring = ndimage.binary_dilation(hole, SQUARE, iterations=2)
    segments, steps = [], []
    for axis in (0, 1):
        src, dst = (slice(None, -1), slice(1, None))
        u = (src, slice(None)) if axis == 0 else (slice(None), src)
        v = (dst, slice(None)) if axis == 0 else (slice(None), dst)
        ref = (ring[u]|ring[v]) & usable[u] & usable[v] & ~(hole[u]|hole[v])
        test = hole[u]|hole[v]
        dist = np.linalg.norm(x[v]-x[u], axis=2)
        stride = float(np.median(dist[ref]))
        if not np.isfinite(stride) or stride <= 1.e-8:
            raise ValueError("Invalid neighboring edges")
        segments.append(dist[test]/stride)
        steps.append(stride)
    edges = np.concatenate(segments)
    a,b,c,d = x[:-1,:-1],x[1:,:-1],x[1:,1:],x[:-1,1:]
    corners = (hole[:-1,:-1]|hole[1:,:-1]|hole[1:,1:]|hole[:-1,1:])
    # Both diagonals must have consistently oriented triangle pairs.
    normals = []
    for p,q,r in ((a,b,d),(b,c,a),(c,d,b),(d,a,c)):
        n = np.cross((q-p)[corners], (r-p)[corners])
        normals.append(n/np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1.e-12))
    normals = np.array(normals)
    face = normals.sum(axis=0)
    face /= np.maximum(np.linalg.norm(face, axis=1, keepdims=True), 1.e-12)
    alignment = float(np.min((normals*face[None]).sum(axis=2)))
    neighboring = []
    field = np.cross(b-a, d-a)
    field /= np.maximum(np.linalg.norm(field, axis=2, keepdims=True),1.e-12)
    for axis in (0,1):
        p,q = np.moveaxis(field,axis,0),np.moveaxis(corners,axis,0)
        neighboring.append(np.sum(p[:-1]*p[1:],axis=2)[q[:-1]|q[1:]])
    return dict(step=float(np.mean(steps)), edge_min=float(edges.min()),
                edge_max=float(edges.max()), min_face_dot=alignment,
                min_adjacent_dot=float(np.concatenate(neighboring).min()),
                rms=float(np.mean(uncertainty)), peak=float(np.max(uncertainty)),
                negative=bool((fitted<0).any()))


def review_flags(d):
    """Only unflagged sites are candidates for manual CT review."""
    flags = []
    if not np.all(np.isfinite(list(d.values()))) or d["step"] <= 0:
        return ["invalid_diagnostics"]
    if d["negative"]:
        flags.append("negative_coordinates")
    if d["edge_min"] < 0.5 or d["edge_max"] > 1.5:
        flags.append("irregular_step")
    if d["min_face_dot"] < 0.90 or d["min_adjacent_dot"] < 0.75:
        flags.append("sharp_turn")
    if d["rms"] > .05*d["step"] or d["peak"] > .12*d["step"]:
        flags.append("uncertain")
    return flags
