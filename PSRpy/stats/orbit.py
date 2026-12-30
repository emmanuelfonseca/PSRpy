"""Probability grids for orbital parameters."""

import numpy as np


def _axis(values, name):
    values = np.asarray(values, dtype=float)
    if (values.ndim != 1 or values.size < 2 or not np.isfinite(values).all()
            or not np.all(np.diff(values) > 0)):
        raise ValueError(f"{name} must be a finite, strictly increasing 1D array "
                         "with at least two points")
    return values


def _edges(axis):
    half = np.diff(axis) / 2
    return np.r_[axis[0] - half[0], (axis[:-1] + axis[1:]) / 2, axis[-1] + half[-1]]


def _mass_spans(y, c, y_lo, y_hi, c_lo, c_hi, f):
    # M1(y, c) = y * (sqrt(y) * g(c) - 1), with y = M2 and c = cos i.
    def g(c):
        return (1 - c*c)**0.75 / np.sqrt(f)

    scale = g(c)
    root_lo, root_hi = np.sqrt(y_lo) * scale, np.sqrt(y_hi) * scale
    left, right = y_lo * (root_lo - 1), y_hi * (root_hi - 1)
    low, high = np.minimum(left, right), np.maximum(left, right)

    # The only interior extremum is a minimum at y = 4 f / (9 sin^3 i).
    # Evaluate it only where bracketed, so the poles never require division.
    turns = (root_lo < 2/3) & (root_hi > 2/3)
    g_turn = scale[turns]
    low[turns] = -4 / (27 * g_turn * g_turn)  # M1 = -y_turn / 3

    # The mass decreases with |c|, including on cells crossing the equator.
    near = np.maximum(0, np.maximum(c_lo, -c_hi))
    far = np.maximum(np.abs(c_lo), np.abs(c_hi))
    root = np.sqrt(y)
    mass = y * (root * scale - 1)
    c_min = y * (root * g(far) - 1)
    c_max = y * (root * g(near) - 1)

    # Add the two midpoint displacements from the common source node.
    center = (low + high) / 2 + ((c_min + c_max) / 2 - mass)
    r, s = high - low, c_max - c_min
    collapsed = (r == 0) & (s == 0)
    center[collapsed] = mass[collapsed]
    return center, np.maximum(r, s), np.minimum(r, s)


def _trapezoid_cdf(d, w, v):
    """CDF at offset d for two centered uniform displacements, w >= v."""
    # Integrate from the nearer end of the trapezoid. For v = 0 only
    # the linear branch applies. Zero-width point masses are handled below.
    z = np.maximum((w + v) / 2 - np.abs(d), 0)
    tail = (z - v / 2) / w
    ramp = z < v
    tail[ramp] = 0.5 * (z[ramp] / w[ramp]) * (z[ramp] / v[ramp])
    return np.where(d < 0, tail, 1 - tail)


def project_shapiro_masses(m1, m2, cosi, mass_function, weights):
    """Project M2-COSI cell weights onto M2-M1 and M1-COSI grids.

    All axes are strictly increasing bin centers with at least two entries.
    Edges lie halfway between centers, extrapolated at the ends and clipped
    to M2 >= 0 and |cos i| <= 1. Masses and the positive mass function must
    use the same units. Each nonnegative weights[i, k] is the probability
    mass of a source cell, not a density per unit area.

    Approximate each cell by two independent uniform displacements with the
    exact M1 spans along its coordinate lines. Integrate their convolution
    over each target bin and deposit the same fraction in both planes.
    This is an affine approximation to the nonlinear mass relation, with
    no additional Jacobian or interpolation across empty cells.

    Return unnormalized planes of shape (len(m2), len(m1)) and
    (len(m1), len(cosi)), and the fraction outside the M1 edges. For
    zero input weight both planes and the excluded fraction are zero.
    """
    m1 = _axis(m1, "m1")
    m2 = _axis(m2, "m2")
    cosi = _axis(cosi, "cosi")
    if m2[0] < 0:
        raise ValueError("m2 must be nonnegative")
    if cosi[0] < -1 or cosi[-1] > 1:
        raise ValueError("cosi must be in [-1, 1]")
    f = np.asarray(mass_function, dtype=float)
    if f.ndim or not np.isfinite(f) or f <= 0:
        raise ValueError("mass_function must be a finite positive scalar")
    weights = np.asarray(weights, dtype=float)
    if weights.shape != (m2.size, cosi.size):
        raise ValueError("weights must have shape (len(m2), len(cosi))")
    if not np.isfinite(weights).all() or np.any(weights < 0):
        raise ValueError("weights must be finite and nonnegative")

    m2m1 = np.zeros((m2.size, m1.size))
    m1cosi = np.zeros((m1.size, cosi.size))
    i, k = np.nonzero(weights)
    if not i.size:
        return m2m1, m1cosi, 0.0

    edges = _edges(m1)
    ye = np.maximum(_edges(m2), 0)
    ce = np.clip(_edges(cosi), -1, 1)
    center, w, v = _mass_spans(m2[i], cosi[k], ye[i], ye[i + 1], ce[k], ce[k + 1], f)
    lo, hi = center - (w + v) / 2, center + (w + v) / 2
    p = weights[i, k]

    # Collapsed cells follow histogram conventions, including the final edge.
    point = lo == hi
    inside = point & (center >= edges[0]) & (center <= edges[-1])
    j = np.searchsorted(edges, center[inside], side="right") - 1
    j = np.minimum(j, m1.size - 1)
    np.add.at(m2m1, (i[inside], j), p[inside])
    np.add.at(m1cosi, (j, k[inside]), p[inside])

    # Count both clipped tails directly to avoid cancellation for tiny losses.
    overlaps = ~point & (hi > edges[0]) & (lo < edges[-1])
    below = overlaps & (lo < edges[0])
    above = overlaps & (hi > edges[-1])
    prev = np.zeros_like(p)
    prev[below] = _trapezoid_cdf(edges[0] - center[below], w[below], v[below])
    upper = _trapezoid_cdf(center[above] - edges[-1], w[above], v[above])
    excluded = p[~(inside | overlaps)].sum()
    excluded += (p[below] * prev[below]).sum() + (p[above] * upper).sum()

    # Visit only overlapping bins, with no M2 x COSI x M1 temporary.
    first = np.maximum(np.searchsorted(edges, lo, side="right") - 1, 0)
    last = np.minimum(np.searchsorted(edges, hi, side="left") - 1, m1.size - 1)
    active = np.flatnonzero(overlaps)
    j = first[active]
    while active.size:
        cum = _trapezoid_cdf(edges[j + 1] - center[active], w[active], v[active])
        cum[edges[j + 1] >= hi[active]] = 1
        cum = np.maximum(cum, prev[active])
        val = p[active] * (cum - prev[active])
        np.add.at(m2m1, (i[active], j), val)
        np.add.at(m1cosi, (j, k[active]), val)
        prev[active] = cum
        more = j < last[active]
        active = active[more]
        j = j[more] + 1

    return m2m1, m1cosi, min(1.0, float(excluded / p.sum()))
