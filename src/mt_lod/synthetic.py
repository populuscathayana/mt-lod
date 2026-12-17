# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""Generate synthetic FCC slabs; no research snapshots or external files needed."""
from dataclasses import dataclass
import itertools
import numpy as np
from ._legacy import template_names, templates


@dataclass(frozen=True)
class Slab:
    q: np.ndarray
    cell: np.ndarray
    layer: np.ndarray
    a: float = 3.9


def fcc_slab(facet="100", *, layers=8, lateral_repeats=4, vacuum=12, a=3.9):
    """Return a slab compatible with every absolute ordering-template variant.

    The row vectors cell[0:2] are periodic; cell[2] points into the nonperiodic
    vacuum. q is expressed in a/2 units of a conventional FCC crystal frame.
    lattice spacing and dimensions are synthetic example parameters, not a fit.
    """
    facet = str(facet)
    if facet not in ("100", "110", "111"):
        raise ValueError("facet must be 100, 110, or 111")
    if not isinstance(layers, (int, np.integer)) or layers < 4:
        raise ValueError("layers must be an integer >= 4")
    if not isinstance(lateral_repeats, (int, np.integer)) or lateral_repeats < 4 or lateral_repeats % 2:
        raise ValueError("lateral_repeats must be an even integer >= 4")
    if not isinstance(vacuum, (int, np.integer)) or vacuum < 4 or not np.isfinite(a) or a <= 0:
        raise ValueError("vacuum must be an integer >= 4 and a must be positive")
    width, height = 2 * lateral_repeats, layers + vacuum
    if facet == "100":
        rows = [[0, width, 0], [0, 0, width], [height, 0, 0]]
        normal, stride = np.array([1, 0, 0]), 1
    elif facet == "110":
        rows = [[width, -width, 0], [0, 0, width], [height, height, 0]]
        normal, stride = np.array([1, 1, 0]), 1
    else:
        rows = [[width, -width, 0], [0, width, -width], [height, height, height]]
        normal, stride = np.array([1, 1, 1]), 2
    lattice_cell = np.array(rows, dtype=int)
    vertices = np.array(list(itertools.product((0, 1), repeat=3))) @ lattice_cell
    axes = [np.arange(vertices[:, j].min(), vertices[:, j].max() + 1) for j in range(3)]
    q = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    frac = q @ np.linalg.inv(lattice_cell)
    depth = q @ normal
    mask = ((q.sum(axis=1) % 2 == 0) & (depth >= 0) & (depth < layers * stride)
            & (depth % stride == 0) & (frac[:, :2] >= -1e-9).all(axis=1)
            & (frac[:, :2] < 1 - 1e-9).all(axis=1))
    q, layer = q[mask], depth[mask] // stride
    order = np.lexsort((q[:, 2], q[:, 1], q[:, 0], layer))
    return Slab(q[order], lattice_cell * a / 2, layer[order], float(a))


def fcc_bulk(repeats=(4, 4, 4), *, a=3.9):
    """Conventional FCC cells, in a common cubic frame. Use boundary='bulk'."""
    if (len(repeats) != 3 or any(not isinstance(n, (int, np.integer)) or n < 4 or n % 2
                                 for n in repeats) or not np.isfinite(a) or a <= 0):
        raise ValueError("use three even repeat counts >= 4 and a positive lattice constant")
    dims = 2 * np.asarray(repeats)
    q = np.indices(dims).reshape(3, -1).T
    q = q[q.sum(axis=1) % 2 == 0]
    return Slab(q, np.diag(dims) * a / 2, q[:, 2].copy(), float(a))


def occupation(slab, pattern="random", *, seed=42, pt_fraction=0.5, variant=None,
               template_set="legacy22"):
    """Binary M occupation; for explicit IDs 22..69 select extended70."""
    names = template_names(template_set)
    n = len(slab.q)
    if variant is not None:
        if not isinstance(variant, (int, np.integer)) or not 0 <= variant < len(names):
            raise ValueError(f"variant must be an integer in [0,{len(names)-1}]")
        return templates(slab.q, template_set)[variant].copy()
    if pattern == "l13":
        return templates(slab.q, "extended70")[23].copy()
    if pattern in ("l10", "l12", "l11"):
        return templates(slab.q)[{"l10": 0, "l12": 7, "l11": 14}[pattern]].copy()
    if pattern == "pure":
        return np.ones(n)
    if pattern == "skin":
        return (slab.layer == slab.layer.max()).astype(float)
    if pattern == "random":
        if not np.isfinite(pt_fraction) or not 0 <= pt_fraction <= 1:
            raise ValueError("pt_fraction must lie in [0,1]")
        count = int(np.floor(n * pt_fraction + 0.5))
        return np.random.default_rng(seed).permutation(np.r_[np.ones(count), np.zeros(n-count)])
    if pattern in ("antiphase", "mixed"):
        values = templates(slab.q)
        pt = values[0].copy()
        region = ((slab.q * slab.a / 2) @ np.linalg.inv(slab.cell))[:, 0] >= 0.5
        pt[region] = (1 - values[0][region]) if pattern == "antiphase" else values[7][region]
        return pt
    raise ValueError("unknown synthetic pattern")
