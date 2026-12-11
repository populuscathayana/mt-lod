# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""MT-LOD v2: canonical geometry, connected domains, non-veto diagnostics.

Local scores, calibration quantiles, core tests and growth labels are v1.
The frozen legacy module is deliberately included for reproducible comparisons.
"""
from dataclasses import dataclass
import numpy as np

from ._legacy import SlabOrder as LegacySlabOrder, NAMES, templates

ALGORITHM_VERSION = 'mt-lod-2.0.0'
CALIBRATION_VERSION = 'canonical-java-shuffle-v1'
RULES = dict(core_quantile=.99, growth_quantile=.95, core_gap_shell3=1.,
             core_gap_shell2=.5, growth_gap_shell3=.3, eta_shell3=.2,
             minimum_core_component=3, score_epsilon=1e-9,
             coordinate_tolerance=1e-7, cell_tolerance_A=1e-7,
             domain_mode='connected-assigned-same-variant',
             growth_mode='legacy-synchronous-no-merge', layer_reference_veto=False)
FAMILIES = ('L10', 'L12', 'L11')


@dataclass(frozen=True)
class Calibration:
    values: tuple
    geometry: tuple
    n_pt: int
    permutations: int
    layer_counts: tuple | None = None

    def __getitem__(self, index):
        return self.values[index]

    def __len__(self):
        return len(self.values)


def canonical_geometry(q, cell, layer, a=3.9):
    """Wrap only the two periodic directions using integer lattice translations."""
    q = np.asarray(q, dtype=float)
    cell = np.asarray(cell, dtype=float)
    layer = np.asarray(layer)
    if q.ndim != 2 or q.shape[1] != 3 or len(q) == 0 or not np.isfinite(q).all():
        raise ValueError('q must be a finite nonempty (N,3) FCC integer-coordinate array')
    if not np.allclose(q, np.rint(q), atol=RULES['coordinate_tolerance'], rtol=0):
        raise ValueError('q contains non-integer lattice coordinates; no truncation is allowed')
    q = np.rint(q).astype(np.int64)
    if np.any(q.sum(axis=1) % 2):
        raise ValueError('q does not satisfy FCC parity')
    if cell.shape != (3, 3) or not np.isfinite(cell).all() or not np.isfinite(a) or a <= 0:
        raise ValueError('cell must be finite (3,3) and a must be positive')
    try:
        inv = np.linalg.inv(cell)
    except np.linalg.LinAlgError as exc:
        raise ValueError('cell is singular') from exc
    if layer.shape != (len(q),) or not np.isfinite(layer).all():
        raise ValueError('layer must contain one finite label per site')
    translations = np.rint(cell[:2] * 2 / a).astype(np.int64)
    if not np.allclose(translations * a / 2, cell[:2], atol=RULES['cell_tolerance_A'], rtol=0):
        raise ValueError('in-plane cell vectors are not integer FCC translations')
    original_templates = templates(q)
    for shift in translations:
        if shift.sum() % 2 or not np.array_equal(templates(q + shift), original_templates):
            raise ValueError('in-plane cell is not commensurate with all 22 templates')
    frac = (q * a / 2) @ inv
    wraps = np.floor(frac[:, :2] + 1e-8).astype(np.int64)
    canonical = q - wraps @ translations
    if len(np.unique(canonical, axis=0)) != len(q):
        raise ValueError('duplicate sites after in-plane periodic wrapping')
    levels, layer_index = np.unique(layer, return_inverse=True)
    return canonical, cell.copy(), layer_index, levels


def connected_domains(labels, neighbors):
    """Maximal NN-connected components of assigned sites with one exact variant."""
    labels = np.asarray(labels)
    domains = np.full(len(labels), -1, dtype=int)
    count = 0
    for start in range(len(labels)):
        if labels[start] < 0 or domains[start] >= 0:
            continue
        domains[start] = count
        stack = [start]
        while stack:
            i = stack.pop()
            for j in neighbors[i]:
                if domains[j] < 0 and labels[j] == labels[start]:
                    domains[j] = count
                    stack.append(j)
        count += 1
    return domains


def canonical_pt(facet, pct, seed=2026101201, *, n_sites=720, n_pt=None):
    """Preserve the compact v1 Java-shuffle sequence; also allow other site counts."""
    count = int(n_sites * pct // 100) if n_pt is None else int(n_pt)
    if not 0 <= count <= n_sites or n_sites <= 0:
        raise ValueError('invalid canonical composition')
    state = (seed + int(facet) * 10000000 + int(pct) * 100) ^ 0x5DEECE66D
    state &= (1 << 48) - 1

    def next_int(bound):
        nonlocal state
        while True:
            state = (state * 0x5DEECE66D + 11) & ((1 << 48) - 1)
            bits = state >> (48 - 31)
            if bound & (bound - 1) == 0:
                return (bound * bits) >> 31
            value = bits % bound
            if bits - value + bound - 1 < (1 << 31):
                return value

    pt = np.r_[np.ones(count), np.zeros(n_sites - count)]
    for size in range(n_sites, 1, -1):
        j = next_int(size)
        pt[size - 1], pt[j] = pt[j], pt[size - 1]
    return pt


class SlabOrderV2(LegacySlabOrder):
    def __init__(self, q, cell, layer, a=3.9):
        q, cell, layer, levels = canonical_geometry(q, cell, layer, a)
        super().__init__(q, cell, layer, a)
        self.a = float(a)
        self.layer_levels = levels
        self.geometry_key = (self.a, tuple(q.ravel()), tuple(cell.ravel()), tuple(layer))

    def geometry_metadata(self):
        # Full small geometry records avoid hash-only cache comparisons.
        return dict(a_A=self.a, q=self.q.tolist(), cell_A=self.cell.tolist(),
                    layer=self.layer.tolist(), layer_levels=self.layer_levels.tolist(),
                    periodic=[True, True, False], template_names=NAMES)

    def _pt(self, pt):
        pt = np.asarray(pt, dtype=float)
        if pt.shape != (self.n,) or not np.isfinite(pt).all() or not np.isin(pt, [0., 1.]).all():
            raise ValueError('pt must encode each actual site as 1 (reference metal M) or 0 (other species)')
        return pt

    def scores(self, pt, scale):
        if scale not in (0, 1):
            raise ValueError('scale index must be 0 (two shells) or 1 (three shells)')
        return super().scores(self._pt(pt), scale)

    def null_thresholds(self, pt, rng, permutations=64, layer_preserving=False):
        pt = self._pt(pt)
        if not isinstance(permutations, (int, np.integer)) or permutations < 2:
            raise ValueError('at least two integer permutations are required')
        values = super().null_thresholds(pt, rng, permutations, layer_preserving)
        counts = tuple(int(pt[s].sum()) for s in self.layer_sites) if layer_preserving else None
        return Calibration(tuple(values), self.geometry_key, int(pt.sum()), permutations, counts)

    def _check_calibration(self, pt, thresholds):
        if not isinstance(thresholds, Calibration):
            raise TypeError('use this geometry\'s null_thresholds(), not unbound v1 threshold arrays')
        if thresholds.geometry != self.geometry_key or thresholds.n_pt != int(pt.sum()):
            raise ValueError('calibration geometry or total composition mismatch')
        if thresholds.layer_counts is not None:
            counts = tuple(int(pt[s].sum()) for s in self.layer_sites)
            if counts != thresholds.layer_counts:
                raise ValueError('layer-preserving calibration composition mismatch')

    def classify(self, pt, thresholds):
        pt = self._pt(pt)
        self._check_calibration(pt, thresholds)
        metrics, local = super().classify(pt, thresholds)
        for key in ('domain_count', 'largest_domain_fraction', 'mean_domain_sites'):
            metrics['legacy_seed_' + key] = metrics[key]
        local['domain_seed'] = local['domain'].copy()
        local['domain'] = connected_domains(local['label'], self.neighbors)
        domains = local['domain']
        sizes = np.bincount(domains[domains >= 0]) if (domains >= 0).any() else np.array([], int)
        metrics.update(domain_count=len(sizes),
                       largest_domain_fraction=float(sizes.max() / self.n) if len(sizes) else 0.,
                       mean_domain_sites=float(sizes.mean()) if len(sizes) else np.nan,
                       strong_signal_fraction=float(np.mean(local['gain'] > thresholds[1][1] + 1e-9)))
        return metrics, local

    def global_order(self, pt):
        pt = self._pt(pt)
        out = super().global_order(pt)
        out['global_LRO_all_max'] = (max(out['global_' + p] for p in FAMILIES)
                                     if 0 < pt.mean() < 1 else np.nan)
        sub = (self.q[:, 0] % 2) * 2 + self.q[:, 1] % 2
        for h in range(4):
            selected = sub == h
            out[f'fcc_sublattice_{h}_Pt_fraction'] = float(pt[selected].mean()) if selected.any() else np.nan
            out[f'fcc_sublattice_{h}_sites'] = int(selected.sum())
        return out

    def sro(self, species):
        z = np.asarray(species)
        if z.shape != (self.n,) or not np.isin(z, [0, 1, 2, 3]).all():
            raise ValueError('SRO codes must be 0=M, 1=X1, 2=X2, 3=X3; do not coerce unsupported codes')
        return super().sro(z.astype(int))

    def layer_reference(self, pt, thresholds, rng, permutations=16):
        """Run full classification on layer-shuffled states; never modify labels.

        The shuffle sequence also reconstructs the existing layer-excess score
        diagnostic, so adding phase-reference diagnostics uses no new null model.
        """
        pt = self._pt(pt)
        self._check_calibration(pt, thresholds)
        if permutations < 2 or not isinstance(permutations, (int, np.integer)):
            raise ValueError('at least two layer permutations are required')
        observed, observed_local = self.classify(pt, thresholds)
        keys = [p + '_fraction' for p in FAMILIES] + [
            'ordered_fraction', 'interface_fraction', 'disordered_fraction',
            'domain_count', 'largest_domain_fraction']
        records, gains = [], []
        for r in range(permutations):
            shuffled = pt.copy()
            for sites in self.layer_sites:
                shuffled[sites] = rng.permutation(shuffled[sites])
            result, local = self.classify(shuffled, thresholds)
            records.append(dict(permutation=r, **{k: result[k] for k in keys}))
            gains.append(local['gain'])
        high = np.zeros(self.n)
        gains = np.asarray(gains)
        for sites in self.layer_sites:
            high[sites] = np.quantile(gains[:, sites], .99)
        summary = dict(layer_excess_site_fraction=float(np.mean(observed_local['gain'] > high + 1e-9)))
        for key in keys:
            values = np.asarray([r[key] for r in records], float)
            prefix = 'layer_ref_' + key
            summary.update({prefix + '_mean': float(values.mean()),
                            prefix + '_std': float(values.std(ddof=1)),
                            prefix + '_p95': float(np.quantile(values, .95)),
                            prefix + '_p99': float(np.quantile(values, .99)),
                            prefix + '_observed_minus_mean': float(observed[key] - values.mean()),
                            prefix + '_ge_fraction': float(np.mean(values >= observed[key] - 1e-12))})
        return summary, records

    def layer_profiles(self, pt, local):
        """Whole-layer and within-domain layer profiles, without phase vetoes."""
        pt = self._pt(pt)
        normal = np.cross(self.cell[0], self.cell[1])
        normal /= np.linalg.norm(normal)
        heights = (self.q * self.a / 2) @ normal
        families = np.array([name.split('_')[0] for name in NAMES])
        labels, domains = local['label'], local['domain']
        layers, domain_layers = [], []
        for ell, sites in enumerate(self.layer_sites):
            row = dict(layer=ell, height_A=float(heights[sites].mean()), sites=len(sites),
                       Pt_count=int(pt[sites].sum()), Pt_fraction=float(pt[sites].mean()))
            for phase in FAMILIES:
                row[phase + '_fraction'] = float(np.mean((labels[sites] >= 0) &
                    (families[np.maximum(labels[sites], 0)] == phase)))
            layers.append(row)
            for d in np.unique(domains[sites]):
                if d < 0:
                    continue
                selected = sites[domains[sites] == d]
                variant = int(labels[selected[0]])
                domain_layers.append(dict(domain=int(d), variant=variant, template=NAMES[variant],
                    family=families[variant], layer=ell, height_A=row['height_A'], sites=len(selected),
                    Pt_count=int(pt[selected].sum()), Pt_fraction=float(pt[selected].mean())))
        return layers, domain_layers


# Drop-in class name for callers that prefer the legacy spelling.
SlabOrder = SlabOrderV2
