# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""FCC likelihood classification on a fixed absolute lattice origin.

Reference metal M versus the grouped X species identifies ordering families, not order between individual X species.
Null scores maximize over the active variants before calibration. Two nulls are
reported: global composition and layer composition preserving permutations.
No graph edge crosses the vacuum. Missing neighbors never count as X.
"""
import itertools
import numpy as np

NAMES = ([f'L10_{a}_{p}' for a in range(3) for p in range(2)]
         + [f'L12_{a}_{p}' for a in range(4) for p in range(2)]
         + [f'L11_{a}_{p}' for a in range(4) for p in range(2)])
L13_VARIANTS = tuple(itertools.product(range(3), (1, -1), (0, 1), (0, 2)))
NAMES_70 = NAMES + [f'L13_{t}_{polarity}' for t in range(24) for polarity in (0, 1)]


def template_names(template_set):
    if template_set == 'legacy22':
        return NAMES
    if template_set == 'extended70':
        return NAMES_70
    raise ValueError('template_set must be legacy22 or extended70')


def templates(q, template_set='legacy22'):
    template_names(template_set)
    q = np.asarray(q, int)
    assert np.all(q.sum(1) % 2 == 0)
    sub = (q[:, 0] % 2)*2 + q[:, 1] % 2
    values = []
    for a in range(3):
        v = q[:, a] % 2 == 0
        values.extend([v, ~v])
    for a in range(4):
        v = sub == a
        values.extend([v, ~v])
    for sy, sz in itertools.product([1, -1], repeat=2):
        v = ((q[:, 0]+sy*q[:, 1]+sz*q[:, 2])//2) % 2 == 0
        values.extend([v, ~v])
    if template_set == 'extended70':
        for k, sign, parity, phase in L13_VARIANTS:
            i, j = [axis for axis in range(3) if axis != k]
            v = ((q[:, k] % 2 == parity) &
                 ((q[:, i] + sign*q[:, j] + q[:, k]) % 4 == phase))
            values.extend([v, ~v])
    return np.array(values, dtype=float)


def bernoulli_loglike(k, n):
    p = np.divide(k, n, out=np.zeros_like(k, dtype=float), where=n > 0)
    return k*np.log(np.maximum(p, 1e-300))+(n-k)*np.log(np.maximum(1-p, 1e-300))


class SlabOrder:
    template_set = 'legacy22'
    names = NAMES
    families = ('L10', 'L12', 'L11')

    def __init__(self, q, cell, layer, a=3.9, *, template_set='legacy22', boundary='slab'):
        self.q, self.cell, self.layer = np.asarray(q, int), np.asarray(cell, float), np.asarray(layer, int)
        self.n = len(q)
        self.template_set, self.boundary = template_set, boundary
        self.names = template_names(template_set)
        if template_set == 'extended70':
            self.families = self.families + ('L13',)
        self.template = templates(self.q, template_set)
        dims = 3 if boundary == 'bulk' else 2
        for vector in self.cell[:dims]:
            shift = np.rint(vector*2/a).astype(int)
            assert np.allclose(shift*a/2, vector)
            assert np.array_equal(templates(self.q+shift, template_set), self.template), 'Incommensurate periodic ordering templates'
        inv = np.linalg.inv(cell)
        lookup = {tuple(p): i for i, p in enumerate(self.q)}
        self.neighbors = []
        windows = [[], []]
        shifts = [np.array(s) for s in itertools.product(range(-2, 3), repeat=3)
                  if sum(s) % 2 == 0 and sum(v*v for v in s) <= 6]
        for i, p in enumerate(self.q):
            sets = [set(), set()]; adjacent = set()
            for shift in shifts:
                d = ((p+shift)*a/2) @ inv
                d[:dims] -= np.floor(d[:dims]+1e-8)
                key = tuple(np.rint(d @ cell*2/a).astype(int))
                j = lookup.get(key)
                if j is None:
                    continue
                if j in sets[1] and (template_set == 'extended70' or boundary == 'bulk'):
                    raise ValueError('periodic images alias in a three-shell window; use a larger cell')
                dist = shift @ shift
                sets[1].add(j)
                if dist <= 4:
                    sets[0].add(j)
                if dist == 2:
                    adjacent.add(j)
            self.neighbors.append(sorted(adjacent))
            for scale in range(2):
                windows[scale].append(sorted(sets[scale]))
        self.windows = []
        for win in windows:
            width = max(map(len, win))
            index = np.zeros((self.n, width), int)
            mask = np.zeros((self.n, width), bool)
            for i, js in enumerate(win):
                index[i, :len(js)] = js; mask[i, :len(js)] = True
            t = self.template[:, index]*mask
            self.windows.append((index, mask, t, t.sum(2), mask.sum(1)))
        self.edges = np.array([(i, j) for i, ns in enumerate(self.neighbors) for j in ns], int).reshape(-1, 2)
        assert len({tuple(e) for e in self.edges}) == len(self.edges)
        assert all(i in self.neighbors[j] for i, j in self.edges)
        self.layer_sites = [np.where(self.layer == l)[0] for l in np.unique(layer)]
        self.calibration_pools = ([np.arange(self.n)] if boundary == 'bulk' else self.layer_sites)

    def scores(self, pt, scale):
        index, mask, t, n1, n = self.windows[scale]
        local = np.asarray(pt)[index]*mask
        k = local.sum(1)
        k1 = np.einsum('tnw,nw->tn', t, local)
        n0 = n-n1; k0 = k-k1
        p1 = np.divide(k1, n1, out=np.zeros_like(k1), where=n1 > 0)
        p0 = np.divide(k0, n0, out=np.zeros_like(k0), where=n0 > 0)
        eta = p1-p0
        gain = bernoulli_loglike(k1, n1)+bernoulli_loglike(k0, n0)-bernoulli_loglike(k, n)
        gain[(n1 == 0) | (n0 == 0) | (eta <= 0)] = 0
        return np.maximum(gain, 0), eta

    def null_thresholds(self, pt, rng, permutations=32, layer_preserving=False):
        pools = [[], []]
        for _ in range(permutations):
            x = np.asarray(pt).copy()
            if layer_preserving:
                for sites in self.layer_sites:
                    x[sites] = rng.permutation(x[sites])
            else:
                x = rng.permutation(x)
            for scale in range(2):
                pools[scale].append(self.scores(x, scale)[0].max(0))
        result = []
        for scale in range(2):
            values = np.array(pools[scale]); hi = np.zeros(self.n); low = np.zeros(self.n)
            for sites in self.calibration_pools:
                # Pool by layer in slabs; a periodic bulk has no free surfaces.
                hi[sites] = np.quantile(values[:, sites], .99)
                low[sites] = np.quantile(values[:, sites], .95)
            result.append((hi, low))
        return result

    def classify(self, pt, thresholds):
        results = []
        for scale in range(2):
            score, eta = self.scores(pt, scale)
            best = score.argmax(0); cols = np.arange(self.n)
            value = score[best, cols]
            gap = value-np.partition(score, -2, axis=0)[-2]
            results.append((best, value, gap, eta[best, cols]))
        b, v, gap, eta = results[1]; b0, v0, gap0, eta0 = results[0]
        core = ((v > thresholds[1][0]+1e-9) & (v0 > thresholds[0][0]+1e-9)
                & (gap >= 1.) & (gap0 >= .5) & (eta >= .2) & (b == b0))
        candidate = (v > thresholds[1][1]+1e-9) & (gap >= .3) & (eta >= .2)
        if self.template_set == 'extended70':
            candidate &= (b == b0) & (gap0 > 1e-9)
        labels = np.full(self.n, -1, int); domains = np.full(self.n, -1, int)
        domain = 0
        # Seed by same absolute variant and nearest-neighbor connectivity.
        for i in range(self.n):
            if not core[i] or domains[i] >= 0:
                continue
            stack = [i]; component = []; domains[i] = -2
            while stack:
                j = stack.pop(); component.append(j)
                for k in self.neighbors[j]:
                    if core[k] and b[k] == b[i] and domains[k] == -1:
                        domains[k] = -2; stack.append(k)
            if len(component) >= 3:
                domains[component] = domain; labels[component] = b[i]; domain += 1
        # Simultaneous growth; conflicts between distinct domains remain boundaries.
        while True:
            growth = []
            for i in np.where((domains < 0) & candidate)[0]:
                ids = {domains[j] for j in self.neighbors[i] if domains[j] >= 0 and labels[j] == b[i]}
                if len(ids) == 1:
                    growth.append((i, next(iter(ids))))
            if not growth:
                break
            for i, d in growth:
                domains[i] = d; labels[i] = b[i]
        family = np.array([name.split('_')[0] for name in self.names])
        strict = np.where(core, b, -1)
        out = {}
        for phase in self.families:
            hit = (labels >= 0) & (family[np.maximum(labels, 0)] == phase)
            out[phase+'_fraction'] = hit.mean()
            out[phase+'_eta'] = eta[hit].mean() if hit.any() else np.nan
            strict_hit = core & (family[b] == phase)
            out['strict_'+phase+'_fraction'] = strict_hit.mean()
            out[phase+'_sites'] = int(hit.sum())
            out['strict_'+phase+'_sites'] = int(strict_hit.sum())
        out['strict_ordered_fraction'] = core.mean()
        out['strict_ordered_sites'] = int(core.sum())
        if self.template_set == 'extended70':
            for prefix, selected in (('', labels), ('strict_', strict)):
                union = (selected >= 0) & np.isin(family[np.maximum(selected, 0)], ['L12', 'L13'])
                out[prefix+'L12_L13_fraction'] = union.mean()
                out[prefix+'L12_L13_sites'] = int(union.sum())
        out['ordered_fraction'] = (labels >= 0).mean()
        out['ordered_sites'] = int(np.count_nonzero(labels >= 0))
        out['interface_fraction'] = ((labels < 0) & (v > thresholds[1][1]+1e-9)).mean()
        out['disordered_fraction'] = 1-out['ordered_fraction']-out['interface_fraction']
        sizes = np.bincount(domains[domains >= 0]) if (domains >= 0).any() else np.array([], int)
        out['domain_count'] = len(sizes)
        out['largest_domain_fraction'] = sizes.max()/self.n if len(sizes) else 0.
        out['mean_domain_sites'] = sizes.mean() if len(sizes) else np.nan
        out['mean_local_eta_assigned'] = eta[labels >= 0].mean() if (labels >= 0).any() else np.nan
        return out, dict(label=labels, strict_label=strict, domain=domains, eta=eta, gain=v, gap=gap)

    def global_order(self, pt):
        c = np.mean(pt); f = self.template.mean(1)
        if c in (0, 1):
            return {k: np.nan for k in ['global_'+p for p in self.families] + ['global_LRO_max']}
        with np.errstate(divide='ignore', invalid='ignore'):
            p1 = self.template @ pt / (self.n*f)
            p0 = (np.sum(pt)-self.template @ pt)/(self.n*(1-f))
            maximum = np.minimum(1, c/f)-np.maximum(0, (c-f)/(1-f))
            eta = np.clip((p1-p0)/maximum, 0, 1)
        out = dict(global_L10=eta[:6].max(), global_L12=eta[6:14].max(),
                   global_L11=eta[14:22].max(), global_LRO_max=eta[:14].max())
        if self.template_set == 'extended70':
            out['global_L13'] = eta[22:].max()
        return out

    def sro(self, species):
        a, b = self.edges.T; layers = self.layer
        counts = np.array([np.bincount(species[s], minlength=4) for s in self.layer_sites])
        n = counts.sum(1); out = {}
        for A in range(4):
            for B in range(4):
                observed = np.sum((species[a] == A) & (species[b] == B))
                la, lb = layers[a], layers[b]; same = la == lb
                expected = np.sum(counts[la, A]/n[la]*(counts[lb, B]-(same & (A == B)))/(n[lb]-same))
                out['SRO_'+['Pt','Fe','Ni','Cu'][A]+'_'+['Pt','Fe','Ni','Cu'][B]] = 1-observed/expected if expected > 0 else np.nan
        x = species != 0
        la, lb = layers[a], layers[b]; same = la == lb
        cp = counts[:, 0]; cx = n-cp
        expected = np.sum(cp[la]/n[la]*cx[lb]/(n[lb]-same))
        out['SRO_Pt_X'] = 1-np.sum((~x[a]) & x[b])/expected if expected > 0 else np.nan
        out['surface_Pt_fraction'] = np.mean(species[self.layer_sites[-1]] == 0)
        return out
