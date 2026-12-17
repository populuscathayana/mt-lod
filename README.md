# MT-LOD

[中文说明](README.zh-CN.md) | [Method](docs/method.md) | [API and input format](docs/api.md)

**Multi-Template Local Order Decomposition** measures order on fixed FCC slabs and periodic bulk lattices. It contrasts a user-selected reference metal M with all other species grouped as X. The default `legacy22` compares 22 directed L1_0, L1_1 and L1_2 variants. `extended70` adds 24 L1_3 masks and their complements; all 70 compete before random recalibration.

This is a **development preview**. Package version: `0.3.0.dev0`; legacy algorithm: `mt-lod-2.0.0`; extended algorithm: `mt-lod-2.1.0`. Repository: [populuscathayana/mt-lod](https://github.com/populuscathayana/mt-lod). Licensed under **AGPL-3.0-only**; see [LICENSE](LICENSE) and [NOTICE](NOTICE).

## License and citation

Copyright (C) 2026 **populuscathayana**. Preserve applicable author/copyright and license notices as required by AGPL-3.0. Distribution of covered modified software and remote interaction with modified versions carry the corresponding source-code obligations described in the license. Merely using the software does not require publishing unrelated research data or papers.

If MT-LOD contributes to your research, please cite the software via [CITATION.cff](CITATION.cff). This is an academic citation request, **not an extra license condition**. The current citation uses the author's GitHub name; no unprovided paper or DOI is claimed.

> populuscathayana (2026). MT-LOD: Multi-Template Local Order Decomposition (version 0.3.0.dev0) [Computer software]. https://github.com/populuscathayana/mt-lod

## What is included

- A NumPy-only Python library; no Java, CE model, GPU, or external project is required.
- Canonical in-plane coordinates and geometry-bound calibration objects.
- Local assignments, connected-domain statistics, global template contrasts, layer-reference diagnostics and layer profiles.
- Synthetic examples generated from integer lattice coordinates and a de-identified illustration gallery. No source trajectories, trained models, or private paths are included.
- Tests for legacy22, all 70 variants on three facets and in bulk, periodic translations, mixed/antiphase patterns, missing sites and I/O.

## Install and run

Requires Python 3.10+ and NumPy 1.24+. Use your chosen Python environment. From this repository directory, PowerShell:

```powershell
$python = (Get-Command python).Source
$runArgs = @('-m', 'pip', 'install', '.')
& $python @runArgs
$runArgs = @('-m', 'mt_lod', 'demo', '--facet', '111', '--pattern', 'l11', '--output', 'outputs/demo111')
& $python @runArgs
$runArgs = @('-m', 'unittest', 'discover', '-s', 'tests', '-v')
& $python @runArgs
```

In a POSIX shell the equivalent commands are `python -m pip install .`, `python -m mt_lod demo --facet 111 --pattern l11 --output outputs/demo111`, and `python -m unittest discover -s tests -v`.

The demo writes `input.npz`, `labels.npz`, `thresholds.npz`, and `summary.json`. It refuses to overwrite a nonempty output directory: choose a new output name when repeating a run. Default calibration uses 64 global permutations and 16 layer-preserving permutations.

To analyze the generated input separately:

```powershell
$runArgs = @('-m', 'mt_lod', 'analyze', 'outputs/demo111/input.npz', '--output', 'outputs/reanalyzed')
& $python @runArgs
```

After installation these commands work outside the repository. The `mt-lod` console command is also provided. The examples do not alter the Python environment or download data.

## Compare template sets

Run `python examples/compare_l13.py` after installation for a synthetic mixed L1_2/L1_3 bulk example. Alternatively:

```text
python -m mt_lod demo --pattern l13 --boundary bulk --template-set compare --output outputs/pair
python -m mt_lod analyze snapshot.npz --boundary slab --template-set extended70 --output outputs/slab70
```

The first command writes separate `legacy22/` and `extended70/` inputs, thresholds, labels and summaries. Read `strict_L12_fraction`, `strict_L13_fraction` and `strict_L12_L13_fraction` for strict cores before seeding; unprefixed fractions refer to the grown domains. Legacy mode did not test L1_3: missing is not zero. See the [API](docs/api.md).

## Python API

```python
import numpy as np
from mt_lod import SlabOrder
from mt_lod.synthetic import fcc_slab, occupation

slab = fcc_slab('100')
pt = occupation(slab, 'l10')  # 1 = M; 0 = all other species grouped together
engine = SlabOrder(slab.q, slab.cell, slab.layer, a=slab.a)
calibration = engine.null_thresholds(pt, np.random.default_rng(42), permutations=64)
metrics, local = engine.classify(pt, calibration)
print(metrics['L10_fraction'], metrics['domain_count'])
```

See [basic_api.py](examples/basic_api.py) and [vacancy_snapshot.py](examples/vacancy_snapshot.py). `SlabOrderV2` is an alias-compatible class name. The API preserves NumPy arrays and undefined values as `NaN`; JSON output represents undefined values as `null`.

[M–X visualization examples](examples/mx_visualization/README.md): a runnable (100) slab tutorial and two de-identified bulk ordering illustrations.

## Interpret the results correctly

1. `ordered_fraction` is the **full core-plus-growth assignment fraction**, not a separate strict-core observable from a KMC implementation.
2. The denominator is the number of sites supplied to the engine. Remove vacancy coordinates and recalibrate if vacancies are absent sites; never encode a vacancy as an atom of another species.
3. `domain_count` counts connected assigned regions of the same exact variant. `legacy_seed_*` and `domain_seed` retain the older seed-growth grouping for comparison.
4. Layer-randomized references are diagnostics, not vetoes. They cannot by themselves distinguish a surface layer consisting entirely of M from every thin section of layered order.
5. `global_LRO_max` retains max(L1_0,L1_2). `global_LRO_all_max` takes the maximum over the active families. These contrasts are not exclusive phase identifiers.
6. The CLI calibrates using the supplied binary occupation and explicit seed. The finite-permutation thresholds need not match an earlier run that used a different calibration reference, even at the same composition.

The local classifier groups all species other than M together; it does not distinguish the order among X1, X2, X3, etc. The optional species-resolved short-range order (SRO) helper accepts four codes: 0=M, 1=X1, 2=X2, 3=X3. Legacy field names are retained for compatibility and do not impose chemical identities. The library does not map relaxed structures to a lattice, infer formation histories, or establish thermodynamic phase fractions.

## Development and release status

Tests use the standard-library `unittest` runner; NumPy is the only runtime dependency. See [validation and release notes](docs/validation.md), [changes](CHANGELOG.md), and the [method in Chinese](docs/method.zh-CN.md). The development-preview version is not a claim of journal publication or DOI registration.
