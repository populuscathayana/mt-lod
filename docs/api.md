# API and input format

[中文](api.zh-CN.md)

## Geometry and occupation

| Argument / NPZ array | Shape | Meaning |
|---|---|---|
| `q` | `(N,3)` | FCC integer coordinates in units of `a/2`, in a conventional cubic crystal frame; row sums must be even |
| `cell` | `(3,3)` | Cartesian cell vectors as rows, in angstrom; the first two rows span the periodic surface |
| `layer` | `(N,)` | Finite numeric layer labels; ordered from the lower surface to the upper surface; not necessarily consecutive integers |
| `pt` | `(N,)` | Binary occupation: 1=reference metal M; 0=all other species grouped together |
| `a` | scalar | Conventional FCC lattice constant in angstrom; defaults to 3.9 if omitted |
| `species` | `(N,)`, optional | Optional SRO codes: 0=M, 1=X1, 2=X2, 3=X3; the sites coded 0 must have `pt=1` |

M, X1, X2 and X3 denote roles chosen by the caller. Legacy input and output field names still work and retain the same numerical meanings. The binary classifier can group any number of other species; the optional SRO helper itself accepts only the four codes above.

In legacy SRO keys, `Pt`, `Fe`, `Ni`, and `Cu` stand for codes 0, 1, 2, and 3, respectively. Thus `SRO_Pt_Fe` means M–X1, while `SRO_Pt_X` means M versus all X species combined. Likewise, `surface_Pt_fraction`, `Pt_count`, `Pt_fraction`, and the `pt_fraction` synthetic-input option refer to M, regardless of its actual chemical identity. These names are retained for file and API compatibility, not as element assignments.

Optional string scalars `boundary` and `template_set` record non-default modes; old NPZs need no new keys. `slab` wraps only the first two vectors. `bulk` wraps all three and still requires `layer` for profiles, layer shuffles and SRO. Bulk has no free surface: `surface_Pt_fraction` is undefined. Every periodic translation must preserve all active variants. Supply each site only once. Coordinates must be integral within `1e-7`; do not supply arbitrary relaxed positions.

Extended and bulk modes reject repeated periodic images of one site within a three-shell window. Odd conventional repeat counts along a periodic cubic axis can change a variant. Use a commensurate supercell. No periodicity is imposed across slab vacuum.

To represent vacancies, remove their rows from `q`, `layer`, `pt`, and `species` together. Rebuild the engine and calibration after changing the site list. `cell` stays unchanged. Every reported fraction then uses the remaining, present-site count; the package does not silently restore an original full-lattice denominator.

## Choosing templates and boundaries

```python
from mt_lod.analysis import analyze_snapshot, compare_template_sets

result = analyze_snapshot(q, cell, layer, pt, template_set="extended70", boundary="bulk")
paired = compare_template_sets(q=q, cell=cell, layer=layer, pt=pt, boundary="bulk", seed=42)
```

`SlabOrder` and `analyze_snapshot` default to `template_set="legacy22", boundary="slab"`. Paired runs use identical permutations but separate maxima and quantiles. CLI `--template-set compare` writes separate directories. Explicit CLI settings override saved NPZ options; only `demo --pattern l13` selects extended70 automatically. Repeat the seed and permutation counts to reproduce a run.

`NAMES` still contains 22 names. Decode with `engine.names` or `geometry.template_names`. In `NAMES_70`, IDs 22–69 alternate between `L13_t_0` and `L13_t_1`. `L13_VARIANTS[t]` gives (k, s, p, b). `occupation(slab, variant=23, template_set="extended70")` and `occupation(slab, "l13")` both generate the first complementary, M-rich variant.

## Core methods

```python
engine = SlabOrder(q, cell, layer, a=3.9)
cal = engine.null_thresholds(pt_reference, rng, permutations=64)
metrics, local = engine.classify(pt, cal)
global_metrics = engine.global_order(pt)
sro_metrics = engine.sro(species)
diagnostics, trials = engine.layer_reference(pt, cal, rng, permutations=16)
layers, domain_layers = engine.layer_profiles(pt, local)
```

The calibration object binds thresholds to the canonical geometry, site order, template set, boundary and total count of M sites. A layer-preserving calibration additionally binds the per-layer M counts. Bare v1 threshold arrays are deliberately not accepted by the public v2 classifier. Reusing calibration within a fixed geometry/composition is supported; changing any binding requires recalibration.

`RULES` in the core module describes the frozen implemented criteria; it is not a public hyperparameter-tuning interface. `canonical_pt` is retained as an optional deterministic Java-shuffle compatibility helper. It requires no Java installation and is **not** the default calibration reference used by the CLI.

## Result fields

| Field | Meaning |
|---|---|
| `L10_fraction`, `L11_fraction`, `L12_fraction` | Assigned family fractions, denominator N |
| `L10_eta`, `L11_eta`, `L12_eta` | Mean raw sublattice contrast among assigned sites of that family; NaN if absent |
| `L13_fraction`, `L13_eta` | Extended mode: grown L1_3 fraction and conditional contrast |
| `L12_L13_fraction` | Exclusive union of L1_2 and L1_3 in one extended competition |
| `ordered_fraction` | Sum of all active assigned family fractions |
| `strict_*_fraction` | Before seeding: both scales pass for one signed variant; covers families, ordered total and extended L12_L13 union |
| `*_sites` | Integer family, union or ordered totals, including strict versions. Divide by the full lattice size if required externally. |
| `interface_fraction` | Unassigned sites whose three-shell score exceeds the 95% threshold; an operational label, not a separately proven geometric interface |
| `disordered_fraction` | Remaining weak-signal fraction; not proof of ideal randomness |
| `strong_signal_fraction` | `1 - disordered_fraction` |
| `domain_count`, `largest_domain_fraction`, `mean_domain_sites` | Final same-variant connected-domain statistics |
| `legacy_seed_*` | Older grouping statistics retained for comparison |
| `global_LRO_max` / `global_LRO_all_max` | Original L1_0/L1_2 maximum / maximum over active families; extended mode also reports `global_L13` |
| `fcc_sublattice_h_Pt_fraction`, `fcc_sublattice_h_sites` | M fraction and size of each of four FCC sublattices, h=0..3 |

`local` contains zero-based `label` (grown), `strict_label` (before seeding), `domain`, `domain_seed`, and `eta`, `gain`, `gap` arrays. Negative labels are unassigned. Use `engine.names[label]` only for nonnegative labels. Domain IDs have meaning within one snapshot, not as persistent temporal identities.

Layer-reference outputs include a mean, sample standard deviation, 95%/99% quantiles, signed observed-minus-reference-mean, and empirical greater-or-equal fraction for each tested metric. They are not a corrected phase fraction or a calibrated significance test. Whole-layer and within-domain profiles include counts, M fractions, and heights along the slab normal.

## High-level snapshot API

`mt_lod.analysis.analyze_snapshot(...)` combines classification, global metrics, optional SRO, optional layer references, and profiles. `layer_permutations=0` skips the layer-reference calculation. It does not change the main classification. `load_snapshot` uses `allow_pickle=False`; no external path or object loading is needed.

`write_result` creates a new/empty directory. It writes:

- `summary.json`: versions, seeds, geometry, metrics, profiles, and raw layer-reference trials;
- `labels.npz`: per-site result arrays;
- `thresholds.npz`: q99/q95 arrays for both window sizes;
- `input.npz`: supplied snapshot when requested by the CLI.

The output contains no inferred absolute source path. Undefined numerical metrics are `null` in JSON and remain `NaN` in the Python API.
