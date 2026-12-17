# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""Single-snapshot analysis and portable NumPy/JSON input-output helpers."""
import json
from pathlib import Path
import numpy as np
from . import __version__
from .core import RULES, SlabOrderV2


def load_snapshot(path):
    """Load q, cell, layer, pt and optional a/species from an NPZ without pickle."""
    with np.load(path, allow_pickle=False) as data:
        required = {"q", "cell", "layer", "pt"}
        missing = required - set(data.files)
        if missing:
            raise ValueError("missing NPZ arrays: " + ", ".join(sorted(missing)))
        result = {key: data[key].copy() for key in required}
        a = data["a"] if "a" in data else np.array(3.9)
        if np.asarray(a).size != 1:
            raise ValueError("a must contain a single lattice constant")
        result["a"] = float(np.asarray(a).reshape(-1)[0])
        if "species" in data:
            result["species"] = data["species"].copy()
        # Old NPZ files have neither key and retain the legacy slab defaults.
        for key in ("boundary", "template_set"):
            if key in data:
                result[key] = str(data[key].item())
    return result


def analyze_snapshot(q, cell, layer, pt, *, a=3.9, species=None, seed=42,
                     global_permutations=64, layer_permutations=16,
                     template_set="legacy22", boundary="slab"):
    """Analyze one structure; no filesystem access or reference-project imports.

    The global null is generated from this input occupation. Reproduce an older
    calibration exactly by calling the core API with the original reference
    vector and random seed instead. layer_permutations=0 disables diagnostics.
    """
    engine = SlabOrderV2(q, cell, layer, a, template_set=template_set, boundary=boundary)
    pt = engine._pt(pt)
    if not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    if not isinstance(layer_permutations, (int, np.integer)) or layer_permutations < 0 or layer_permutations == 1:
        raise ValueError("layer_permutations must be zero or an integer >= 2")
    if species is not None:
        species = np.asarray(species)
        if species.shape != pt.shape or not np.array_equal(species == 0, pt == 1):
            raise ValueError("species code 0 (reference metal M) must be consistent with pt=1")
    threshold = engine.null_thresholds(pt, np.random.default_rng(seed), global_permutations)
    metrics, local = engine.classify(pt, threshold)
    metrics.update(engine.global_order(pt))
    if species is not None:
        metrics.update(engine.sro(species))
    reference = []
    if layer_permutations:
        diagnostics, reference = engine.layer_reference(
            pt, threshold, np.random.default_rng(seed + 1), layer_permutations)
        metrics.update(diagnostics)
    layers, domain_layers = engine.layer_profiles(pt, local)
    rules = dict(RULES, growth_requires_scale_agreement=template_set == "extended70")
    if template_set == "extended70":
        rules["growth_gap_shell2_exclusive"] = 1e-9
    geometry = engine.geometry_metadata()
    return dict(
        metadata=dict(package_version=__version__, algorithm_version=engine.algorithm_version,
                      template_set=template_set, template_count=len(engine.names), boundary=boundary,
                      calibration_pool="all_present_sites" if boundary == "bulk" else "per_layer",
                      fraction_denominator="present_sites", strict_classification="before_seeding",
                      classification="core_plus_growth", rules=rules,
                      n_present_sites=engine.n, n_pt=int(pt.sum()),
                      seed=int(seed), layer_seed=int(seed + 1),
                      global_permutations=int(global_permutations),
                      layer_permutations=int(layer_permutations),
                      calibration_reference="input_binary_occupation", periodic=geometry["periodic"]),
        metrics=metrics, local=local, geometry=geometry,
        thresholds={f"q{quantile}_shell{scale+2}": threshold[scale][j]
                    for scale in range(2) for j, quantile in enumerate((99, 95))},
        layer_profiles=layers, domain_layer_profiles=domain_layers, layer_reference=reference,
    )


def compare_template_sets(**snapshot):
    """Paired permutations, separate maxima and thresholds; no shared calibration."""
    snapshot.pop("template_set", None)
    return {mode: analyze_snapshot(**snapshot, template_set=mode)
            for mode in ("legacy22", "extended70")}


def json_ready(value):
    """Use JSON null for undefined metrics; do not emit nonstandard NaN tokens."""
    if isinstance(value, np.ndarray):
        return json_ready(value.tolist())
    if isinstance(value, np.generic):
        return json_ready(value.item())
    if isinstance(value, dict):
        return {k: json_ready(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_ready(v) for v in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def write_result(result, output, *, snapshot=None):
    """Write a new result directory; refuse to replace existing contents."""
    output = Path(output)
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise FileExistsError("output must be a new or empty directory")
    output.mkdir(parents=True, exist_ok=True)
    summary = {k: v for k, v in result.items() if k not in ("local", "thresholds")}
    (output / "summary.json").write_text(
        json.dumps(json_ready(summary), indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8")
    np.savez_compressed(output / "labels.npz", **result["local"])
    np.savez_compressed(output / "thresholds.npz", **result["thresholds"])
    if snapshot is not None:
        saved = dict(snapshot)
        for key, default in (("boundary", "slab"), ("template_set", "legacy22")):
            value = result["metadata"][key]
            if key in saved or value != default:
                saved[key] = value
        np.savez_compressed(output / "input.npz", **saved)
    return output
