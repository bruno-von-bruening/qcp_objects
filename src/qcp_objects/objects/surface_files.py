"""Portable JSON and array-based NPZ files for meshes and surface potentials."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from qcp_global_utils.environment.file_handling import dump_content_to_file, load_json_or_yaml


_ARRAYS = {"vertices", "faces", "values", "weights", "scalars", "surface_values"}


def read_surface_file(path):
    """Read mesh or ESP data without expanding numeric arrays into Python lists."""
    path = Path(path)
    if path.suffix != ".npz":
        return load_json_or_yaml(str(path))

    # Metadata carries the units, topology, weighting rule and ordered mesh hashes.
    with np.load(path, allow_pickle=False) as archive:
        if "metadata" not in archive or not set(archive.files) <= _ARRAYS | {"metadata", "vertex_weights"}:
            raise ValueError(f"Unrecognized surface archive: {path}")
        data = json.loads(archive["metadata"].item())
        for key in _ARRAYS.intersection(archive.files):
            data[key] = archive[key]
        if "vertex_weights" in archive:
            data["_weights"] = {data["weight_type"]: archive["vertex_weights"]}
    return data


def write_surface_file(path, data):
    """Write the selected format once. NPZ members contain numeric arrays and a JSON header."""
    path = Path(path)
    if path.suffix != ".npz":
        if not path.name.endswith((".json", ".json.xz", ".json.gz")):
            raise ValueError("Expected .npz, .json, .json.xz or .json.gz")
        document = {key: value.tolist() if isinstance(value, np.ndarray) else value for key, value in data.items()}
        if "_weights" in document:
            document["_weights"] = {key: np.asarray(value).tolist() for key, value in document["_weights"].items()}
        dump_content_to_file(document, str(path), compact_json=True)
        return path

    # Retain exact array precision and avoid object arrays that would require pickle.
    metadata = dict(data)
    arrays = {key: np.asarray(metadata.pop(key)) for key in _ARRAYS.intersection(data) if data[key] is not None}
    if metadata.get("_weights") is not None:
        rule = metadata["weight_type"]
        stored = metadata.pop("_weights")
        if set(stored) != {rule}:
            raise ValueError("Expected weights for the selected mesh weighting rule")
        arrays["vertex_weights"] = np.asarray(stored[rule])
    if any(array.dtype.kind not in "iuf" for array in arrays.values()):
        raise ValueError("Expected numeric surface arrays")
    with TemporaryDirectory(dir=path.parent) as temp:
        pending = Path(temp) / "pending.npz"
        np.savez(pending, metadata=json.dumps(metadata, allow_nan=False), **arrays)
        pending.replace(path)
    return path
