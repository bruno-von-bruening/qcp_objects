"""Portable JSON/YAML and array-based NPZ files for meshes and surface potentials."""

from pathlib import Path

import numpy as np
from qcp_global_utils.environment.file_handling import dump_content_to_file


_ARRAYS = {"vertices", "faces", "values", "weights", "scalars", "surface_values"}


def read_surface_file(path):
    """Read mesh or ESP data without expanding numeric arrays into Python lists."""
    from qcp_global_utils.environment.file_handling import load_content_from_file

    data = load_content_from_file(path)
    if Path(path).suffix.lower() == ".npz":
        # Validate scientific array fields before restoring the selected weighting rule.
        for key, value in data.items():
            if isinstance(value, np.ndarray) and (key not in _ARRAYS | {"vertex_weights"} or value.dtype.kind not in "iuf"):
                raise ValueError(f"Unrecognized surface array {key!r}")
        if "vertex_weights" in data:
            data["_weights"] = {data["weight_type"]: data.pop("vertex_weights")}
    return data


def write_surface_file(path, data):
    """Write the selected format once. NPZ members contain numeric arrays and a JSON header."""
    path = Path(path)
    if path.suffix.lower() != ".npz":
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
    dump_content_to_file({**metadata, **arrays}, str(path))
    return path
