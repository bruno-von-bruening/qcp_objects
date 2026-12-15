"""Read mappings used by native HORTON exports and portable solutions."""
import json
from collections.abc import Mapping
from os import PathLike
from pathlib import Path

from ruamel.yaml import YAML


def read_horton_mapping(data):
    """Accept a decoded mapping or a JSON/YAML file path."""
    if isinstance(data, (str, PathLike)):
        path = Path(data)
        if path.suffix.lower() == '.json':
            data = json.loads(path.read_text(encoding='utf-8'))
        elif path.suffix.lower() in ('.yaml', '.yml'):
            data = YAML(typ='safe').load(path)
        else:
            raise ValueError('Expected a .yaml, .yml or .json file')
    if not isinstance(data, Mapping):
        raise ValueError("Expected a mapping or a path to a JSON/YAML mapping")
    return data
