from pathlib import Path
import subprocess
import sys

import yaml
from qcp_global_utils.environment.file_handling import load_json_or_yaml


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data"


def run_cli(directory, *args):
    return subprocess.run(
        [sys.executable, "-m", "qcp_objects", *args],
        cwd=directory, text=True, capture_output=True, check=True,
    )


def test_module_version(tmp_path):
    from qcp_objects import __version__

    assert run_cli(tmp_path, "--version").stdout.strip() == f"qcp_objects {__version__}"


def test_compute_and_compare_maps(tmp_path):
    run_cli(tmp_path, "DMP", "--mom", DATA / "H2.mom", "--grid", DATA / "H2_idsurf.json",
            "--ranks", "max1", "-o", "h2.map.json")
    dmp_report = load_json_or_yaml(tmp_path / "results.yml")
    assert Path(dmp_report["files"]["map"]).name == "h2.map.json"
    run_cli(tmp_path, "esp", "--trial", "h2.map.json", "--ref", "h2.map.json")
    results = yaml.safe_load((tmp_path / "results.yaml").read_text())
    assert results["results"]["statistical_indicators"]["abs"] == 0


def test_export_environment(tmp_path):
    run_cli(tmp_path, "EXPORT")
    report = tmp_path / "package_versions.yaml"
    versions = yaml.safe_load(report.read_text())
    assert versions["qcp_objects"] and versions["qcp_global_utils"]

    recipe = tmp_path / "env.yaml"
    recipe.write_text("name: example\ndependencies:\n  - pip:\n    - rdkit\n")
    run_cli(tmp_path, "export", "--in-place", "-f", recipe)
    packages = yaml.safe_load(recipe.read_text())["dependencies"][0]["pip"]
    assert "rdkit" in packages
    assert any("qcp_global_utils.git@" in item for item in packages)
    assert not any("qcp_objects.git@" in item for item in packages)
