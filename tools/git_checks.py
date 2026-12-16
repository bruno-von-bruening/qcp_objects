#!/usr/bin/env -S python -B -I
"""Run the shared checks for the qcp_objects checkout."""

import os
from pathlib import Path
import sys

ENVO_NAME = 'qcp_objects'


if __name__ == "__main__":
    # Re-enter through the real script so conda run only launches once.
    hook = Path(sys.argv[0]).name
    if hook in ("pre-commit", "pre-push"):
        conda = os.environ.get("CONDA_EXE") or "conda"
        os.execvp(conda, [
            conda, "run", "--no-capture-output", "-n", ENVO_NAME,
            "python", "-B", "-I", str(Path(__file__).resolve()), hook, *sys.argv[1:],
        ])

    try:
        from qcp_global_utils.git_hooks import run_hook
        from qcp_global_utils.pre_commit import find_conda_recipe
    except ImportError as error:
        raise SystemExit(
            "Install the qcp_global_utils revision in install/qcp_objects_env.yaml "
            f"in the {ENVO_NAME} environment. "
            f"Import failed: {error}"
        ) from error

    root = Path(__file__).resolve().parents[1]
    run_hook(
        recipe=find_conda_recipe(root).relative_to(root),
        exporter=(sys.executable, "-B", "-m", "qcp_objects", "EXPORT"),
        packages=("qcp_global_utils",),
        project_distribution="qcp_objects",
        pre_push_test=("python", "-B", "-I", "-m", "pytest", "tests"),
    )
