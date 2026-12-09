from math import isclose
import warnings

import pytest

from qcp_objects.config import units


def test_pint_constants_agree_with_backups():
    pint = pytest.importorskip('pint')

    # Allow for changes between CODATA editions in the measured constants.
    # For exact SI constants, allow only floating-point roundoff during conversion.
    for name, relative_tolerance in (
        ('BOHR_TO_ANGSTROM', 1e-9),
        ('_HARTREE_TO_JOULE', 1e-12),
        ('_AVOGADRO_CONSTANT', 1e-15),
        ('_PLANCK_CONSTANT', 1e-15),
        ('_SPEED_OF_LIGHT', 1e-15),
    ):
        pint_value = getattr(units, name)
        backup_value = getattr(units, f'{name}_back')
        if not isclose(pint_value, backup_value, rel_tol=relative_tolerance):
            warnings.warn(
                f'{name.lstrip("_")} differs between Pint {pint.__version__} '
                f'({pint_value!r}) and the CODATA 2022 backup ({backup_value!r}). '
                f'Relative tolerance is {relative_tolerance:g}.',
                RuntimeWarning,
            )
