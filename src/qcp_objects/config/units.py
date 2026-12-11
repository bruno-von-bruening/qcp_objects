"""Unit conversions using Pint when installed, with a CODATA 2022 fallback."""

from __future__ import annotations

from enum import Enum
from typing import Annotated, Literal

from pydantic import BeforeValidator

# CODATA 2022, Table XXXV, p. 025002-50, under “Atomic units (a.u.)”.
# Find “a.u. of length: Bohr radius (bohr)”, 5.291 772 105 44(82) × 10^-11 m.
# Relative standard uncertainty: 1.6e-10. Accessed 2026-12-09.
# https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=50
# NIST SP 811, §5.2, Table 9, ångström row: “Å = 0.1 nm = 10^-10 m”.
# Accessed 2026-12-09.
# https://www.nist.gov/pml/special-publication-811/nist-guide-si-chapter-5-units-outside-si
BOHR_TO_ANGSTROM_back = 0.529177210544

# CODATA 2022, Table XXXV, p. 025002-50, “a.u. of energy: Hartree energy”
# row, 4.359 744 722 2060(48) × 10^-18 J.
# Relative standard uncertainty: 1.1e-12. Accessed 2026-12-09.
# https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=50
_HARTREE_TO_JOULE_back = 4.3597447222060e-18

# NIST SP 330, §2.2, Table 1, “Avogadro constant” row, in mol^-1.
# The section states: “The numerical values of the seven defining constants have no uncertainty.”
# Accessed 2026-12-09.
# https://www.nist.gov/pml/special-publication-330/sp-330-section-2
_AVOGADRO_CONSTANT_back = 6.02214076e23

# NIST SP 330, §2.2, Table 1, “Planck constant” (J s) and
# “speed of light in vacuum” (m/s) rows. Both are exact. Accessed 2026-12-09.
# https://www.nist.gov/pml/special-publication-330/sp-330-section-2
_PLANCK_CONSTANT_back = 6.62607015e-34
_SPEED_OF_LIGHT_back = 299792458

try:
    from pint import UnitRegistry as _UnitRegistry
except ModuleNotFoundError as error:
    if error.name != 'pint':
        raise
    BOHR_TO_ANGSTROM = BOHR_TO_ANGSTROM_back
    _HARTREE_TO_JOULE = _HARTREE_TO_JOULE_back
    _AVOGADRO_CONSTANT = _AVOGADRO_CONSTANT_back
    _PLANCK_CONSTANT = _PLANCK_CONSTANT_back
    _SPEED_OF_LIGHT = _SPEED_OF_LIGHT_back
else:
    # The constant values follow the installed Pint registry's definitions.
    _quantity = _UnitRegistry().Quantity
    BOHR_TO_ANGSTROM = _quantity(1, 'bohr').to('angstrom').magnitude
    _HARTREE_TO_JOULE = _quantity(1, 'hartree').to('joule').magnitude
    _AVOGADRO_CONSTANT = _quantity(1, 'avogadro_constant').to('1 / mole').magnitude
    _PLANCK_CONSTANT = _quantity(1, 'planck_constant').to('joule * second').magnitude
    _SPEED_OF_LIGHT = _quantity(1, 'speed_of_light').to('meter / second').magnitude

ANGSTROM_TO_BOHR = 1.0 / BOHR_TO_ANGSTROM
HARTREE_TO_KJ_MOL = _HARTREE_TO_JOULE * _AVOGADRO_CONSTANT / 1000

# CODATA 2022, Table XXXVI, p. 025002-51, “Relevant unit”, 1 [m^-1] row.
# Its energy equivalent is (1 m^-1)hc. Convert cm^-1 to m^-1 and J/mol
# to kJ/mol. Accessed 2026-12-09.
# https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=51
WAVENUMBER_TO_KJ_MOL = _PLANCK_CONSTANT * _SPEED_OF_LIGHT * 100 * _AVOGADRO_CONSTANT / 1000


class Unit(Enum):
    """Units and their multipliers to bohr, Hartree, or inverse bohr."""

    BOHR = ('length', 1.0)
    ANGSTROM = ('length', ANGSTROM_TO_BOHR)
    HARTREE = ('energy', 1.0)
    # Convert molar energies to Hartree per particle using Avogadro's constant.
    KJ_MOL = ('energy', 1.0 / HARTREE_TO_KJ_MOL)
    BOHR_INVERSE = ('inverse length', 1.0)
    # A wavenumber in cm^-1 is multiplied by the number of cm in one bohr.
    CM_INVERSE = ('inverse length', BOHR_TO_ANGSTROM * 1e-8)

    @property
    def dimension(self) -> str:
        return self.value[0]

    @property
    def to_atomic_units(self) -> float:
        return self.value[1]


_UNIT_NAMES = {unit.name: unit for unit in Unit}
_UNIT_NAMES.update({
    'ANG': Unit.ANGSTROM,
    'Å': Unit.ANGSTROM,
    'ÅNGSTRÖM': Unit.ANGSTROM,
    'KJ/MOL': Unit.KJ_MOL,
    'BOHR-1': Unit.BOHR_INVERSE,
    'BOHR^-1': Unit.BOHR_INVERSE,
    'BOHR⁻¹': Unit.BOHR_INVERSE,
    'CM-1': Unit.CM_INVERSE,
    'CM^-1': Unit.CM_INVERSE,
    'CM⁻¹': Unit.CM_INVERSE,
})


def conversion_factor(source: Unit | str, target: Unit | str) -> float:
    """Return a multiplier between units of the same dimension."""
    source_unit = _parse_unit(source)
    target_unit = _parse_unit(target)
    if source_unit.dimension != target_unit.dimension:
        raise ValueError(
            f'Cannot convert {source_unit.name} ({source_unit.dimension}) '
            f'to {target_unit.name} ({target_unit.dimension})'
        )
    return source_unit.to_atomic_units / target_unit.to_atomic_units


def _parse_unit(unit: Unit | str) -> Unit:
    if isinstance(unit, Unit):
        return unit
    try:
        return _UNIT_NAMES[unit.strip().upper()]
    except (AttributeError, KeyError):
        raise ValueError(f'Unsupported unit: {unit!r}') from None


def _canonical_unit_name(value: Unit | str) -> str:
    return _parse_unit(value).name


LengthUnit = Annotated[Literal['BOHR', 'ANGSTROM'], BeforeValidator(_canonical_unit_name)]
