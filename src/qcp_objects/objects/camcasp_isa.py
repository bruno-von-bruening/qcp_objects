"""Write native CamCASP shape functions from a Gaussian stockholder solution."""

from math import fsum, isfinite, pi

import numpy as np
from qcp_global_utils.encoding_and_conversion.encoding import element_symbol_to_nuclear_charge

from .camcasp_helper import camcasp_sites
from .properties import geometry


def _site_tags(solution, sites):
    if not solution.atom_types:
        raise ValueError("The ISA solution needs an atom type for each site")
    if sites is None:
        return geometry(
            coordinates=solution.centers, atom_types=solution.atom_types, length_units="BOHR"
        ).camcasp_atom_tags

    labels = camcasp_sites(str(sites))
    if labels.site_types != solution.atom_types or not np.allclose(
        labels.coordinates, solution.centers, atol=1e-4, rtol=0
    ):
        raise ValueError("ISA atom types and coordinates must match the CamCASP sites in order")
    return labels.site_tags


def _gaussians(basis):
    """Rescale each coefficient so the normalized S Gaussian has the same amplitude."""
    if not basis.coefficients:
        raise ValueError("Expected fitted coefficients for each ISA site")
    for scales, orders, norms, coefficient in zip(
        basis.exponent_scales, basis.exponent_orders, basis.normalizations, basis.coefficients, strict=True
    ):
        if len(scales) != 1 or orders != [2] or len(norms) != 1:
            raise ValueError("CamCASP conversion requires uncontracted Gaussians of order 2")
        alpha = scales[0]
        if not isfinite(alpha) or alpha <= 0:
            raise ValueError("Gaussian exponents must be finite and positive")
        norm = (2 * alpha / pi) ** 0.75
        amplitude = coefficient * norms[0]
        if not isfinite(amplitude):
            raise ValueError("Gaussian amplitudes must be finite")
        yield alpha, norm, amplitude / norm


def _atom_lines(atom, center, tag, basis, molecule, status):
    primitives = list(_gaussians(basis))
    size = len(primitives)
    charge = element_symbol_to_nuclear_charge(atom)
    # ISA-CHARGE is the integrated electron population of the shape function.
    population = fsum(c * norm * (pi / alpha) ** 1.5 for alpha, norm, c in primitives)
    coords = " ".join(f"{coordinate:.17g}" for coordinate in center)
    lines = [
        f"  BEGIN ATOM {tag}",
        f"    LABEL {tag}",
        f"    NAME {tag} atom in molecule {molecule}",
        f"    TYPE {atom}",
        f"    MOLECULE {molecule}",
        f"    ISA-CONVERGED {status}",
        "    KLA-BASIS 0.0",
        "    KLA-GRID 0.0",
        "    UNITS BOHR",
        f"    Z {charge}",
        f"    COORDS {coords}",
        "    BEGIN ISA-SHAPE-FUNCTION",
        f"      ISA-CHARGE {population:.16e}",
        "      BEGIN BASIS",
        "        NAME NO NAME",
        "        MAIN-AUX dummy",
        "        TYPE",
        "        ATOMS 1",
        "        ATOM-TYPES 1",
        "        SITES 1",
        f"        SHELLS {size}",
        f"        PRIMITIVES {size}",
        "        MOL-CHARGE 0",
        "        MAX-L 0",
        f"        SIZE {size}",
        "        GTO-TYPE Spherical",
        "        UNITS BOHR",
        "        BEGIN SITES",
        f"          1 {tag} {charge:.1f} {coords} TYPE {atom}",
        "        END SITES",
        "        BEGIN NORMALIZATION",
        "          ! Fully normalized S Gaussians, (2 alpha / pi)^(3/4).",
        "        END NORMALIZATION",
        "        BEGIN BASIS-FUNCTIONS",
    ]
    for index, (alpha, norm, _) in enumerate(primitives, 1):
        lines.extend([f"          {index} 1 S 0 0 1", f"            1 {norm:.16e} {alpha:.16e}"])
    lines.extend(["        END BASIS-FUNCTIONS", "      END BASIS", "      BEGIN COEFFICIENTS"])
    lines.extend(f"        {i} {c:.16e}" for i, (_, _, c) in enumerate(primitives, 1))
    lines.extend([
        "      END COEFFICIENTS",
        "    END ISA-SHAPE-FUNCTION",
        "    BEGIN TAIL-FIX",
        "      DEFINED FALSE",
        "      FUNC-INDX -1",
        "      A 0.0",
        "      b 0.0",
        "      c 0.0",
        "      r1 0.0",
        "      FUNC-DESC no-fix",
        "    END TAIL-FIX",
        f"  END ATOM {tag}",
    ])
    return lines


def write_camcasp_isa(solution, path, *, sites, molecule_name, converged):
    """Validate all sites before writing the native Gaussian expansion in bohr."""
    if getattr(solution, "representation", None) == "radial_grid":
        raise ValueError("CamCASP conversion requires a Gaussian expansion, not a radial grid")
    if not molecule_name.strip() or "\n" in molecule_name or "\r" in molecule_name:
        raise ValueError("Expected a single-line molecule name")
    tags = _site_tags(solution, sites)
    status = "TRUE" if converged else "FALSE"
    lines = [
        "BEGIN ISA",
        f"  MOLECULE {molecule_name}",
        "  ISA-DONE TRUE",
        f"  ISA-CONVERGED {status}",
        "  F-BASIS 0.0",
        "  F-GRID 0.0",
        f"  NUM-ISA-ATOMS {len(tags)}",
    ]
    for atom, center, tag, basis in zip(
        solution.atom_types, solution.centers, tags, solution.basis_expansions, strict=True
    ):
        lines.extend(_atom_lines(atom, center, tag, basis, molecule_name, status))
    path.write_text("\n".join([*lines, "END ISA", ""]), encoding="utf-8")
    return path
