from math import gamma
from pathlib import Path
from typing import Sequence

from pydantic import PrivateAttr, model_validator
from ruamel.yaml import YAML
from ruamel.yaml.comments import CommentedSeq

from qcp_objects.file_readers.horton import read_horton_mapping

from . import *
from .basis import molecular_radial_basis, radial_atomic_basis

class Radial_Weights:
    coordinates_of_sites    : List[Tuple[float,float,float]]
    types_of_sites          : List[str]

    ## what about contractions?
    functions_per_site  : List[int] # how many functions belong to each site
    decay_factors       : List[float] # exponent factor 
    decay_orders        : List[float] # exponent order (normally 1 or 2)
    normalizations      : List[float]

    coefficients        : List[float]   | None =None
    initial_coefficients : List[float] | None =None

    #def __init__(self, *args, **kwargs):
    #    try:
    #        for k, i in kwargs.items():
    #            if isinstance(i, (list, np.ndarray)):
    #                kwargs[k]=drop_to_string(i)
    #        super().__init__(*args,**kwargs)
    #    except Exception as ex:
    #        raise Exception(f"Problem in initializting \'ISA_Weights_Base\': {ex}")


class Stockholder_Partitioning(molecular_radial_basis):
    # A future iterative stockholder subclass could retain algorithm details such as
    # iteration counts, convergence thresholds and the stopping criterion.
    _converged: bool | None = PrivateAttr(default=None)

    @classmethod
    def from_horton_output(cls, data):
        """Build a partition from a native weights mapping or YAML/JSON file."""
        data = read_horton_mapping(data)
        if data['coordinate_unit'] != 'bohr':
            raise ValueError('Expected HORTON site coordinates in bohr')
        symbols = [nuclear_charge_to_element_symbol(z) for z in data['numbers']]
        geometry = dict(atom_types=symbols, centers=data['coordinates'])
        if data['method'].upper() == 'ISA':
            partition = ISAStockholder(**geometry, basis_expansions=data['radial_grids'])
            partition._converged = data.get('converged')
            return partition
        if data['bs_info_columns'] != ['order', 'exponent', 'population']:
            raise ValueError('Expected shell columns order, exponent, population')
        initial = data.get('initial_coefficients')
        if initial is not None and len(initial) != len(symbols):
            raise ValueError('Expected initial coefficients for every site')
        sites = []
        for i in range(len(symbols)):
            shells = np.asarray(data[f'bs_info_{i}'], dtype=float)
            if shells.ndim != 2 or shells.shape[1] != 3 or not len(shells) or not np.isfinite(shells).all():
                raise ValueError(f'Expected finite three-column shell data for site {i}')
            orders, exponents, populations = shells.T
            if np.any(orders <= 0) or np.any(exponents <= 0):
                raise ValueError(f'Shell orders and exponents must be positive at site {i}')
            if initial is not None and len(initial[i]) != len(shells):
                raise ValueError(f'Expected one initial coefficient per shell at site {i}')
            norms = orders * exponents ** (3 / orders) / (4 * np.pi * np.array([gamma(3 / n) for n in orders]))
            sites.append(radial_atomic_basis(
                exponent_orders=orders[:, None].tolist(), exponent_scales=exponents[:, None].tolist(),
                normalizations=norms[:, None].tolist(), coefficients=populations.tolist(),
                initial_coefficients=None if initial is None else initial[i],
            ))
        partition = cls(**geometry, basis_expansions=sites)
        partition._converged = data.get('converged')
        return partition

    def write_solution(self, path, converged=None, *, indent: int = 2, sites=None, molecule_name="dummy"):
        """Write portable YAML/JSON or a native Gaussian .ISA file.

        For .ISA output, sites optionally supplies a CamCASP .sites path.
        Missing convergence information is written as FALSE. Native files store
        the fitted shape functions, not the initial coefficients or fit history.
        """
        path = Path(path)
        status = self._converged if converged is None else converged
        if path.suffix == ".ISA":
            from .camcasp_isa import write_camcasp_isa

            return write_camcasp_isa(self, path, sites=sites, molecule_name=molecule_name, converged=status)

        if isinstance(indent, bool) or not isinstance(indent, int) or indent < 1:
            raise ValueError('indent must be a positive integer')
        data = self.model_dump(mode='json')
        for site in data['basis_expansions']:
            if site.get('center') is None:
                site.pop('center', None)
            if 'coefficients' in site:
                site['final_coefficients'] = site.pop('coefficients')
        if status is not None:
            data['converged'] = status
        if path.suffix.lower() in ('.yaml', '.yml'):
            for site in data['basis_expansions']:
                for key, value in site.items():
                    if isinstance(value, list):
                        site[key] = CommentedSeq(value)
                        site[key].fa.set_flow_style()
            writer = YAML()
            writer.default_flow_style = None
            writer.width = 2**31 - 1
            writer.indent(mapping=indent, sequence=indent + 2, offset=indent)
            writer.dump(data, path)
        elif path.suffix.lower() == '.json':
            path.write_text(json.dumps(data, indent=indent) + '\n', encoding='utf-8')
        else:
            raise ValueError('Expected a .yaml, .yml, .json or .ISA solution path')
        return path

    @classmethod
    def from_file(cls, path, *, grid_factory=None):
        """Load a portable stockholder solution or a legacy CamCASP/JSON solution."""
        path = Path(path)
        if path.suffix == '.ISA':
            from qcp_objects.file_readers.camcasp_reader import read_camcasp_solution

            reader = read_camcasp_solution(str(path))
            data = reader.dic
            partition = cls(centers=data["coordinates"], atom_types=data["atom_types"],
                            basis_expansions=data["atoms"])
            partition._converged = reader.converged
            return partition
        data = read_horton_mapping(path)
        if path.suffix.lower() == '.json' and 'shape_functions' in data:
            return cls(str(path))
        converged = data.pop('converged', None)
        if data.get('representation') == 'radial_samples':
            partition = ISASamples.model_validate(data).expand(grid_factory)
        elif data.get('representation') == 'radial_grid':
            partition = ISAStockholder.model_validate(data)
        else:
            for site in data['basis_expansions']:
                if 'final_coefficients' in site:
                    site['coefficients'] = site.pop('final_coefficients')
            partition = cls.model_validate(data)
        partition._converged = converged
        return partition

    def partition_weights(
        self, point: Sequence[float] | Sequence[Sequence[float]] | np.ndarray
    ) -> np.ndarray:
        """Return normalized weights for Cartesian points in the basis units.

        A point of shape (3,) gives (n_sites,) weights. A batch of shape
        (n_points, 3) gives (n_points, n_sites) weights, with one row per point.
        """
        values = self._shape_function_values(point)
        rows = values.reshape(-1, self.num_sites)
        totals = rows.sum(axis=1, keepdims=True)
        vanished = np.all(rows == 0, axis=1)
        if np.any(vanished) and all(isinstance(site, radial_atomic_basis) for site in self.basis_expansions):
            points = np.asarray(point, dtype=float).reshape(-1, 3)
            scaled = self._scaled_tail_values(points[vanished])
            tail_totals = scaled.sum(axis=1, keepdims=True)
            if np.any(tail_totals == 0):
                raise ValueError("Shape function values sum to zero at a requested point.")
            rows[vanished] = scaled / tail_totals
            totals[vanished] = 1
        if np.any(totals == 0):
            raise ValueError("Shape function values sum to zero at a requested point.")
        return (rows / totals).reshape(values.shape)

    def _scaled_tail_values(self, points):
        """Factor out the slowest exponential at each point before summing signed primitives."""
        terms = []
        points = points.astype(np.longdouble)
        for i, (center, site) in enumerate(zip(self.centers, self.basis_expansions)):
            radii = np.linalg.norm(points - center, axis=1)
            amplitudes = {}
            for coefficient, scales, orders, norms in zip(
                site.coefficients, site.exponent_scales, site.exponent_orders, site.normalizations
            ):
                for scale, order, norm in zip(scales, orders, norms):
                    key = (scale, order)
                    amplitudes[key] = amplitudes.get(key, 0) + np.longdouble(coefficient) * norm
            for (scale, order), amplitude in amplitudes.items():
                if amplitude:
                    exponent = -scale * radii ** order
                    # Match the radial evaluator's cutoff for growing exponentials.
                    terms.append((i, amplitude, np.where(exponent < 20, exponent, -np.inf)))

        scaled = np.zeros((len(points), self.num_sites), dtype=np.longdouble)
        if terms:
            shift = np.maximum.reduce([exponent for _, _, exponent in terms])
            shift = np.where(np.isfinite(shift), shift, 0)
            for i, amplitude, exponent in terms:
                scaled[:, i] += amplitude * np.exp(exponent - shift)
        return scaled

    def promolecule(
        self, point: Sequence[float] | Sequence[Sequence[float]] | np.ndarray
    ) -> np.float64 | np.ndarray:
        """Sum the unnormalized site shape functions at each Cartesian point.

        Return a scalar for one point or a one-dimensional array for a batch.
        """
        return self._shape_function_values(point).sum(axis=-1)

    def _shape_function_values(
        self, point: Sequence[float] | Sequence[Sequence[float]] | np.ndarray
    ) -> np.ndarray:
        points = np.asarray(point, dtype=float)
        single_point = points.shape == (3,)
        if single_point or points.shape == (0,):
            points = points.reshape(-1, 3)
        if points.ndim != 2 or points.shape[1] != 3:
            raise ValueError("Expected a Cartesian point or a batch of points, each with three coordinates.")

        values = np.column_stack([
            site.evaluate(np.linalg.norm(points - center, axis=1))[1]
            for center, site in zip(self.centers, self.basis_expansions)
        ])
        return values[0] if single_point else values


class RadialDensity(BaseModel):
    """Tabulated ISA shape function and its radial quadrature in atomic units."""
    radial_points: list[float]
    radial_weights: list[float]
    density: list[float]

    @model_validator(mode='after')
    def check_mesh(self):
        size = len(self.radial_points)
        if size < 2 or len(self.density) != size or len(self.radial_weights) != size:
            raise ValueError('ISA radial points, weights, and density must have matching lengths of at least two')
        if not np.all(np.diff(self.radial_points) > 0):
            raise ValueError('ISA radial points must increase')
        return self

    def evaluate(self, radii):
        from scipy.interpolate import CubicSpline

        # Other atoms can sample beyond this mesh. Cubic extrapolation there can
        # produce negative tails or growing densities even for a decaying fit.
        points = np.clip(radii, self.radial_points[0], self.radial_points[-1])
        values = CubicSpline(self.radial_points, self.density)(points)
        values = np.where(np.asarray(radii) > self.radial_points[-1], 0.0, values)
        return radii, np.maximum(values, 0.0) + 1e-100


class ISASamples(BaseModel):
    """ISA profiles transported without repeating the quadrature at every site."""
    representation: Literal['radial_samples'] = 'radial_samples'
    atom_types: list[str]
    centers: list[tuple[float, float, float]]
    radial: dict
    densities: list[list[float]]

    def expand(self, grid_factory):
        # The integration grid may differ from the original partitioning grid.
        if grid_factory is None:
            raise ValueError("Compact ISA samples require a grid factory")
        radial = grid_factory(radial=self.radial).radial
        sites = []
        for symbol, density in zip(self.atom_types, self.densities, strict=True):
            mesh = radial.build(element_symbol_to_nuclear_charge(symbol))
            sites.append(RadialDensity(radial_points=mesh.points, radial_weights=mesh.weights,
                                       density=density))
        return ISAStockholder(atom_types=self.atom_types, centers=self.centers, basis_expansions=sites)


class ISAStockholder(Stockholder_Partitioning):
    representation: Literal['radial_grid'] = 'radial_grid'
    basis_expansions: list[RadialDensity]
