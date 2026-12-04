from typing import Sequence

from . import *
from .basis import molecular_radial_basis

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
    def partition_weights(
        self, point: Sequence[float] | Sequence[Sequence[float]] | np.ndarray
    ) -> np.ndarray:
        """Return normalized weights for Cartesian points in the basis units.

        A point of shape (3,) gives (n_sites,) weights. A batch of shape
        (n_points, 3) gives (n_points, n_sites) weights, with one row per point.
        """
        values = self._shape_function_values(point)
        totals = values.sum(axis=-1, keepdims=True)
        if np.any(totals == 0):
            raise ValueError("Shape function values sum to zero at a requested point.")
        return values / totals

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
