from . import *
from .grids import molecular_isodensity_grid
from qcp_objects.config import MAX_RANK
from qcp_objects.config.units import LengthUnit, Unit, conversion_factor
import copy
from functools import lru_cache
from itertools import product
from math import comb, factorial, isqrt
from pydantic import PrivateAttr, model_serializer
from typing import Literal
from qcp_objects.file_readers.camcasp_reader import read_mom_file
from qcp_objects.file_readers.horton import read_horton_mapping
from qcp_objects.convention.multipolar_ordering import (
    CartesianComponentOrder,
    DEFAULT_ORDERING,
    OrderedCartesianModel,
    commute_cartesian_components,
    get_cartesian_degeneracies,
)
from qcp_objects.math_objects.multipoles import (
    num_elements_per_rank,
    orient_component_labels,
    translate_and_sum_cartesian_moments,
)
from qcp_objects.objects.polarisabilities.polarisability import polarizability_tensor


from .geometry import geometry_hidden
from .local_axis import local_axis_frame_constructor

from .polarisabilities.polarisability import Pairwise_Polarizabilities
from .polarisabilities.localised_polarisabilities import Localized_Distributed_Polarizabilities

from qcp_objects.objects.multipoles.molecular_multipole_moment import MolecularMultipoleMoments


# Include dependencies to other object e.g. multipoles
class geometry(geometry_hidden):
    @val_call
    def read_from_file(self,inp:file):
        if inp.endswith('.xyz'):
            kwargs=read_xyz_file(inp).make_geometry()
            kwargs.update({'units':{'LENGTH':'ANGSTROM'}})
            #self.units['LENGTH']='ANGSTROM'
        elif inp.endswith('.mom'):
            kwargs=DistributedMultipoleMoments(inp).return_geom().to_dict()
            kwargs.update({'units':{'LENGTH':kwargs['length_units']}})
            del kwargs['length_units']
        elif inp.endswith('.sdf'):
            self.units['LENGTH']='ANGSTROM'
            info_dict=read_sdf_file(inp)
        elif inp.endswith('.fchk'):
            kwargs=fchk_reader(inp).make_geometry()
            kwargs.update({'units':{'LENGTH':'BOHR'}})
        else:
            raise Exception(f"File format not handeled yet: {inp}")
        return kwargs



# Rank-l Stone Cartesian moments scale primitive traceless tensors by (2l-1)!! / l!.
_STONE_CARTESIAN_SCALE = (1, 1, 3 / 2, 5 / 2, 35 / 8, 63 / 8)


class convert_multipoles:
    """Convert between Stone spherical moments and ordered Cartesian components."""
    # Slow version for a quick one 
    def __init__(self, input_format=None, output_format=None):
        # implement test function
        pass
    @classmethod
    @lru_cache(maxsize=None)
    def _stone_transforms(cls, ordering):
        """Forward and reverse matrices with Cartesian axes in the requested order."""
        transforms = {}
        for rank, basis in enumerate(cls.get_mat_spherical_to_crt_stone(ordering=ordering)):
            # Project onto each orthogonal column and divide by its squared norm.
            weighted_transpose = basis.T @ get_cartesian_degeneracies(rank, ordering)
            squared_norms = (weighted_transpose * basis.T).sum(axis=1)
            projection = weighted_transpose / squared_norms[:, None]
            transforms[rank] = (basis, projection)
        return transforms

    @classmethod
    def _convert_rank(cls, rank, components, representation, ordering):
        """Convert moments of a single rank up to MAX_RANK, preserving their units.

        With spherical input ('S'), return packed Cartesian components in the
        given ordering. With Cartesian input ('C'), read that ordering and
        project onto the Stone spherical basis.

        Supply a vector of shape (n,) or column vectors of shape (..., n, k).
        For rank l, n is 2*l + 1 for spherical input and (l+1)*(l+2)//2 for
        packed Cartesian input. The output uses the same component axis.
        """
        if rank not in range(MAX_RANK + 1):
            raise ValueError(f'Stone conversions support ranks 0 through {MAX_RANK}, got {rank}')
        expected = num_elements_per_rank(rank, representation, symm=True)
        values = np.asarray(components)
        # For matrix inputs each column is a separate moment vector.
        component_count = values.shape[-2] if values.ndim >= 2 else values.size
        if values.ndim == 0 or component_count != expected:
            name = 'spherical' if representation == 'S' else 'packed Cartesian'
            raise ValueError(f'Rank {rank} requires {expected} {name} components per vector, got shape {values.shape}')
        basis, projection = cls._stone_transforms(CartesianComponentOrder(ordering))[rank]
        transform = basis if representation == 'S' else projection
        return transform @ values

    @classmethod
    def spherical_to_cartesian(cls, rank, components, *, ordering=DEFAULT_ORDERING):
        """Convert one rank to packed Stone Cartesian components in the same units."""
        return cls._convert_rank(rank, components, 'S', ordering)

    @classmethod
    def cartesian_to_spherical(cls, rank, components, *, ordering=DEFAULT_ORDERING):
        """Project one rank of packed Stone Cartesian components onto the spherical basis."""
        return cls._convert_rank(rank, components, 'C', ordering)

    def rotate_quick(self, array, *, ordering=DEFAULT_ORDERING):
        """Convert contiguous spherical ranks with the legacy length scaling."""
        _, ranges = self.get_min_rank(array)
        length_factor = conversion_factor(Unit.ANGSTROM, Unit.BOHR)
        result = []
        for rank, (start, stop) in enumerate(ranges):
            cartesian = self.spherical_to_cartesian(rank, array[start:stop], ordering=ordering)
            result.extend((cartesian * length_factor ** rank).tolist())
        return result

    def get_min_rank(self, array):
        levels=[ 2*n+1 for n in range(MAX_RANK + 1) ]
        lev_ind=[ sum(levels[:i+1]) for i,lev in enumerate(levels) ]
        ranges=[ (lev_ind[i],lev_ind[i+1]) for i in range(len(levels)-1)]
        ranges=[ (x[0],x[1]) for x in ranges]
        ranges=[ [0,1] ]+ranges
        found=False
        for i, lev in enumerate(lev_ind):
            if lev==len(array):
                found=True
                return i, ranges[:i+1]
        if not found:
            raise Exception(len(array), lev_ind)

    @classmethod
    def get_mat_sph_to_crt_stone(cls, *, ordering=DEFAULT_ORDERING):
        """Compatibility spelling for get_mat_spherical_to_crt_stone."""
        return cls.get_mat_spherical_to_crt_stone(ordering=ordering)

    @classmethod
    def get_mat_spherical_to_crt_stone(cls, *, ordering=DEFAULT_ORDERING):
        """ Provides Matrices to convert spherical representation to cartesian representation in stones definition for a given multipolar rank
        see Theory of Intermolecular Forces, Stone, Second Edition (2013), p.287
        Return a list of matrices, one for each supported rank.
        The ordering keyword selects the Cartesian rows. Columns use Stone spherical order.

        The transformtation is achieved by implementing the equations in previously mentioned book chapter.
        Spherical Moments are represented as vector indicating their order (as ordered on the previous pages)
        the cartesian moments are then expressed as vector describing the components, e.g. for qxx:
            q_xx = -1/2 q20  +  sqrt(3)/2 q22c
            q_xx = ( -1/2   0   0   sqrt(3)/2   0 ) dot (q20 q21c q21s q22c q22s)  # latter is the vector representation of observed multipoles 
        """

        def make_vector_for_index(index):
            """ Find i=index-2n+1 (n as large as possible)
            return vector ( #2(n+1)+1 )[i]
            Purpose is describing multipole levels as matrix rows (square matrix for every rank)"""
            # Size per level
            levels=[ 2*n+1 for n in range(MAX_RANK + 1) ]
            # End of every level
            lev_starts=[0]+[ sum(levels[:i+1]) for i,lev in enumerate(levels) ]

            index_lev=None
            for i, level_length in enumerate(levels):
                level_end   =lev_starts[i+1]
                level_start =lev_starts[i]
                if level_end>index: # If the level shatters the index, its contained
                    sub_index= index - (level_start)
                    assert sub_index>=0 and sub_index<level_length, f"Something wrong in this function"
                    index_lev= (sub_index , level_length)
                    break
            if isinstance(index_lev, type(None)):
                raise Exception(f"Did not find the represenation for {index_lev}")
            else:
                sub_index,level_length=index_lev
                represenation=np.zeros(level_length)
                represenation[sub_index]=1.
            return represenation

        # Transform to vector
        q00   = make_vector_for_index(0)
        #Dip
        q10   = make_vector_for_index(1)
        q11c  = make_vector_for_index(2)
        q11s  = make_vector_for_index(3)
        # Quad
        q20   = make_vector_for_index(4)
        q21c  = make_vector_for_index(5)
        q21s  = make_vector_for_index(6)
        q22c  = make_vector_for_index(7)
        q22s  = make_vector_for_index(8)
        q30   = make_vector_for_index(9)
        # Octo
        q31c  = make_vector_for_index(10)
        q31s  = make_vector_for_index(11)
        q32c  = make_vector_for_index(12)
        q32s  = make_vector_for_index(13)
        q33c  = make_vector_for_index(14)
        q33s  = make_vector_for_index(15)
        # Hexa
        q40   = make_vector_for_index(16)
        q41c  = make_vector_for_index(17)
        q41s  = make_vector_for_index(18)
        q42c  = make_vector_for_index(19)
        q42s  = make_vector_for_index(20)
        q43c  = make_vector_for_index(21)
        q43s  = make_vector_for_index(22)
        q44c  = make_vector_for_index(23)
        q44s  = make_vector_for_index(24)
        
        # Helper for better readability
        sq2  =np.sqrt(2.)
        sq3  =np.sqrt(3.)
        sq5  =np.sqrt(5.)
        sq8  =np.sqrt(8.)
        sq10 =np.sqrt(10.)
        sq12 =np.sqrt(12.)
        sq24 =np.sqrt(24.)
        sq35 =np.sqrt(35.)
        sq70 =np.sqrt(70.)

        # Dipoles
        x = q11c
        y = q11s
        z = q10
        # Quadrupoles
        xx = - 1/2   * q20   + sq3/2 * q22c
        yy = - 1/2   * q20   - sq3/2 * q22c
        zz =           q20
        xy =   sq3/2 * q22s
        xz =   sq3/2 * q21c
        yz =   sq3/2 * q21s
        # Octupoles
        xxx =   sq5/sq8  * q33c  -  sq3/sq8 * q31c
        xxy =   sq5/sq8  * q33s  -  1/sq24  * q31s
        xyy = - sq5/sq8  * q33c  -  1/sq24  * q31c
        yyy = - sq5/sq8  * q33s  -  sq3/sq8 * q31s
        xxz =   sq5/sq12 * q32c  -  1/2     * q30
        xyz =   sq5/sq12 * q32s
        yyz = - sq5/sq12 * q32c  -  1/2     * q30
        xzz =   sq2/sq3  * q31c
        yzz =   sq2/sq3  * q31s
        zzz =              q30
        ## # hexadecapoles
        xxxx =    3/8   * q40  -  sq5/4  * q42c + sq35/8*q44c
        xxxy =    1/8   * (  -sq5    * q42s  +  sq35 * q44s  )
        xxyy =    1/8   * q40   - sq35/8 * q44c
        xyyy =  - 1/8   * (  sq5     * q42s  +  sq35 * q44s  )
        yyyy =    3/8   * q40   + sq5/4*q42c + sq35/8*q44c
        xxxz =    1/16  * (  -3*sq10 * q41c  +  sq70 * q43c  )
        xxyz =    1/16  * (  -sq10   * q41s  +  sq70 * q43s  )
        xyyz =  - 1/16  * (  sq10    * q41c  +  sq70 * q43c  )
        yyyz =  - 1/16  * (  3*sq10  * q41s  +  sq70 * q43s  )
        xxzz =  - 1/2   * q40   +  sq5/4  * q42c
        xyzz =  sq5/4   * q42s
        yyzz =  - 1/2   * q40   -  sq5/4  * q42c
        xzzz =  sq5/sq8 * q41c
        yzzz =  sq5/sq8 * q41s
        zzzz =            q40

        monos=np.array([
            q00
        ])
        dipos=np.array([
            z, x, y,
        ])
        quads=np.array([ 
        xx, yy, zz, xy, xz, yz, 
        ])
        octos=np.array([
            xxx, xxy, xyy, yyy, xxz, 
            xyz, yyz, xzz, yzz, zzz,
        ])
        hexas=np.array([
            xxxx, xxxy, xxyy, xyyy, yyyy, 
            xxxz, xxyz, xyyz, yyyz, xxzz,
            xyzz, yyzz, xzzz, yzzz, zzzz,
        ])

        # Rank 5: each column is a regular solid harmonic in Cartesian monomials.
        # Expand (x+iy)^m r^(5-m) P5^(m)(z/r) using the m-th derivative
        # of P5 and Stone's phase (DLMF 14.7.8). Real/imaginary parts give
        # the cosine/sine columns. Divide each row by its permutation count
        # to obtain a single symmetric tensor component.
        labels = CartesianComponentOrder.STONE.labels(5)
        columns = []
        for m in range(6):
            coefficients = np.zeros(len(labels), dtype=complex)
            # P5(t) = (63 t^5 - 70 t^3 + 15 t)/8.
            for power, coefficient in ((5, 63/8), (3, -70/8), (1, 15/8)):
                if power < m:
                    continue
                derivative = coefficient * factorial(power) / factorial(power - m)
                # Each factor of r^2 contributes xx, yy or zz.
                for radial_axes in product(('xx', 'yy', 'zz'), repeat=(5 - power) // 2):
                    radial_label = ''.join(radial_axes) + 'z' * (power - m)
                    for y_count in range(m + 1):
                        label = ''.join(sorted(radial_label + 'x' * (m - y_count) + 'y' * y_count))
                        coefficients[labels.index(label)] += derivative * comb(m, y_count) * 1j ** y_count
            if m:
                coefficients *= np.sqrt(2 * factorial(5 - m) / factorial(5 + m))
                columns.extend((coefficients.real, coefficients.imag))
            else:
                columns.append(coefficients.real)
        weights = get_cartesian_degeneracies(5, CartesianComponentOrder.STONE).diagonal()
        rank_five = np.column_stack(columns) / weights[:, None]

        return [
            commute_cartesian_components(basis, rank, source=CartesianComponentOrder.STONE,
                                         target=ordering)
            for rank, basis in enumerate((monos, dipos, quads, octos, hexas, rank_five))
        ]


def custom_mtp_mom_file(filename, z_nums, mul_ar, coords=None, type='unspecified', *,
                        decimal_places: int | None = None, coordinate_decimal_places: int | None = None):
    """Write ORIENT site blocks, optionally fixing decimal places for coordinates and moments."""
    from qcp_global_utils.encoding_and_conversion.encoding import nuclear_charge_to_element_symbol

    ### Data Collection
    if coords is None or len(coords) != len(z_nums) or len(mul_ar) != len(z_nums):
        raise ValueError('Provide one coordinate and one set of moments per site')
    for name, places in [('decimal_places', decimal_places), ('coordinate_decimal_places', coordinate_decimal_places)]:
        if places is not None and (
            isinstance(places, bool) or not isinstance(places, (int, np.integer)) or places < 0
        ):
            raise ValueError(f'{name} must be a non-negative integer')

    written_ranks = set()
    counts = {}
    sites = []
    for atomic_number, xyz, site in zip(z_nums, coords, mul_ar):
        if not isinstance(site, dict):
            # Legacy callers supply all ranks as a single positional vector.
            levels = isqrt(len(site))
            if levels ** 2 != len(site):
                raise ValueError('Incomplete positional spherical moment vector')
            site = {l: site[l ** 2:(l + 1) ** 2] for l in range(levels)}
        if not site or any(rank not in range(MAX_RANK + 1) for rank in site):
            raise ValueError(f'Supply at least one rank between 0 and {MAX_RANK}')
        highest = max(site)
        written_ranks.update(site)
        labeled = len(site) != highest + 1
        symbol = nuclear_charge_to_element_symbol(atomic_number)
        counts[symbol] = counts.get(symbol, 0) + 1
        site_label = f'{symbol}{counts[symbol]:03d}'
        sites.append((symbol, site_label, xyz, site, highest, labeled))

    ### CREATING FORMATTING RULES
    if coordinate_decimal_places is None:
        coordinate_decimal_places = decimal_places

    def default_formats(highest, labeled):
        # Keep all GDMA digits in rank-five files and legacy formatting for lower ranks.
        if highest == 5:
            return '.17g', '.17g'
        return '14.8f', '.6f' if labeled else '10.6f'

    def integer_part_width(values, places):
        # Measure after rounding, since e.g. 9.999 can become 10.00.
        return max((len(f'{value:.{places}f}'.partition('.')[0]) for value in values), default=0)

    label_width = integer_width = 0
    if coordinate_decimal_places is not None:
        for _, site_label, xyz, site, _, labeled in sites:
            label_width = max(label_width, len(site_label))
            integer_width = max(integer_width, integer_part_width(xyz, coordinate_decimal_places))
            if decimal_places is None:
                continue
            for rank, values in site.items():
                integer_width = max(integer_width, integer_part_width(values, decimal_places))
                if labeled:
                    label_width = max(label_width, max(map(len, orient_component_labels(rank))) + 2)

    def format_values(values, places, default_format):
        if places is None:
            return ' '.join(format(value, default_format) for value in values)

        # Only nonzero precision needs space for a decimal point.
        max_places = max(coordinate_decimal_places or 0, decimal_places or 0)
        fraction = places + int(places > 0)
        column_fraction = max_places + int(max_places > 0)
        width = integer_width + fraction
        separator = ' ' * (1 + column_fraction - fraction)
        return separator.join(f'{value:{width}.{places}f}' for value in values)

    moment_label_width = label_width if decimal_places is not None else 0
    indent = ' ' * (moment_label_width + 1) if decimal_places is not None else ''

    ### WRITING LINES
    lines = []
    for symbol, site_label, xyz, site, highest, labeled in sites:
        position_format, value_format = default_formats(highest, labeled)
        position = format_values(xyz, coordinate_decimal_places, position_format)
        lines.append(f'{site_label:<{label_width}} {position}   Type {symbol}  Rank {highest}')
        for rank, values in sorted(site.items()):
            labels = orient_component_labels(rank)
            if len(values) != len(labels):
                raise ValueError(f'Rank {rank} requires {len(labels)} spherical components')
            if labeled:
                for label, value in zip(labels, values):
                    prefix = f'{label} ='
                    moment = format_values([value], decimal_places, value_format)
                    lines.append(f'{prefix:<{moment_label_width}} {moment}')
            else:
                lines.append(indent + format_values(values, decimal_places, value_format))
        lines.append('')

    ### WRITING FILE
    with open(filename, 'w', encoding='utf-8') as stream:
        stream.write(f'! Multipole moments for {filename}\n')
        if str(type).strip().upper() in ('BS-ISA', 'GDMA'):
            stream.write(f'! Based on DF-type: {type}\n')
        if coordinate_decimal_places != decimal_places:
            stream.write(f'! Coordinates use fixed-point notation with {coordinate_decimal_places} decimal places.\n')
        if decimal_places is not None:
            fields = 'coordinates and moments' if coordinate_decimal_places == decimal_places else 'moments'
            example = format(0.00001234, f'.{decimal_places}f')
            stream.write(f'! For readability, {fields} use fixed-point notation '
                         f'with {decimal_places} decimal places (e.g. {example}).\n')
        stream.write('! Cartesian site coordinates (x, y, z) in bohr.\n')
        stream.write('! Stone real spherical moments in atomic units (e * bohr^l for rank l).\n')
        for rank in sorted(written_ranks):
            stream.write(f"! Rank {rank} component order: {' '.join(orient_component_labels(rank))}\n")
        stream.write('\n')
        stream.write('\n'.join(lines) + '\n')


class multipoles_data(OrderedCartesianModel):
    """Site moments in Stone's convention, in atomic units for either representation.

    Each site maps rank tags (mon, dip, qad, oct, hxd, 32p by default) to components.
    The ordering field specifies the packing of both Cartesian input and output.
    The spherical view keeps the traceless part of symmetric Cartesian moments.
    """

    atom_types: List[str|int]
    atom_coordinates: mynpar
    tag_to_rank: Dict[int, str] = Field(default_factory=lambda: read_mom_file.tag_to_rank.copy())
    output_file: str | None = None
    input_file: str | None = None
    length_units: LengthUnit = 'BOHR'
    _spherical_moments: List[Dict[str, np.ndarray]] | None = PrivateAttr(default=None)
    _cartesian_moments: List[Dict[str, np.ndarray]] | None = PrivateAttr(default=None)
    _input_is_cartesian: bool = PrivateAttr(default=False)

    def __init__(self, *, spherical_moments=None, cartesian_moments=None, site_dmp_di=None, **data):
        super().__init__(**data)
        if sum(value is not None for value in (spherical_moments, cartesian_moments, site_dmp_di)) != 1:
            raise ValueError('Provide exactly one of spherical_moments, cartesian_moments, or site_dmp_di')
        is_cartesian = cartesian_moments is not None
        moments = cartesian_moments if is_cartesian else spherical_moments
        if moments is None:
            moments = site_dmp_di

        if not self.atom_types or self.atom_coordinates.shape != (len(self.atom_types), 3):
            raise ValueError('Provide one three-dimensional coordinate per site')
        if not np.isfinite(self.atom_coordinates).all():
            raise ValueError('Site coordinates must be finite')
        if len(moments) != len(self.atom_types):
            raise ValueError('Provide one moment mapping per site')
        ranks = {tag: rank for rank, tag in self.tag_to_rank.items()}
        if len(ranks) != len(self.tag_to_rank) or any(rank not in range(MAX_RANK + 1) for rank in ranks.values()):
            raise ValueError(f'Rank tags must be unique and map to ranks 0 through {MAX_RANK}')
        normalized = []
        for index, site in enumerate(moments):
            if not isinstance(site, dict) or not site or site.keys() - ranks.keys():
                raise ValueError(f'Site {index} must contain moments keyed by known rank tags')
            components = {}
            for tag in sorted(site, key=ranks.__getitem__):
                rank = ranks[tag]
                count = num_elements_per_rank(rank, 'C' if is_cartesian else 'S', symm=True)
                values = np.array(site[tag], dtype=float, copy=True)
                if values.shape != (count,):
                    raise ValueError(f'Site {index}, rank {rank} requires {count} components, got shape {values.shape}')
                if not np.isfinite(values).all():
                    raise ValueError(f'Site {index}, rank {rank} contains non-finite components')
                values.setflags(write=False)
                components[tag] = values
            normalized.append(components)
        if is_cartesian:
            self._input_is_cartesian = True
            self._cartesian_moments = normalized
        else:
            self._spherical_moments = normalized

    def _convert_moments(self, moments, convert_rank):
        ranks = {tag: rank for rank, tag in self.tag_to_rank.items()}
        converted = []
        for site in moments:
            components = {}
            for tag, values in site.items():
                result = convert_rank(ranks[tag], values, ordering=self.ordering)
                result.setflags(write=False)
                components[tag] = result
            converted.append(components)
        return converted

    @property
    def spherical_moments(self):
        """Stone spherical components for each site, computed on first access."""
        if self._spherical_moments is None:
            self._spherical_moments = self._convert_moments(self._cartesian_moments, convert_multipoles.cartesian_to_spherical)
        return [site.copy() for site in self._spherical_moments]

    @property
    def cartesian_moments(self):
        """Packed symmetric Cartesian components for each site, computed on first access."""
        if self._cartesian_moments is None:
            self._cartesian_moments = self._convert_moments(self._spherical_moments, convert_multipoles.spherical_to_cartesian)
        return [site.copy() for site in self._cartesian_moments]

    @property
    def site_dmp_di(self):
        """Compatibility access to the spherical moments."""
        return self.spherical_moments

    @model_serializer(mode='wrap')
    def _serialize_moments(self, handler, info):
        data = handler(self)
        if self._input_is_cartesian:
            key, moments = 'cartesian_moments', self._cartesian_moments
        else:
            key, moments = 'site_dmp_di', self._spherical_moments
        if (info.include is None or key in info.include) and (info.exclude is None or key not in info.exclude):
            data[key] = [{tag: values.tolist() for tag, values in site.items()} for site in moments]
        return data

    @property
    def ranks_list(self):
        ranks = {tag: rank for rank, tag in self.tag_to_rank.items()}
        moments = self._spherical_moments if self._spherical_moments is not None else self._cartesian_moments
        return [[ranks[tag] for tag in site] for site in moments]

    @property
    def max_rank(self):
        """Return the highest multipole rank present at any site."""
        return max(max(ranks) for ranks in self.ranks_list)

class DistributedMultipoleMoments(multipoles_data):
    @classmethod
    def from_horton_output(cls, data):
        """Read site-centered Stone spherical components from a HORTON multipoles mapping or file."""
        data = read_horton_mapping(data)
        lmax = data['lmax']
        if isinstance(lmax, bool) or not isinstance(lmax, (int, np.integer)) or not 0 <= lmax <= MAX_RANK:
            raise ValueError(f'lmax must be an integer between 0 and {MAX_RANK}')
        convention = data.get('convention', {})
        if convention.get('coordinates', 'Cartesian xyz in bohr') != 'Cartesian xyz in bohr':
            raise ValueError('Expected Cartesian site coordinates in bohr')
        atom_types, coordinates, moments = [], [], []
        for site in data['sites']:
            values = np.asarray(site['spherical'], dtype=float)
            if values.shape != ((lmax + 1) ** 2,):
                raise ValueError(f'Expected {(lmax + 1) ** 2} spherical components through rank {lmax}')
            atom_types.append(site['element'] if 'element' in site else site['atomic_number'])
            coordinates.append(site['coordinates'])
            moments.append({read_mom_file.tag_to_rank[rank]: values[rank ** 2:(rank + 1) ** 2]
                            for rank in range(lmax + 1)})
        return cls(atom_types=atom_types, atom_coordinates=coordinates, spherical_moments=moments, length_units='BOHR')

    @val_call
    def get_total_moments(
        self, center: Coordinate = (0, 0, 0), *,
        center_units: LengthUnit | None = None, max_rank=None, keep_traces: bool = False,
    ) -> MolecularMultipoleMoments:
        """Return molecular moments about center in the input Stone representation.

        Center coordinates are in center_units, which may be omitted at the
        origin. The result stores the center in bohr and uses the site's
        Cartesian component ordering.

        By default, include ranks zero through the smallest per-site
        maximum rank, inclusive. An explicit max_rank is
        inclusive (0 through MAX_RANK). This computes the moments of the supplied
        distribution. Each site must supply every rank between its lowest
        and highest supplied ranks. Moments outside that span count as zero.
        Lower-rank site moments can still contribute to higher output ranks.

        For Cartesian input, keep_traces=True retains supplied traces and
        those generated by translation. Both input and output use the same
        rank scaling (2l-1)!! / l! relative to primitive Cartesian moments.
        Intrinsic traces already discarded at a site cannot be recovered.
        ORIENT export projects the result onto spherical components.
        """
        if keep_traces and not self._input_is_cartesian:
            raise ValueError("keep_traces requires Cartesian input because spherical components omit traces")
        center = np.asarray(center, dtype=float)
        if center_units is None:
            if np.any(center != 0):
                raise ValueError(f"A nonzero center requires explicit center_units. Choose from {', '.join(allowed_length_units)}.")
        else:
            center = center * conversion_factor(center_units, Unit.BOHR)
        ranks_by_site = self.ranks_list
        for site_index, site_ranks in enumerate(ranks_by_site):
            missing = sorted(set(range(min(site_ranks), max(site_ranks) + 1)).difference(site_ranks))
            if missing:
                raise ValueError(f'Site {site_index} has ranks {site_ranks} with missing intermediate ranks {missing}')
        if max_rank is None:
            max_rank = min(max(site_ranks) for site_ranks in ranks_by_site)

        site_centers = self.atom_coordinates * conversion_factor(self.length_units, Unit.BOHR)
        rank_by_tag = {tag: rank for rank, tag in self.tag_to_rank.items()}

        # A Stone Cartesian rank-l tensor is the symmetric traceless part of
        # the primitive tensor times (2l-1)!! / l!, with scale 1 at l = 0.
        # Dividing by this factor gives a primitive representative. Any lost
        # trace would add a term containing a Kronecker delta, which still
        # contains a delta after translation and vanishes in the final
        # traceless projection. See PAMoC Eqs. (7.9)–(7.12), linked in the helper.
        scale = _STONE_CARTESIAN_SCALE
        local_moments = []
        for site in self.cartesian_moments:
            local_moments.append({
                rank_by_tag[tag]: values / scale[rank_by_tag[tag]]
                for tag, values in site.items()
            })
        totals = translate_and_sum_cartesian_moments(
            site_centers, local_moments, center, max_rank=max_rank, ordering=self.ordering,
        )

        # The existing Stone basis round-trip projects onto the traceless
        # subspace and packs the result in the declared Cartesian order.
        components = []
        for rank, primitive in totals.items():
            cartesian = scale[rank] * primitive
            if keep_traces:
                components.extend(cartesian)
                continue
            spherical = convert_multipoles.cartesian_to_spherical(rank, cartesian, ordering=self.ordering)
            if self._input_is_cartesian:
                components.extend(convert_multipoles.spherical_to_cartesian(rank, spherical, ordering=self.ordering))
            else:
                components.extend(spherical)
        return MolecularMultipoleMoments(
            ranks=list(totals), tensor_elements=components, representation='C' if self._input_is_cartesian else 'S',
            symmetrized=True, ordering=self.ordering, expansion_center=tuple(center),
        )

    def write_orient_moment_file(self, output_file='mom_dummy.mom', *, decimal_places: int | None = None,
                                coordinate_decimal_places: int | None = None, df_type: str = 'unspecified'):
        """Write Stone spherical moments and bohr coordinates.

        decimal_places applies to both unless coordinate_decimal_places overrides positions.
        BS-ISA and GDMA exports include df_type in the header.
        """
        ranks = {tag: rank for rank, tag in self.tag_to_rank.items()}
        moments = [{ranks[tag]: values for tag, values in site.items()}
                   for site in self.spherical_moments]
        atomic_numbers = [element_symbol_to_nuclear_charge(site) if isinstance(site, str) else site
                          for site in self.atom_types]
        coordinates = self.atom_coordinates * conversion_factor(self.length_units, Unit.BOHR)
        custom_mtp_mom_file(output_file, atomic_numbers, moments, coordinates, type=df_type, decimal_places=decimal_places,
                            coordinate_decimal_places=coordinate_decimal_places)
        return output_file

    def flatten_moment(self,mom):
        if isinstance(mom, dict):
            new_mom=[]
            for k in mom.keys():
                new_mom+=[ float(x) for x in list(mom[k]) ]
        else:
            raise Exception(f"Unkown type")
        return new_mom
    def __init__(self, inp_fi=None, **data):
        """Load a .mom or JSON file, or accept the base model's keyword data."""
        if inp_fi is None:
            super().__init__(**data)
            return
        inp_fi = os.fspath(inp_fi)
        extension = os.path.splitext(inp_fi)[1].lower()
        if data and (extension != '.mom' or data.keys() != {'ordering'}):
            raise ValueError('Only ordering may be supplied alongside a spherical .mom file')
        if extension == '.mom':
            raw = read_mom_file(inp_fi)
            data.update(atom_types=raw.atom_types, atom_coordinates=raw.atom_coordinates,
                        spherical_moments=raw.site_dmp_di, tag_to_rank=raw.tag_to_rank)
        elif extension == '.json':
            with open(inp_fi, encoding='utf-8') as stream:
                data = json.load(stream)
            if not isinstance(data, dict):
                raise ValueError('The JSON moment file must contain an object')
        else:
            raise ValueError(f'Expected a .mom or .json file, got {inp_fi}')
        data['input_file'] = inp_fi
        super().__init__(**data)

    def return_geom(self, connectivity=False):
        geom=geometry(atom_types=self.atom_types, coordinates=self.atom_coordinates, length_units=self.length_units)
        if connectivity:
            geom.connec()
        return geom
    @validate_call
    def which_ranks_evaluate(self,lmax: int | None = None,ranks =None ) -> List[int]:
        """ Determine list of ranks that will be evaluated """
        do_ranks=[]

        if lmax is not None and ranks is not None:
            raise ValueError('Provide either lmax or ranks')
        # If nothing provided go with the following
        if lmax is None and ranks is None:
            do_ranks=self.ranks_list
        if lmax is not None:
            ranks = f'max{lmax}'
        if ranks is not None:
            if isinstance(ranks, str):
                if bool(re.fullmatch(r"max[0-9]*",ranks)):
                    max_rank=int(ranks.replace('max',''))
                    do_ranks=[ [x for x in y if x<=max_rank] for y in self.ranks_list
                              ]
                elif ranks in [ 'all' , 'all_available' ]:
                    do_ranks=copy.deepcopy(self.ranks_list)
                else: raise Exception(f"Provided key ranks=\'{ranks}\', which is unkown")
            elif isinstance(ranks, (list, np.ndarray)):
                do_ranks=[]
                for the_set in self.ranks_list:
                    if not all([x in the_set for x in ranks]):
                        print(f"Warning: requested ranks ({ranks}) are not supported by available ranks ({the_set})")
                    do_ranks.append([x for x in the_set if x in ranks])
            else:
                raise Exception(f"Unkown type for ranks: {ranks}")

        # 
        from itertools import chain
        all_ranks=sorted(list(set( list(chain(*do_ranks)) )))
        ranks_to_sites={}
        for rank in all_ranks:
            ranks_to_sites.update({rank: [k for k,v in enumerate(do_ranks) if rank in v]})

        return ranks_to_sites, do_ranks
    @validate_call
    def eval_on_grid(self, grid=None, onam=None, laf=None, lmax=None, ranks =None, change_at_cor=True, print_ranks=True):
        """Evaluate the ESP from each site's Stone spherical moments."""
        # Check the grid
        if type(grid)==type(None):
            raise Exception(f"You have to provide a grid!")
        elif isinstance(grid, molecular_isodensity_grid):
            pass
        elif type(grid)==str:
            if os.path.isfile(grid):
                grid=molecular_isodensity_grid(grid)
            else:
                raise Exception(f"Passed string but is not valid file {grid}")
        else:
            raise Exception(f" Cannot handle type of grid :\n {type(grid)}")
        
        ranks_to_sites, ranks_to_do=self.which_ranks_evaluate(lmax=lmax, ranks=ranks)

        eval_points = grid.vertices * conversion_factor(grid.length_units, Unit.BOHR)
        coordinates = self.atom_coordinates * conversion_factor(self.length_units, Unit.BOHR)
        energy_factor = conversion_factor(Unit.HARTREE, Unit.KJ_MOL)
        moments = self.spherical_moments
        
        mol_esp={} # list of every atomic contribution to grid
        for r, site_mask in ranks_to_sites.items():
            rk_tag=self.tag_to_rank[r]
            at_map=[]
            for index in site_mask:
                coor, mom = coordinates[index], moments[index]
                if rk_tag in mom.keys():
                    mom_cmp=mom[rk_tag]
                    vectors=eval_points-coor
                    T_mat=self.get_T_matrix(vectors,rank=r)
                    if mom_cmp.shape!=T_mat[:,0].shape:
                        raise Exception(F"Uneqal first dimension between moments and T matrix")

                    new_scalars = energy_factor * np.matmul(mom_cmp, T_mat)
                    #new_map=grid.provide_scalars( new_scalars)
                    at_map.append(new_scalars)
                else:
                    raise Exception(f"Rank \'{rk_tag}\' not in {mom}")
            total_scalars=sum(at_map)
            total_map=grid.provide_scalars(total_scalars, energy_units='kj/mol')
            total_map.gen_statistical_indicators()
            mol_esp.update({rk_tag : total_map})
        total_esp=np.sum(np.array([x.scalars for x in mol_esp.values()]), axis=0)
        total_map=grid.provide_scalars(total_esp, energy_units='kj/mol')
        total_map.gen_statistical_indicators()
        return total_map, mol_esp
    def get_T_matrix(self, vectors, rank=None,  plus_facs=True):
        f"""
        Produce T matrix in spherical tensor representation according to Stone's convention.
        See Appendix E, p. 285 in Stone's Intermolecular Interaction book.
        Then multiplies by  r^(-1-k) * (Q^k*E^k)*r^(-k)      
        ( factorial and prefactor are accounted for in spherical harmonics expansion)
        """
        x,y,z=[ vectors[:,i] for i in range(3) ]
        r=np.sqrt( x**2 + y**2 + z**2 )
        if type(rank)==type(None):
            raise Exception(f"Cannot proces rank {rank}")
        elif rank in [0,'mon']:
            T_matrix= np.array( [ np.ones(x.size)  ])
        elif rank==1:
            T_matrix=np.array( [ z, x, y])
        elif rank==2:
            q20  = 1./2.         * (3.*z**2 - r**2)
            q21c = np.sqrt(3.)    * x*z
            q21s = np.sqrt(3.)    * y*z
            q22c = np.sqrt(3.)/2. * ( x**2 - y**2)
            q22s = np.sqrt(3.)    * x*y
            T_matrix=np.array( [ q20,q21c,q21s,q22c,q22s ])
        elif rank==3:
            q30     = 1./2.                 * (5.*z**3 -3.*z*r**2)
            q31c    = np.sqrt(6.)/4.        * (5.*x*z*z - x*r**2)
            q31s    = np.sqrt(6.)/4.        * (5.*y*z*z - y*r**2)
            q32c    = np.sqrt(15)/2.        * ( x*x*z-y*y*z ) 
            q32s    = np.sqrt(15)           * x*y*z
            q33c    = np.sqrt(10.)/4.       * (x**3 - 3.*x*y*y)
            q33s    = np.sqrt(10.)/4.       * (3.*x*x*y - y**3)
            T_matrix=np.array( [q30,q31c, q31s, q32c, q32s, q33c, q33s ])
        elif rank==4:
            q40     = 1./8.                 * (35.*z**4 - 30.*z**2*r**2 +3.*r**4 )
            q41c    = np.sqrt(10.)/4.       * (7.*x*z*z*z - 3.*x*z *r**2)
            q41s    = np.sqrt(10.)/4.       * (7.*y*z*z*z - 3.*y*z *r**2)
            q42c    = np.sqrt(5.)/4.        * (7.*z**2 - r**2) * (x**2 - y**2 )
            q42s    = np.sqrt(5.)/2.        * (7.*z**2 - r**2) * ( x*y )
            q43c    = np.sqrt(70.)/4.       * x*z *  (x**2 - 3.*y**2)
            q43s    = np.sqrt(70.)/4.       * y*z *  (3.*x**2 - y**2)
            q44c    = np.sqrt(35.)/8.       * (x**4 - 6.*x*x*y*y + y**4)
            q44s    = np.sqrt(35.)/2.       * (x*x*x*y - x*y*y*y)
            T_matrix=np.array( [ q40 , q41c, q41s, q42c, q42s, q43c, q43s, q44c, q44s, ])
        elif rank == 5:
            # Project the point's Cartesian monomials onto regular solid harmonics.
            monomials = np.array([vectors[:, ['xyz'.index(axis) for axis in label]].prod(axis=1)
                                  for label in DEFAULT_ORDERING.labels(rank)])
            T_matrix = convert_multipoles.cartesian_to_spherical(rank, _STONE_CARTESIAN_SCALE[rank] * monomials)
        else:
            raise Exception(f"Rank \'{rank}\' not yet implemented")

        if plus_facs:
            # r^(-1-2*k)
            div=np.sqrt(np.array([ x**2+y**2+z**2 ]))**(-1-2*rank)
            T_matrix*=div #(-1.)**(rank) * div
            
        return T_matrix
    def to_dict(self):
        moments_per_site = self.spherical_moments
        moment_type='spherical'
        convention='stone'
        atom_types=self.atom_types
        coordinates=np.array(self.atom_coordinates).tolist()
        ranks=self.ranks_list

        return {
                'moments':[ self.flatten_moment(mom) for mom in moments_per_site],
            'moment_type':moment_type,
            'convention':convention,
            'ranks':ranks,
            'atom_types':atom_types,
            'coordinates': coordinates,
        }
    @property
    def get_moments(self):
        """Return flattened Cartesian moments with the legacy rank-dependent scaling."""
        ranks = {tag: rank for rank, tag in self.tag_to_rank.items()}
        length_factor = conversion_factor(Unit.ANGSTROM, Unit.BOHR)
        return [
            [float(value) * length_factor ** ranks[tag]
             for tag, components in site.items() for value in components]
            for site in self.cartesian_moments
        ]


multipoles = DistributedMultipoleMoments
