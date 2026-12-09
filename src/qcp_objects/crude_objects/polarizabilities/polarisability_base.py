from ...objects.polarisabilities import *
from . import *

from qcp_objects.convention.multipolar_ordering import CartesianComponentOrder, DEFAULT_ORDERING, OrderedCartesianModel
from qcp_objects.math_objects.multipoles import num_elements_per_rank
from itertools import product

from qcp_objects.math_objects import allowed_representation
from qcp_objects.math_objects.multipoles import key_mapper, symmetrize_tensor


class polarizability_single(myBaseModel):
    """
    single moment like dipole quadrupole, etc.
    """
    matrix: np.ndarray # where the values are stored
    # what if perturbation is not traceless (I will need matrix applied before)
class polarizability_single(polarizability_single):
    def traceless(self) -> polarizability_single:

        # make matrix traceless (in case not dipolar)
        mat=self.matrix
        ndim=len(mat.shape)
        if ndim==1:
            new_mat=mat
        elif ndim==2:
            if mat.shape[0]==1:
                new_mat=mat
            elif mat.shape[0]==mat.shape[1]:
                new_mat=mat - np.eye(mat.shape[0]) * np.trace(mat)/3
            else: raise Exception()
        
        # create new instance with updated matrix
        data=self.model_dump()
        data['matrix']=mat
        return polarizability_tensor(**data)

    def model_dump(self) -> dict:
        data=self.model_dump(exclude=['matrix'])
        data.update(matrix=self.matrix.tolist())
        return data
            



# v0.1.04 added direct provision of AC shift

class polarizability_tensor(OrderedCartesianModel):
    """
    Representation: Either list specifying each rank or string indicating all ranks
    PHYSICAL MEANING: Matrix of Induced mutlipole elements for external multipolar field elements
    """
    # plain array with all matrix elements
    tensor_elements: List[float] # plain elements

    # Formatting
    induced_ranks : List[int]
    induced_representation: allowed_representation
    field_ranks : List[int]
    field_representation: allowed_representation
    symmetrized : bool=True

    number_of_elements: int|None=None # for conveneince

@val_call
def polarizabilities_from_dict(
    inp:Dict[str,float], symmetrize=True, ordering: CartesianComponentOrder = DEFAULT_ORDERING
) -> dict:


    """Pack labeled induced@field components along two independent Cartesian axes."""
    components = {}
    for label, value in inp.items():
        if not re.fullmatch(r'(?:[xyz]+|0)@(?:[xyz]+|0)', label):
            raise ValueError(f'Expected an induced@field Cartesian component, got {label!r}')
        induced, field = label.split('@')
        components[induced, field] = value

    if symmetrize:
        # Average field permutations for each induced label, then induced permutations
        # for each field label. This also checks symmetry on each axis independently.
        for _ in range(2):
            by_label = {}
            for (outer, inner), value in components.items():
                by_label.setdefault(outer, {})[inner] = value
            components = {(inner, outer): value for outer, group in by_label.items()
                          for inner, value in symmetrize_tensor(group).items()}

    def axis_indices(axis):
        ranks = sorted({len(key_mapper(pair[axis])) for pair in components})
        labels = []
        for rank in ranks:
            if symmetrize:
                labels.extend(ordering.labels(rank))
            else:
                labels.extend(''.join(axes) or '0' for axes in product('xyz', repeat=rank))
        return ranks, {label: i for i, label in enumerate(labels)}

    induced_ranks, rows = axis_indices(0)
    field_ranks, columns = axis_indices(1)
    matrix = np.zeros((len(rows), len(columns)))
    for (induced, field), value in components.items():
        matrix[rows[induced], columns[field]] = value

    return dict(tensor_elements=matrix.ravel().tolist(), ordering=ordering, symmetrized=symmetrize,
                induced_ranks=induced_ranks, induced_representation='C',
                field_ranks=field_ranks, field_representation='C')


class polarizability_tensor(polarizability_tensor):
    def __init__(self, *args,**kwargs):
        if len(args)==1:
            if isinstance(args[0],dict):
                kwargs = polarizabilities_from_dict(args[0], **kwargs)
        elif len(args)>0:
            raise Exception(f"More than 1 positional argument!")

        super().__init__(**kwargs)
        self.number_of_elements=int(np.sum( np.array(kwargs['tensor_elements']).reshape(-1).size ))
    def elements_per_rank(self,representation, rank,symm):
        return num_elements_per_rank(rank, rep=representation, symm=symm)
    def representation_vector_length(self,representation, ranks, symm):
        return int(np.sum([ self.elements_per_rank(representation, n, symm) for n in ranks ]))

    @property
    @val_call
    def expected_shape(self) -> Tuple[int,int]:
        induced_length, field_length=[
            self.representation_vector_length(rep, rank, self.symmetrized)
            for rep,rank in [
                (self.induced_representation, self.induced_ranks) , (self.field_representation, self.field_ranks)
            ]
        ]
        return (induced_length, field_length)


    @property
    def matrix(self):
        induced_length, field_length=self.expected_shape
        return np.array(self.tensor_elements).reshape(induced_length, field_length)

    def check_validity(self)->bool:
        """ Check that the number of elements is consistent with ranks and representations """
        expected_shape=self.expected_shape
        expected_elements= expected_shape[0]*expected_shape[1]
        if expected_elements!=self.number_of_elements:
            raise Exception(f"Inconsistent number of elements: Expected {expected_elements} but got {self.number_of_elements}")
        return True
    def make_traceless(self):
        # go over blocks
        if self.induced_representation == 'S':
            return self.model_copy(deep=True)
        mat=self.matrix
        for j in range(mat.shape[1]):
            vec=mat[:,j]
            start=0
            for r in self.induced_ranks:
                length=self.representation_vector_length(self.induced_representation, [r], self.symmetrized)
                if r<2:
                    pass
                elif r==2:
                    if self.symmetrized:
                        labels = self.ordering.labels(2)
                        indices = [labels.index(axis * 2) for axis in 'xyz']
                    else:
                        indices = [0, 4, 8]
                    trace=np.sum([vec[ind+start] for ind in indices])
                    for ind in indices:
                        vec[ind+start]-=trace/3
                elif r==3:
                    warn("Traceless for rank 3 skipped for now")
                elif r==4:
                    warn("Traceless for rank 4 skipped for now")
                else:
                    raise NotImplementedError(f"Traceless for rank {r} not implemented yet")
                start+=length
            mat[:,j]=vec

        mod=self.model_dump()
        mod.update(tensor_elements=mat.reshape(-1).tolist())
        return polarizability_tensor( **mod)

    
class list_of_polarizability_tensors(myBaseModel):
    ordering: CartesianComponentOrder | List[CartesianComponentOrder] = DEFAULT_ORDERING
    symmetrized: bool | List[bool] = True
    tensor_elements: List[List[float]]

    induced_ranks : List[List[int]]
    induced_representation: List[allowed_representation]|allowed_representation
    field_ranks : List[List[int]]
    field_representation: List[allowed_representation]|allowed_representation
    freqsq: List[float]|None=None

    number_of_elements: int|None=None# for conveneince
    @property
    def available_frequencies(self):
        return sorted(list(self.freqsq), reverse=True)
    @val_call
    def filter_freqsq(self, filter_values: float | List[float]):
        if not isinstance(filter_values, list): filter_values=[ filter_values]
        missing = set(filter_values) - set(self.available_frequencies)
        if missing:
            raise ValueError(f'Unavailable frequencies: {sorted(missing)}')
        indices = [i for i, freq in enumerate(self.freqsq) if freq in filter_values]
        data = self.model_dump(exclude={'number_of_elements'})
        for key, values in data.items():
            if isinstance(values, list):
                data[key] = [values[i] for i in indices]
        return type(self)(**data)

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.number_of_elements = sum(len(elements) for elements in self.tensor_elements)
        for key in ('induced_representation', 'field_representation', 'ordering', 'symmetrized'):
            values = getattr(self, key)
            if isinstance(values, list):
                if len(values) != len(self.tensor_elements):
                    raise ValueError(f'Expected one {key} per tensor')
                if len(set(values)) == 1:
                    setattr(self, key, values[0])

    @classmethod
    @val_call
    def from_list(cls, tensors: List[polarizability_tensor], **kwargs):
        if not tensors:
            raise ValueError("No polarizability_tensor objects provided.")
        # Collect all fields except number_of_elements
        keys = [k for k in polarizability_tensor.model_fields if k != 'number_of_elements']
        data = {k: [] for k in keys}
        for t in tensors:
            for k in keys:
                data[k].append(getattr(t, k))
        # Handle representation fields: flatten if all are the same
        for k in ['induced_representation', 'field_representation']:
            if k in data and len(set(data[k])) == 1:
                data[k] = data[k][0]

        for k,v in data.items():
            assert k not in kwargs.keys(), f"Found key {k} both in provided tensors and kwargs"

        return cls(**data,**kwargs)
    @val_call
    def split_to_centers(self) -> List[polarizability_tensor]:
        """ Split into a list of tensors each describing a site"""
        keys=[ k for k in polarizability_tensor.model_fields if k not in ['number_of_elements'] ]
        data=self.model_dump(include=keys)
        length=len(self.tensor_elements)
        for key in ('induced_representation', 'field_representation', 'ordering', 'symmetrized'):
            if not isinstance(data[key], list):
                data[key] = [data[key]] * length

        centers=[]
        for i in range(length):
            centers+= [ polarizability_tensor(**dict( (k,data[k][i]) for k in keys)) ]
        return centers



