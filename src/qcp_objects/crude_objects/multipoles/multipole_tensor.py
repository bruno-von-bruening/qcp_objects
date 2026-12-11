import warnings

from . import *
from qcp_objects.config import MAX_RANK
from qcp_objects.math_objects import allowed_representation
from qcp_objects.convention.multipolar_ordering import CartesianComponentOrder, DEFAULT_ORDERING, OrderedCartesianModel
from qcp_objects.math_objects.multipoles import num_elements_per_rank
from qcp_objects.math_objects.multipoles import key_mapper, symmetrize_tensor

class multipoles_base(OrderedCartesianModel):
    """ Delivers a single tensor of given rank"""

    rank: int
    tensor_elements: List[float]
    symmetrized: bool = False
    representation: allowed_representation

    def get_shape(self, rank, symm:bool|None=None):
        if symm is None:
            symm=self.symmetrized
        
        if symm or self.representation == 'S':
            return [num_elements_per_rank(rank, self.representation, symm=True)]
        return [3] * rank

    @property
    def matrix(self):
        return np.array(self.tensor_elements).reshape( self.get_shape(self.rank) )



    @val_call
    def from_dict(self, di: Dict[str, float], symm: bool = False, ordering=None):
        """ Assumes a dict with """
        r = {len(key_mapper(k)) for k in di}
        assert len(r)==1, f"from_dict only works for single rank multipole tensors got ranks {r}:\n{di.keys()}"
        rank = r.pop()
        
        order = self.ordering if ordering is None else CartesianComponentOrder(ordering)
        if symm:
            di=symmetrize_tensor(di)
            labels = order.labels(rank)
            mat = np.zeros(len(labels))
            for label, value in di.items():
                mat[labels.index(label)] = value
        else:
            mat=np.zeros([3] * rank)
            for k,v in di.items():
                idx=key_mapper(k)
                mat[tuple(idx)]=v
        mat=mat.flatten().tolist()
        
        return dict(
            rank=rank, ordering=order,
            tensor_elements=mat,
            symmetrized=symm,
            representation='C'
        )

    def __init__(self, *args, **kwargs):
        if len(args)>0:


            assert len(args)==1, "Only single positional argument allowed"
            di=args[0]
            assert isinstance(di,Dict), "If positional argument is given, it must be a dict"
            
            assert not 'tensor_elements' in kwargs, "If positional dict argument is given, tensor_elements cannot be given as kwarg"
            symm=kwargs.get('symmetrized', False)
            load_di=self.from_dict(di, symm=symm, ordering=kwargs.pop('ordering', DEFAULT_ORDERING))
            for k,v in load_di.items():
                if k in kwargs.keys():
                    assert kwargs[k]==v, f"Conflict in loading from dict and kwarg for {k}: {kwargs[k]} vs {v}"
                kwargs.update( {k:v} )

        super().__init__(**kwargs)
        self.check()

    def check(self) -> None:
        """Validate the component count for this rank and representation."""
        expected = num_elements_per_rank(self.rank, self.representation,
                                         symm=self.symmetrized or self.representation == 'S')
        if len(self.tensor_elements) != expected:
            raise ValueError(f'Rank {self.rank} ({self.representation}) requires {expected} '
                             f'components, got {len(self.tensor_elements)}')

class molecular_multipoles_base(OrderedCartesianModel):
    ranks: List[int]
    tensor_elements: List[float]
    symmetrized: List[bool]|bool = False
    representation: List[allowed_representation]|allowed_representation

    def _rank_blocks(self):
        count = len(self.ranks)
        reps = self.representation if isinstance(self.representation, list) else [self.representation] * count
        syms = self.symmetrized if isinstance(self.symmetrized, list) else [self.symmetrized] * count
        if len(reps) != count or len(syms) != count:
            raise ValueError('Provide one representation and symmetry flag per rank, or a shared value')
        start = 0
        for rank, rep, sym in zip(self.ranks, reps, syms):
            stop = start + num_elements_per_rank(rank, rep, symm=sym)
            yield rank, rep, start, stop
            start = stop

    @property
    def slices(self):
        return [(start, stop) for _, _, start, stop in self._rank_blocks()]

    def write_orient_moment_file(self, expansion_center=None, output_file='mom_dummy.mom', *, expansion_centers=None):
        from qcp_objects.objects.properties import custom_mtp_mom_file, convert_multipoles

        symmetries = self.symmetrized if isinstance(self.symmetrized, list) else [self.symmetrized]
        if not all(symmetries):
            raise NotImplementedError('ORIENT export requires symmetric multipoles')

        if not self.ranks or any(rank not in range(MAX_RANK + 1) for rank in self.ranks):
            raise ValueError(f'The .mom writer supports ranks 0 through {MAX_RANK}; supply at least one rank')
        if len(set(self.ranks)) != len(self.ranks):
            raise ValueError('Each multipole rank may appear only once')
        missing = sorted(set(range(1, max(self.ranks))) - set(self.ranks))
        if missing:
            warnings.warn(f'{output_file}: using labeled moments for omitted intermediate ranks '
                          f'{missing}; their components default to zero', stacklevel=2)
        moments = {}
        for rank, rep, start, stop in self._rank_blocks():
            components = self.tensor_elements[start:stop]
            if rep == 'C':
                components = convert_multipoles.cartesian_to_spherical(
                    rank, components, ordering=self.ordering)
            moments[rank] = components
        if expansion_centers is not None:
            if expansion_center is not None or len(expansion_centers) != 1:
                raise ValueError('Supply a single molecular expansion center')
            expansion_center = expansion_centers[0]
        if expansion_center is None:
            expansion_center = getattr(self, 'expansion_center', (0, 0, 0))
        custom_mtp_mom_file(output_file, [1], [moments], [expansion_center])
        return output_file

    def from_dict(self, di: Dict[str, float], symmetrize: bool = True, ordering=None):
        """ Assumes a dict with shape 'xx':'value' """

        outdi=dict(
            ranks=[],
            tensor_elements=[],
            symmetrized=[],
            representation=[]
        )

        # gather by rank:
        order = self.ordering if ordering is None else CartesianComponentOrder(ordering)
        outdi['ordering'] = order
        ranks = sorted({len(key_mapper(k)) for k in di})
        for r in ranks:
            # gather all keys of this rank
            subdi={ k:v for k,v in di.items() if len(key_mapper(k))==r }
            # build tensor for this rank
            mom=multipoles_base(subdi, rank=r, symmetrized=symmetrize, ordering=order)
            outdi['ranks'].append(r)
            outdi['tensor_elements']+=mom.tensor_elements
            outdi['symmetrized'].append(mom.symmetrized)
            outdi['representation'].append(mom.representation)

        return outdi

    def check_num_els(self):
        expected = sum(stop - start for _, _, start, stop in self._rank_blocks())
        if len(self.tensor_elements) != expected:
            raise ValueError(f'Ranks {self.ranks} require {expected} components, got {len(self.tensor_elements)}')

    def __init__(self, *args, **kwargs):
        if len(args)>0:
            assert len(args)==1, "Only single positional argument allowed"
            di=args[0]
            assert isinstance(di,Dict), "If positional argument is given, it must be a dict"
            
            assert not 'tensor_elements' in kwargs, "If positional argument is given, tensor_elements cannot be given as kwarg"
            outdi=self.from_dict(di, symmetrize=True, ordering=kwargs.pop('ordering', DEFAULT_ORDERING))

            for k,v in outdi.items():
                assert not k in kwargs, f"If positional argument is given, {k} cannot be given as kwarg"
                kwargs.update( {k:v} )

        super().__init__(**kwargs )
        self.check_num_els()
        for k in ['symmetrized','representation']:
            if isinstance( getattr(self,k), list):
                unique_els=set( getattr(self,k) )
                if len(unique_els)==1:
                    setattr(self,k, unique_els.pop() )











    def symmetrize(self):
        raise NotImplementedError("Symmetrization not implemented yet")
        symmetrized = True
