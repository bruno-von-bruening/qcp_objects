from . import *
from .polarisability_base import list_of_polarizability_tensors, polarizability_tensor


class _SitePolarizabilities(list_of_polarizability_tensors, myModel):
    @classmethod
    @val_call
    def from_list(cls, tensors: list_of_polarizability_tensors | List[polarizability_tensor], **kwargs):
        if isinstance(tensors, list_of_polarizability_tensors):
            return cls(**tensors.model_dump(exclude={'number_of_elements'}), **kwargs)
        return super().from_list(tensors, **kwargs)


class Pairwise_Polarizabilities_Base(_SitePolarizabilities):
    site_indices: List[Tuple[int, int]]


class Localized_Distributed_Polarizabilities_Base(_SitePolarizabilities):
    site_tags: List[str]
