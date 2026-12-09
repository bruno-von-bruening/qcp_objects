from . import *

from qcp_objects.file_readers.file_readers import pot_file_reader

from ...crude_objects.polarizabilities.polarisability_base import allowed_representation, polarizability_tensor

class Molecular_Polarisability():
    pass


# read C12.pot
@val_call
def read_pot_file(file:pdtc_file):
    reader = pot_file_reader(file_path=file)
    return reader


from .. import *



from qcp_objects.crude_objects.polarizabilities.polarizability_crude import Pairwise_Polarizabilities_Base
from qcp_objects.file_readers.camcasp_reader import read_isapol_pair_file


class Pairwise_Polarizabilities(Pairwise_Polarizabilities_Base):
    """Pairwise tensors with the legacy freq2 spelling for squared frequency."""

    def __init__(self, *args, **kwargs):
        if 'freq2' in kwargs:
            kwargs['freqsq'] = kwargs.pop('freq2')
        super().__init__(*args, **kwargs)

    def read_file(self, filename):
        data = read_isapol_pair_file(filename).model_dump()
        data['freqsq'] = data.pop('freq2')
        return data

    @property
    def freq2(self):
        return self.freqsq

    def filter_freq2(self, filter_values):
        return self.filter_freqsq(filter_values)
