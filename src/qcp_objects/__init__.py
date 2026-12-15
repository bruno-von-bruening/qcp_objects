
from qcp_objects.util.import_helper import *
from qcp_objects.config import MAX_RANK
from qcp_objects.convention.multipolar_ordering import (
    DEFAULT_ORDERING as DEFAULT_CONVENTION,
    cartesian_monomials,
)


try:
    from ._version import __version__
except ModuleNotFoundError:
    try:
        from setuptools_scm import get_version
        __version__ = get_version(root="../..", relative_to=__file__)
    except (ImportError, LookupError):
        __version__ = "version unavailable (build the package to generate version metadata)"
