#!/usr/bin/env python3
# coding: utf-8

"""Scores and metrics added to a `Data` dataframe.

Every function of this package is also available directly as
``af_analysis.analysis.<function>``; the submodules group them by score:

- `selection`: residue names and the `pdb_cpp` selections of the tokens,
- `pae`: read the PAE of a model and average it (`get_pae`,
  `inter_chain_pae`, `PAE_matrix`),
- `dockq`: `pdockq`, `mpdockq`, `pdockq2` and `compute_dockq`,
- `lis`: `LIS_matrix` and `cLIS_matrix`,
- `iptm`: `ipTM_d0` and `ipSAE`,
- `iptm_interface`: `ipTM_d0_interface`,
- `ipsae2`: `ipSAE2`,
- `reactifptm`: `reactifpTM`,
- `plddt`: `iplddt` and `chain_plddt`,
- `ftdmp`: the scores of the external ftdmp program,
- `pipeline`: `compute`, which runs several scores in a single pass over the
  models, reading the PAE matrix and the structure of each model once
  instead of once per score.
"""

# Autorship information
__author__ = "Alaa Reguei"
__copyright__ = "Copyright 2023, RPBS"
__credits__ = ["Samuel Murail", "Alaa Reguei"]
__license__ = "GNU General Public License version 2"
__version__ = "0.3.0"
__maintainer__ = "Samuel Murail"
__email__ = "samuel.murail@u-paris.fr"
__status__ = "Beta"

from . import (  # noqa: F401
    dockq,
    ftdmp,
    ipsae2,
    iptm,
    iptm_interface,
    lis,
    pae,
    pipeline,
    plddt,
    reactifptm,
    selection,
    utils,
)
from .dockq import (  # noqa: F401
    compute_dockq,
    compute_mpdockQ,
    compute_pdockQ,
    compute_pdockQ2,
    mpdockq,
    pdockq,
    pdockq2,
)
from .ftdmp import (  # noqa: F401
    compute_ftdmp,
    extract_ftdmp,
    read_ftdmp_raw_score,
)
from .ipsae2 import (  # noqa: F401
    ModelTokens,
    compute_ipSAE2,
    ipSAE2,
    pairs_to_columns,
    protein_d0,
)
from .iptm import (  # noqa: F401
    compute_ipSAE_matrix,
    compute_iptm_d0_values,
    ipSAE,
    ipTM_d0,
)
from .iptm_interface import (  # noqa: F401
    compute_iptm_d0_interface_values,
    ipTM_d0_interface,
)
from .lis import (  # noqa: F401
    LIS_matrix,
    cLIS_matrix,
    compute_cLIS_matrix,
    compute_LIS_matrix,
)
from .pae import (  # noqa: F401
    PAE_matrix,
    extract_fields_file,
    extract_pae_json,
    extract_pae_npy,
    extract_pae_npz,
    extract_pae_pkl,
    get_pae,
    inter_chain_pae,
    load_json,
)
from .pipeline import compute  # noqa: F401
from .plddt import chain_plddt, compute_iplddt, iplddt  # noqa: F401
from .reactifptm import (  # noqa: F401
    compute_reactifptm_values,
    reactifpTM,
    reactifptm_d0,
)
from .selection import (  # noqa: F401
    AA_RESNAMES,
    DNA_RESNAMES,
    NA_SEL,
    NON_CANONICAL_RESNAMES,
    PROTEIN_SEL,
    TOKEN_SEL,
    TOKEN_SEL_CB,
    TOKEN_SEL_IPLDDT,
    TOKEN_SEL_MPDOCKQ,
    TOKEN_SEL_PDOCKQ,
    TOKEN_SEL_REACTIFPTM,
)
from .utils import (  # noqa: F401
    _flatten_1d,
    _infer_chain_lengths,
    _scale_plddt_if_needed,
    _set_matrix_column,
    _unique_preserve_order,
)

__all__ = [
    "AA_RESNAMES",
    "DNA_RESNAMES",
    "LIS_matrix",
    "ModelTokens",
    "NA_SEL",
    "NON_CANONICAL_RESNAMES",
    "PAE_matrix",
    "PROTEIN_SEL",
    "TOKEN_SEL",
    "TOKEN_SEL_CB",
    "TOKEN_SEL_IPLDDT",
    "TOKEN_SEL_MPDOCKQ",
    "TOKEN_SEL_PDOCKQ",
    "TOKEN_SEL_REACTIFPTM",
    "cLIS_matrix",
    "chain_plddt",
    "compute",
    "compute_LIS_matrix",
    "compute_cLIS_matrix",
    "compute_dockq",
    "compute_ftdmp",
    "compute_ipSAE2",
    "compute_ipSAE_matrix",
    "compute_iplddt",
    "compute_iptm_d0_interface_values",
    "compute_iptm_d0_values",
    "compute_mpdockQ",
    "compute_pdockQ",
    "compute_pdockQ2",
    "compute_reactifptm_values",
    "extract_fields_file",
    "extract_ftdmp",
    "extract_pae_json",
    "extract_pae_npy",
    "extract_pae_npz",
    "extract_pae_pkl",
    "get_pae",
    "inter_chain_pae",
    "load_json",
    "iplddt",
    "ipSAE",
    "ipSAE2",
    "ipTM_d0",
    "ipTM_d0_interface",
    "mpdockq",
    "pdockq",
    "pairs_to_columns",
    "pdockq2",
    "protein_d0",
    "reactifpTM",
    "reactifptm_d0",
    "read_ftdmp_raw_score",
]
