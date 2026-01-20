# Copyright (c) 2026 Geoffrey Hutchison
# SPDX-License-Identifier: MIT
"""
ccreg - Computational Chemistry Registration

A registration system for computational chemistry calculations built on lwreg.
Parses QM output files with cclib and links calculations to lwreg-registered molecules.
"""

from .utils import (
    # Core API
    initdb,
    register,
    bulk_register,
    query,
    retrieve,
    registration_counts,
    get_all_calc_ids,

    # Configuration
    defaultConfig,
    set_default_config,
    configure_from_lwreg,
    connect,

    # Hash functions
    compute_calc_params_hash,
    compute_full_calc_hash,

    # Failure reasons
    RegistrationFailureReasons,
)

from .parsers import (
    parse_qm_file,
    extract_metadata,
    fill_missing_metadata,
    construct_mol_from_ccdata,
    extract_properties,
    ParseError,
    MolConstructionError,
)

from .normalization import (
    normalize_method,
    normalize_basis,
    normalize_program,
)

__version__ = '0.1.0'

__all__ = [
    # Core API
    'initdb',
    'register',
    'bulk_register',
    'query',
    'retrieve',
    'registration_counts',
    'get_all_calc_ids',

    # Configuration
    'defaultConfig',
    'set_default_config',
    'configure_from_lwreg',
    'connect',

    # Hash functions
    'compute_calc_params_hash',
    'compute_full_calc_hash',

    # Failure reasons
    'RegistrationFailureReasons',

    # Parsing
    'parse_qm_file',
    'extract_metadata',
    'fill_missing_metadata',
    'construct_mol_from_ccdata',
    'extract_properties',
    'ParseError',
    'MolConstructionError',

    # Normalization
    'normalize_method',
    'normalize_basis',
    'normalize_program',
]
