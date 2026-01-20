# Copyright (c) 2026 Geoffrey Hutchison
# SPDX-License-Identifier: MIT
"""
Core utilities for computational chemistry registration.

This module provides the main API for registering, querying, and retrieving
computational chemistry calculations.
"""

import enum
import json
import os.path
import sqlite3
from hashlib import sha256
from typing import Dict, List, Optional, Tuple, Union, Any

from tqdm import tqdm

import lwreg
from lwreg import utils as lwreg_utils

from .normalization import normalize_method, normalize_basis, normalize_program
from .parsers import (
    parse_qm_file,
    extract_metadata,
    fill_missing_metadata,
    construct_mol_from_ccdata,
    extract_properties,
    properties_to_json,
    json_to_properties,
    ParseError,
    MolConstructionError,
)

# Handle PostgreSQL support
_violations = (sqlite3.IntegrityError,)
try:
    import psycopg
    _violations = (sqlite3.IntegrityError, psycopg.errors.UniqueViolation)
except ImportError:
    psycopg = None


class RegistrationFailureReasons(enum.Enum):
    """Reasons why calculation registration may fail."""
    PARSE_FAILURE = enum.auto()
    INVALID_FILE = enum.auto()
    MISSING_GEOMETRY = enum.auto()
    MISSING_ATOMS = enum.auto()
    MOL_CONSTRUCTION_FAILURE = enum.auto()
    LWREG_FAILURE = enum.auto()
    MOLREGNO_NOT_FOUND = enum.auto()
    DUPLICATE = enum.auto()
    MISSING_METADATA = enum.auto()
    DB_ERROR = enum.auto()


# Default configuration
_defaultConfig = {
    # Database settings
    "dbname": "./ccreg.sqlt",
    "dbtype": "sqlite3",
    "ccregSchema": "",

    # lwreg integration
    "lwreg_config": None,
    "use_same_db": True,
    "register_conformer": False,

    # Behavior
    "fail_on_duplicate": True,
    "store_properties": True,

    # Normalization
    "normalize_method": True,
    "normalize_basis": True,

    # Connection
    "cacheConnection": True,
}


def defaultConfig() -> dict:
    """Return a copy of the default configuration."""
    return _defaultConfig.copy()


_config = {}


def set_default_config(config: dict) -> None:
    """
    Set the default configuration for this module.

    Args:
        config: Configuration dictionary
    """
    global _config
    assert isinstance(config, dict)
    _config = config


def _configure(filename: str = './ccreg_config.json') -> dict:
    """Load configuration from file or return default."""
    global _config
    if not _config:
        if filename and os.path.exists(filename):
            with open(filename, 'r') as inf:
                _config = json.load(inf)
        else:
            _config = defaultConfig()
    return _config


def _lookupWithDefault(config: dict, key: str, defaults: dict = _defaultConfig) -> Any:
    """Look up a config value with fallback to defaults."""
    return config.get(key, defaults.get(key))


# SQL placeholder handling
_replace_placeholders_noop = lambda x: x
_replace_placeholders_pcts = lambda x: x.replace('?', '%s').replace('"', '')
_replace_placeholders = _replace_placeholders_noop

# Table names
_baseRegistrationMetadataTableName = 'cc_registration_metadata'
_baseCalculationsTableName = 'calculations'
_baseCalcPropertiesTableName = 'calc_properties'

# Cached connection
_dbConnection = None
_dbConfig = None
_dbtype = 'sqlite3'

# Schema-qualified table names (set by connect())
registrationMetadataTableName = _baseRegistrationMetadataTableName
calculationsTableName = _baseCalculationsTableName
calcPropertiesTableName = _baseCalcPropertiesTableName
ccregSchema = ''


def configure_from_lwreg(lwreg_config: Union[dict, str]) -> dict:
    """
    Create a ccreg config that integrates with an existing lwreg setup.

    If use_same_db=True (default):
        - Uses same database connection as lwreg
        - References lwreg tables directly

    Args:
        lwreg_config: lwreg config dict or path to config file

    Returns:
        ccreg configuration dictionary
    """
    config = defaultConfig()

    if isinstance(lwreg_config, str):
        # Load lwreg config from file
        with open(lwreg_config, 'r') as f:
            lwreg_config = json.load(f)

    config['lwreg_config'] = lwreg_config

    if config.get('use_same_db', True):
        # Share database settings
        config['dbname'] = lwreg_config.get('dbname', config['dbname'])
        config['dbtype'] = lwreg_config.get('dbtype', config['dbtype'])
        if 'host' in lwreg_config:
            config['host'] = lwreg_config['host']
        if 'user' in lwreg_config:
            config['user'] = lwreg_config['user']
        if 'password' in lwreg_config:
            config['password'] = lwreg_config['password']
        if 'lwregSchema' in lwreg_config:
            config['ccregSchema'] = lwreg_config['lwregSchema']

    return config


def connect(config: dict = None):
    """
    Create a connection to the database and return it.

    Args:
        config: Configuration dictionary

    Returns:
        Database connection object (cached by default)
    """
    global _replace_placeholders
    global _dbtype
    global _dbConnection
    global _dbConfig
    global registrationMetadataTableName
    global calculationsTableName
    global calcPropertiesTableName
    global ccregSchema

    if not config:
        config = _configure()
    elif isinstance(config, str):
        config = _configure(filename=config)

    cn = config.get('connection', None)
    if not cn and _dbConnection is not None and _dbConfig == config:
        cn = _dbConnection

    dbtype = _lookupWithDefault(config, 'dbtype').lower()
    if not cn:
        dbnm = config['dbname']
        if dbtype == 'sqlite3':
            uri = False
            if dbnm.startswith('file::'):
                uri = True
            cn = sqlite3.connect(dbnm, uri=uri)
        elif dbtype == 'postgresql':
            if psycopg is None:
                raise ValueError("psycopg package not installed")
            cn = psycopg.connect(
                f'''host={config.get("host","''")} dbname={dbnm} user={config.get("user","''")} password={config.get("password","''")}'''
            )

    schemaBase = ''
    ccregSchema = ''
    if dbtype == 'postgresql':
        ccregSchema = config.get('ccregSchema', '')
        if ccregSchema:
            schemaBase = ccregSchema + '.'

    registrationMetadataTableName = schemaBase + _baseRegistrationMetadataTableName
    calculationsTableName = schemaBase + _baseCalculationsTableName
    calcPropertiesTableName = schemaBase + _baseCalcPropertiesTableName

    _dbtype = dbtype
    if dbtype == 'postgresql':
        _replace_placeholders = _replace_placeholders_pcts
    else:
        _replace_placeholders = _replace_placeholders_noop

    if _lookupWithDefault(config, "cacheConnection"):
        _dbConnection = cn
    else:
        _dbConnection = None
    _dbConfig = config

    return cn


def _clear_cached_connection():
    """Clear the cached database connection."""
    global _dbConnection
    global _dbConfig
    _dbConnection = None
    _dbConfig = None


def compute_calc_params_hash(
    method: str,
    basis_set: str,
    charge: int,
    multiplicity: int,
    program: str,
    program_version: str = None,
    config: dict = None,
) -> str:
    """
    Compute hash of calculation parameters (independent of molecule).

    This hash enables queries like "find all B3LYP/def2-SVP calculations".

    Args:
        method: Calculation method/functional
        basis_set: Basis set name
        charge: Total charge
        multiplicity: Spin multiplicity
        program: QM program name
        program_version: Program version (optional)
        config: Configuration dict

    Returns:
        SHA256 hex digest
    """
    # Normalize if configured
    method = normalize_method(method, config)
    basis_set = normalize_basis(basis_set, config)
    program = normalize_program(program)

    components = [
        str(method or ''),
        str(basis_set or ''),
        str(charge),
        str(multiplicity),
        str(program or ''),
        str(program_version or ''),
    ]

    hash_input = '|'.join(components)
    return sha256(hash_input.encode('utf-8')).hexdigest()


def compute_full_calc_hash(
    calc_params_hash: str,
    molregno: int,
    conf_id: int = None,
) -> str:
    """
    Compute full calculation hash for uniqueness constraint.

    Combines calc_params_hash with molecule/conformer identity.

    Args:
        calc_params_hash: Hash of calculation parameters
        molregno: lwreg molecule registry number
        conf_id: Optional conformer ID

    Returns:
        SHA256 hex digest
    """
    components = [
        calc_params_hash,
        str(molregno),
        str(conf_id) if conf_id is not None else '',
    ]

    hash_input = '|'.join(components)
    return sha256(hash_input.encode('utf-8')).hexdigest()


def _get_lwreg_config(config: dict) -> dict:
    """Get the lwreg configuration from ccreg config."""
    lwreg_config = config.get('lwreg_config')
    if lwreg_config is None:
        # Try to derive from ccreg config if using same DB
        if config.get('use_same_db', True):
            lwreg_config = {
                'dbname': config.get('dbname'),
                'dbtype': config.get('dbtype', 'sqlite3'),
            }
            if 'host' in config:
                lwreg_config['host'] = config['host']
            if 'user' in config:
                lwreg_config['user'] = config['user']
            if 'password' in config:
                lwreg_config['password'] = config['password']
    return lwreg_config


def _register_calculation(
    molregno: int,
    conf_id: Optional[int],
    calc_params_hash: str,
    full_calc_hash: str,
    method: str,
    basis_set: str,
    charge: int,
    multiplicity: int,
    program: str,
    program_version: str,
    file_path: str,
    properties: dict,
    cn,
    curs,
    config: dict,
    fail_on_duplicate: bool,
) -> int:
    """
    Register a calculation in the database.

    Returns:
        calc_id on success

    Raises:
        IntegrityError if duplicate and fail_on_duplicate=True
    """
    try:
        regtuple = (
            molregno,
            conf_id,
            calc_params_hash,
            full_calc_hash,
            method,
            basis_set,
            charge,
            multiplicity,
            program,
            program_version,
            file_path,
        )

        if _dbtype != 'postgresql':
            curs.execute(
                _replace_placeholders(
                    f'''INSERT INTO {calculationsTableName}
                    (molregno, conf_id, calc_params_hash, full_calc_hash,
                     method, basis_set, charge, multiplicity,
                     program, program_version, file_path)
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)'''
                ),
                regtuple
            )
            curs.execute('SELECT last_insert_rowid()')
            calc_id = curs.fetchone()[0]
        else:
            curs.execute(
                _replace_placeholders(
                    f'''INSERT INTO {calculationsTableName}
                    (molregno, conf_id, calc_params_hash, full_calc_hash,
                     method, basis_set, charge, multiplicity,
                     program, program_version, file_path)
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                    RETURNING calc_id'''
                ),
                regtuple
            )
            calc_id = curs.fetchone()[0]

        # Store properties if configured
        if config.get('store_properties', True) and properties:
            props_json = properties_to_json(properties)
            curs.execute(
                _replace_placeholders(
                    f'INSERT INTO {calcPropertiesTableName} VALUES (?, ?)'
                ),
                (calc_id, props_json)
            )

        cn.commit()
        return calc_id

    except _violations:
        cn.rollback()
        if fail_on_duplicate:
            raise
        else:
            # Return existing calc_id
            curs.execute(
                _replace_placeholders(
                    f'SELECT calc_id FROM {calculationsTableName} WHERE full_calc_hash=?'
                ),
                (full_calc_hash,)
            )
            row = curs.fetchone()
            if row:
                return row[0]
            raise
    except Exception:
        cn.rollback()
        raise


def register(
    config: dict = None,
    file_path: str = None,
    ccdata: Any = None,
    molregno: int = None,
    mol: Any = None,
    smiles: str = None,
    method: str = None,
    basis_set: str = None,
    charge: int = None,
    multiplicity: int = None,
    program: str = None,
    program_version: str = None,
    fail_on_duplicate: bool = None,
    register_conformer: bool = None,
    no_verbose: bool = True,
) -> Union[int, Tuple[int, int], RegistrationFailureReasons]:
    """
    Register a computational chemistry calculation.

    Workflow:
    1. Parse QM output file (if file_path provided)
    2. Construct RDKit mol from atomnos + atomcoords
    3. Register/query molecule in lwreg to get molregno
    4. Optionally register conformer in lwreg
    5. Compute calc_params_hash and full_calc_hash
    6. Insert calculation record
    7. Store properties (if configured)

    Args:
        config: Configuration dictionary
        file_path: Path to QM output file
        ccdata: Pre-parsed cclib ccData object
        molregno: Existing lwreg molregno (skip mol registration)
        mol: RDKit mol (will register with lwreg)
        smiles: SMILES string (will register with lwreg)
        method: Override method from parsed file
        basis_set: Override basis set from parsed file
        charge: Override charge from parsed file
        multiplicity: Override multiplicity from parsed file
        program: Override program from parsed file
        program_version: Override program version from parsed file
        fail_on_duplicate: Override config setting
        register_conformer: Override config setting
        no_verbose: Suppress output

    Returns:
        calc_id on success, or RegistrationFailureReasons on failure
    """
    if not config:
        config = _configure()
    elif isinstance(config, str):
        config = _configure(filename=config)

    # Use config defaults if not specified
    if fail_on_duplicate is None:
        fail_on_duplicate = config.get('fail_on_duplicate', True)
    if register_conformer is None:
        register_conformer = config.get('register_conformer', False)

    # Step 1: Parse QM file if needed
    parsed_metadata = {}
    properties = {}

    if file_path is not None:
        if not os.path.exists(file_path):
            return RegistrationFailureReasons.INVALID_FILE

        try:
            ccdata, parsed_metadata = parse_qm_file(file_path)
        except ParseError:
            return RegistrationFailureReasons.PARSE_FAILURE

    if ccdata is not None:
        if not parsed_metadata:
            parsed_metadata = extract_metadata(ccdata)
        properties = extract_properties(ccdata)

    # Step 2: Fill in metadata with overrides
    metadata = fill_missing_metadata(
        parsed_metadata,
        method=method,
        basis_set=basis_set,
        charge=charge,
        multiplicity=multiplicity,
        program=program,
        program_version=program_version,
    )

    # Step 3: Get or register molecule in lwreg
    rdkit_mol = None
    conf_id = None

    if molregno is None:
        # Need to construct mol from ccdata or use provided mol/smiles
        if ccdata is not None:
            try:
                rdkit_mol = construct_mol_from_ccdata(ccdata)
            except MolConstructionError:
                return RegistrationFailureReasons.MOL_CONSTRUCTION_FAILURE
        elif mol is not None:
            rdkit_mol = mol
        elif smiles is not None:
            from rdkit import Chem
            rdkit_mol = Chem.MolFromSmiles(smiles)
            if rdkit_mol is None:
                return RegistrationFailureReasons.MOL_CONSTRUCTION_FAILURE

        if rdkit_mol is None:
            return RegistrationFailureReasons.MOL_CONSTRUCTION_FAILURE

        # Register with lwreg
        lwreg_config = _get_lwreg_config(config)
        if lwreg_config is None:
            return RegistrationFailureReasons.LWREG_FAILURE

        # Check if lwreg is in conformer mode
        lwreg_conformer_mode = lwreg_config.get('registerConformers', False)

        if register_conformer and lwreg_conformer_mode:
            result = lwreg.register(
                config=lwreg_config,
                mol=rdkit_mol,
                fail_on_duplicate=False,
            )
            if isinstance(result, lwreg_utils.RegistrationFailureReasons):
                return RegistrationFailureReasons.LWREG_FAILURE
            molregno, conf_id = result
        else:
            result = lwreg.register(
                config=lwreg_config,
                mol=rdkit_mol,
                fail_on_duplicate=False,
            )
            if isinstance(result, lwreg_utils.RegistrationFailureReasons):
                return RegistrationFailureReasons.LWREG_FAILURE
            if isinstance(result, tuple):
                molregno, conf_id = result
            else:
                molregno = result

    # Step 4: Compute hashes
    calc_params_hash = compute_calc_params_hash(
        method=metadata['method'],
        basis_set=metadata['basis_set'],
        charge=metadata['charge'],
        multiplicity=metadata['multiplicity'],
        program=metadata['program'],
        program_version=metadata['program_version'],
        config=config,
    )

    full_calc_hash = compute_full_calc_hash(
        calc_params_hash=calc_params_hash,
        molregno=molregno,
        conf_id=conf_id if register_conformer else None,
    )

    # Step 5: Register calculation
    cn = connect(config)
    curs = cn.cursor()

    try:
        calc_id = _register_calculation(
            molregno=molregno,
            conf_id=conf_id if register_conformer else None,
            calc_params_hash=calc_params_hash,
            full_calc_hash=full_calc_hash,
            method=normalize_method(metadata['method'], config),
            basis_set=normalize_basis(metadata['basis_set'], config),
            charge=metadata['charge'],
            multiplicity=metadata['multiplicity'],
            program=normalize_program(metadata['program']),
            program_version=metadata['program_version'],
            file_path=file_path,
            properties=properties,
            cn=cn,
            curs=curs,
            config=config,
            fail_on_duplicate=fail_on_duplicate,
        )
    except _violations:
        return RegistrationFailureReasons.DUPLICATE
    except Exception:
        return RegistrationFailureReasons.DB_ERROR

    if not no_verbose:
        print(calc_id)

    return calc_id


def bulk_register(
    config: dict = None,
    file_paths: List[str] = None,
    fail_on_duplicate: bool = None,
    show_progress: bool = False,
) -> Tuple[Union[int, RegistrationFailureReasons], ...]:
    """
    Register multiple calculations.

    Args:
        config: Configuration dictionary
        file_paths: List of QM output file paths
        fail_on_duplicate: Override config setting
        show_progress: Show progress bar

    Returns:
        Tuple of calc_ids or failure reasons
    """
    if not config:
        config = _configure()
    elif isinstance(config, str):
        config = _configure(filename=config)

    if file_paths is None:
        raise ValueError('No input files provided')

    if fail_on_duplicate is None:
        fail_on_duplicate = config.get('fail_on_duplicate', True)

    results = []
    for file_path in tqdm(file_paths, disable=not show_progress):
        result = register(
            config=config,
            file_path=file_path,
            fail_on_duplicate=fail_on_duplicate,
        )
        results.append(result)

    return tuple(results)


def query(
    config: dict = None,
    calc_id: int = None,
    calc_ids: List[int] = None,
    molregno: int = None,
    molregnos: List[int] = None,
    method: str = None,
    basis_set: str = None,
    charge: int = None,
    multiplicity: int = None,
    program: str = None,
    calc_params_hash: str = None,
    exact_match: bool = True,
    no_verbose: bool = True,
) -> List[int]:
    """
    Query for calculations matching specified criteria.

    Multiple criteria are AND'd together.

    Args:
        config: Configuration dictionary
        calc_id: Query by specific calc_id
        calc_ids: Query by list of calc_ids
        molregno: Query by molecule registry number
        molregnos: Query by list of molregnos
        method: Query by method/functional
        basis_set: Query by basis set
        charge: Query by total charge
        multiplicity: Query by spin multiplicity
        program: Query by QM program
        calc_params_hash: Query by calculation parameters hash
        exact_match: Use exact matching (vs LIKE for strings)
        no_verbose: Suppress output

    Returns:
        List of matching calc_ids
    """
    if not config:
        config = _configure()
    elif isinstance(config, str):
        config = _configure(filename=config)

    cn = connect(config)
    curs = cn.cursor()

    conditions = []
    values = []

    if calc_id is not None:
        conditions.append('calc_id = ?')
        values.append(calc_id)

    if calc_ids is not None:
        placeholders = ','.join('?' * len(calc_ids))
        conditions.append(f'calc_id IN ({placeholders})')
        values.extend(calc_ids)

    if molregno is not None:
        conditions.append('molregno = ?')
        values.append(molregno)

    if molregnos is not None:
        placeholders = ','.join('?' * len(molregnos))
        conditions.append(f'molregno IN ({placeholders})')
        values.extend(molregnos)

    if method is not None:
        method = normalize_method(method, config)
        if exact_match:
            conditions.append('method = ?')
        else:
            conditions.append('method LIKE ?')
            method = f'%{method}%'
        values.append(method)

    if basis_set is not None:
        basis_set = normalize_basis(basis_set, config)
        if exact_match:
            conditions.append('basis_set = ?')
        else:
            conditions.append('basis_set LIKE ?')
            basis_set = f'%{basis_set}%'
        values.append(basis_set)

    if charge is not None:
        conditions.append('charge = ?')
        values.append(charge)

    if multiplicity is not None:
        conditions.append('multiplicity = ?')
        values.append(multiplicity)

    if program is not None:
        program = normalize_program(program)
        if exact_match:
            conditions.append('program = ?')
        else:
            conditions.append('program LIKE ?')
            program = f'%{program}%'
        values.append(program)

    if calc_params_hash is not None:
        conditions.append('calc_params_hash = ?')
        values.append(calc_params_hash)

    if conditions:
        where_clause = ' AND '.join(conditions)
        query_sql = f'SELECT calc_id FROM {calculationsTableName} WHERE {where_clause}'
    else:
        query_sql = f'SELECT calc_id FROM {calculationsTableName}'

    curs.execute(_replace_placeholders(query_sql), values)
    results = [row[0] for row in curs.fetchall()]

    if not no_verbose:
        if results:
            print(' '.join(str(x) for x in results))
        else:
            print('not found')

    return results


def retrieve(
    config: dict = None,
    calc_id: int = None,
    calc_ids: List[int] = None,
    include_properties: bool = True,
    include_mol: bool = False,
    no_verbose: bool = True,
) -> Dict[int, dict]:
    """
    Retrieve calculation details.

    Args:
        config: Configuration dictionary
        calc_id: Retrieve specific calculation
        calc_ids: Retrieve multiple calculations
        include_properties: Include parsed properties
        include_mol: Include RDKit mol from lwreg

    Returns:
        Dict mapping calc_id to calculation data dict containing:
        - molregno, conf_id (if applicable)
        - method, basis_set, charge, multiplicity, program, program_version
        - calc_params_hash, full_calc_hash
        - file_path, timestamp
        - properties (if include_properties=True)
        - mol (if include_mol=True)
    """
    if not config:
        config = _configure()
    elif isinstance(config, str):
        config = _configure(filename=config)

    if calc_id is not None:
        calc_ids = [calc_id]
    elif calc_ids is None:
        raise ValueError('Either calc_id or calc_ids must be provided')

    cn = connect(config)
    curs = cn.cursor()

    placeholders = ','.join('?' * len(calc_ids))
    curs.execute(
        _replace_placeholders(
            f'''SELECT calc_id, molregno, conf_id, calc_params_hash, full_calc_hash,
                       method, basis_set, charge, multiplicity, program, program_version,
                       file_path, timestamp
                FROM {calculationsTableName}
                WHERE calc_id IN ({placeholders})'''
        ),
        calc_ids
    )

    results = {}
    rows = curs.fetchall()
    col_names = [
        'calc_id', 'molregno', 'conf_id', 'calc_params_hash', 'full_calc_hash',
        'method', 'basis_set', 'charge', 'multiplicity', 'program', 'program_version',
        'file_path', 'timestamp'
    ]

    for row in rows:
        data = dict(zip(col_names, row))
        cid = data.pop('calc_id')
        results[cid] = data

    # Load properties if requested
    if include_properties and results:
        ids_to_fetch = list(results.keys())
        placeholders = ','.join('?' * len(ids_to_fetch))
        curs.execute(
            _replace_placeholders(
                f'SELECT calc_id, properties FROM {calcPropertiesTableName} WHERE calc_id IN ({placeholders})'
            ),
            ids_to_fetch
        )
        for cid, props_json in curs.fetchall():
            if cid in results:
                results[cid]['properties'] = json_to_properties(props_json)

    # Load mol from lwreg if requested
    if include_mol and results:
        lwreg_config = _get_lwreg_config(config)
        if lwreg_config:
            molregnos = list(set(r['molregno'] for r in results.values()))
            mol_data = lwreg.retrieve(config=lwreg_config, ids=molregnos)
            for cid, data in results.items():
                mrn = data['molregno']
                if mrn in mol_data:
                    molblock, fmt = mol_data[mrn]
                    from rdkit import Chem
                    mol = Chem.MolFromMolBlock(molblock)
                    results[cid]['mol'] = mol

    if not no_verbose:
        for cid, data in results.items():
            print(f"calc_id: {cid}")
            for k, v in data.items():
                if k != 'properties':
                    print(f"  {k}: {v}")

    return results


def registration_counts(config: dict = None) -> Tuple[int, int]:
    """
    Return counts of registered molecules and calculations.

    Args:
        config: Configuration dictionary

    Returns:
        Tuple of (molecule_count, calculation_count)
    """
    if not config:
        config = _configure()
    elif isinstance(config, str):
        config = _configure(filename=config)

    cn = connect(config)
    curs = cn.cursor()

    curs.execute(f'SELECT COUNT(*) FROM {calculationsTableName}')
    calc_count = curs.fetchone()[0]

    curs.execute(f'SELECT COUNT(DISTINCT molregno) FROM {calculationsTableName}')
    mol_count = curs.fetchone()[0]

    return mol_count, calc_count


def get_all_calc_ids(config: dict = None) -> List[int]:
    """
    Return all calculation IDs in the database.

    Args:
        config: Configuration dictionary

    Returns:
        List of all calc_ids
    """
    if not config:
        config = _configure()
    elif isinstance(config, str):
        config = _configure(filename=config)

    cn = connect(config)
    curs = cn.cursor()
    curs.execute(f'SELECT calc_id FROM {calculationsTableName}')
    return [row[0] for row in curs.fetchall()]


def _registerMetadata(curs, config: dict):
    """Store configuration in metadata table."""
    for k, v in config.items():
        if k in ('connection', 'user', 'password', 'cacheConnection', 'lwreg_config'):
            continue
        curs.execute(
            _replace_placeholders(
                f'INSERT INTO {registrationMetadataTableName} VALUES (?, ?)'
            ),
            (str(k), str(v))
        )


def _initdb(config: dict = None, confirm: bool = False) -> bool:
    """
    Initialize the ccreg database tables.

    NOTE: This destroys any existing ccreg data.

    Args:
        config: Configuration dictionary
        confirm: Must be True to proceed

    Returns:
        True on success
    """
    if not confirm:
        return False

    if not config:
        config = _configure()
    elif isinstance(config, str):
        config = _configure(filename=config)

    cn = connect(config)
    curs = cn.cursor()

    # Create schema if PostgreSQL
    if ccregSchema and _dbtype == 'postgresql':
        curs.execute(f'CREATE SCHEMA IF NOT EXISTS {ccregSchema}')

    # Create metadata table
    curs.execute(f'DROP TABLE IF EXISTS {registrationMetadataTableName}')
    curs.execute(
        f'CREATE TABLE {registrationMetadataTableName} (key TEXT, value TEXT)'
    )
    _registerMetadata(curs, config)
    cn.commit()

    # Create calculations table
    if _dbtype != 'postgresql':
        curs.execute(f'DROP TABLE IF EXISTS {calcPropertiesTableName}')
        curs.execute(f'DROP TABLE IF EXISTS {calculationsTableName}')
        curs.execute(
            f'''CREATE TABLE {calculationsTableName} (
                calc_id INTEGER PRIMARY KEY,
                molregno INTEGER NOT NULL,
                conf_id INTEGER,
                calc_params_hash TEXT NOT NULL,
                full_calc_hash TEXT UNIQUE NOT NULL,
                method TEXT,
                basis_set TEXT,
                charge INTEGER,
                multiplicity INTEGER,
                program TEXT,
                program_version TEXT,
                file_path TEXT,
                timestamp DATETIME DEFAULT CURRENT_TIMESTAMP
            )'''
        )
        curs.execute(
            f'CREATE INDEX {calculationsTableName}_params_hash_idx ON {calculationsTableName} (calc_params_hash)'
        )
        curs.execute(
            f'CREATE INDEX {calculationsTableName}_molregno_idx ON {calculationsTableName} (molregno)'
        )
        curs.execute(
            f'CREATE INDEX {calculationsTableName}_method_idx ON {calculationsTableName} (method)'
        )
        curs.execute(
            f'CREATE INDEX {calculationsTableName}_basis_idx ON {calculationsTableName} (basis_set)'
        )
        curs.execute(
            f'CREATE INDEX {calculationsTableName}_program_idx ON {calculationsTableName} (program)'
        )
    else:
        curs.execute(f'DROP TABLE IF EXISTS {calcPropertiesTableName}')
        curs.execute(f'DROP TABLE IF EXISTS {calculationsTableName} CASCADE')
        curs.execute(
            f'''CREATE TABLE {calculationsTableName} (
                calc_id SERIAL PRIMARY KEY,
                molregno INTEGER NOT NULL,
                conf_id INTEGER,
                calc_params_hash TEXT NOT NULL,
                full_calc_hash TEXT UNIQUE NOT NULL,
                method TEXT,
                basis_set TEXT,
                charge INTEGER,
                multiplicity INTEGER,
                program TEXT,
                program_version TEXT,
                file_path TEXT,
                timestamp TIMESTAMP DEFAULT NOW()
            )'''
        )
        curs.execute(
            f'CREATE INDEX {calculationsTableName.replace(".","_")}_params_hash_idx ON {calculationsTableName} USING hash(calc_params_hash)'
        )
        curs.execute(
            f'CREATE INDEX {calculationsTableName.replace(".","_")}_molregno_idx ON {calculationsTableName} (molregno)'
        )
        curs.execute(
            f'CREATE INDEX {calculationsTableName.replace(".","_")}_method_idx ON {calculationsTableName} (method)'
        )
        curs.execute(
            f'CREATE INDEX {calculationsTableName.replace(".","_")}_basis_idx ON {calculationsTableName} (basis_set)'
        )
        curs.execute(
            f'CREATE INDEX {calculationsTableName.replace(".","_")}_program_idx ON {calculationsTableName} (program)'
        )

    # Create calc_properties table
    if _dbtype != 'postgresql':
        curs.execute(
            f'''CREATE TABLE {calcPropertiesTableName} (
                calc_id INTEGER NOT NULL UNIQUE,
                properties TEXT,
                FOREIGN KEY(calc_id) REFERENCES {calculationsTableName}(calc_id)
            )'''
        )
    else:
        curs.execute(
            f'''CREATE TABLE {calcPropertiesTableName} (
                calc_id INTEGER NOT NULL UNIQUE REFERENCES {calculationsTableName}(calc_id),
                properties JSONB
            )'''
        )
        curs.execute(
            f'CREATE INDEX {calcPropertiesTableName.replace(".","_")}_idx ON {calcPropertiesTableName} USING GIN(properties)'
        )

    cn.commit()
    return True


def initdb(config: dict = None) -> bool:
    """
    Initialize the ccreg database tables.

    You will be prompted to confirm since this destroys existing data.

    Args:
        config: Configuration dictionary

    Returns:
        True on success, False if cancelled
    """
    print("This will destroy any existing ccreg data in the database.")
    response = input("  Are you sure? [yes/no]: ")
    if response == 'yes':
        return _initdb(config=config, confirm=True)
    print("cancelled")
    return False
