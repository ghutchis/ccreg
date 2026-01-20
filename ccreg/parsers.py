# Copyright (c) 2026 Geoffrey Hutchison
# SPDX-License-Identifier: MIT
"""
cclib integration for parsing QM output files and constructing RDKit molecules.
"""

from typing import Tuple, Dict, Any, Optional
import json

import cclib
import numpy as np
from rdkit import Chem


class ParseError(Exception):
    """Raised when QM output file parsing fails."""

    def __init__(self, file_path: str, message: str = None):
        self.file_path = file_path
        self.message = message or f"Failed to parse: {file_path}"
        super().__init__(self.message)


class MolConstructionError(Exception):
    """Raised when RDKit mol construction fails."""

    pass


def parse_qm_file(file_path: str) -> Tuple[Any, Dict[str, Any]]:
    """
    Parse a QM output file using cclib.

    Args:
        file_path: Path to QM output file

    Returns:
        Tuple of (ccData object, metadata dict)

    Raises:
        ParseError: If file cannot be parsed
    """
    try:
        ccdata = cclib.io.ccread(file_path)
    except Exception as e:
        raise ParseError(file_path, f"cclib parsing error: {e}")

    if ccdata is None:
        raise ParseError(file_path, "cclib returned None - unsupported format or empty file")

    metadata = extract_metadata(ccdata)
    return ccdata, metadata


def extract_metadata(ccdata) -> Dict[str, Any]:
    """
    Extract calculation metadata from ccData object.

    Args:
        ccdata: cclib ccData object

    Returns:
        Dict with keys: method, basis_set, charge, multiplicity,
        program, program_version
    """
    metadata = {
        'charge': getattr(ccdata, 'charge', None),
        'multiplicity': getattr(ccdata, 'mult', None),
        'program': None,
        'program_version': None,
        'method': None,
        'basis_set': None,
    }

    # Extract from ccdata.metadata if available
    if hasattr(ccdata, 'metadata') and ccdata.metadata:
        md = ccdata.metadata
        metadata['program'] = md.get('package') or md.get('program_name')
        metadata['program_version'] = md.get('package_version') or md.get('program_version')
        metadata['method'] = md.get('functional')
        if not metadata['method'] and md.get('methods'):
            # Use first method in the list
            metadata['method'] = md['methods'][0] if md['methods'] else None
        metadata['basis_set'] = md.get('basis_set')

    return metadata


def fill_missing_metadata(
    metadata: Dict[str, Any],
    method: str = None,
    basis_set: str = None,
    charge: int = None,
    multiplicity: int = None,
    program: str = None,
    program_version: str = None,
) -> Dict[str, Any]:
    """
    Fill in missing metadata from user-provided overrides.

    Priority: explicit parameter > parsed from file > default

    Args:
        metadata: Parsed metadata dict
        method: Override for method
        basis_set: Override for basis set
        charge: Override for charge
        multiplicity: Override for multiplicity
        program: Override for program
        program_version: Override for program version

    Returns:
        Dict with all fields populated (may be defaults)
    """
    defaults = {
        'charge': 0,
        'multiplicity': 1,
        'program': 'unknown',
        'program_version': None,
        'method': 'unknown',
        'basis_set': 'unknown',
    }

    overrides = {
        'method': method,
        'basis_set': basis_set,
        'charge': charge,
        'multiplicity': multiplicity,
        'program': program,
        'program_version': program_version,
    }

    result = {}
    for key in defaults:
        if overrides.get(key) is not None:
            result[key] = overrides[key]
        elif metadata.get(key) is not None:
            result[key] = metadata[key]
        else:
            result[key] = defaults[key]

    return result


def construct_mol_from_ccdata(ccdata, conf_idx: int = -1) -> Chem.Mol:
    """
    Construct an RDKit Mol from cclib ccData object.

    cclib provides:
    - atomnos: array of atomic numbers
    - atomcoords: 3D array [n_geoms, n_atoms, 3] of coordinates

    Strategy:
    1. Create mol from atomic numbers (no bonds initially)
    2. Add 3D coordinates as conformer
    3. Use RDKit's DetermineBonds for bond perception
    4. Sanitize carefully (QM structures may have unusual bonding)

    Args:
        ccdata: cclib ccData object
        conf_idx: Which geometry to use (-1 for final/optimized)

    Returns:
        RDKit Mol with 3D conformer

    Raises:
        MolConstructionError: If mol cannot be constructed
    """
    if not hasattr(ccdata, 'atomnos') or ccdata.atomnos is None:
        raise MolConstructionError("No atomic numbers (atomnos) in ccData")

    if not hasattr(ccdata, 'atomcoords') or ccdata.atomcoords is None:
        raise MolConstructionError("No atomic coordinates (atomcoords) in ccData")

    atomnos = ccdata.atomnos
    try:
        coords = ccdata.atomcoords[conf_idx]
    except IndexError:
        raise MolConstructionError(
            f"Conformer index {conf_idx} out of range "
            f"(have {len(ccdata.atomcoords)} geometries)"
        )

    return _build_mol_from_xyz(atomnos, coords)


def _build_mol_from_xyz(atomnos: np.ndarray, coords: np.ndarray) -> Chem.Mol:
    """
    Build RDKit mol from atomic numbers and coordinates.

    Uses distance-based bond perception via RDKit's DetermineBonds.

    Args:
        atomnos: Array of atomic numbers
        coords: 2D array of shape (n_atoms, 3) with xyz coordinates

    Returns:
        RDKit Mol with 3D conformer
    """
    # Create editable mol
    emol = Chem.RWMol()

    # Add atoms
    for anum in atomnos:
        atom = Chem.Atom(int(anum))
        emol.AddAtom(atom)

    # Add conformer with coordinates
    conf = Chem.Conformer(len(atomnos))
    for i, (x, y, z) in enumerate(coords):
        conf.SetAtomPosition(i, (float(x), float(y), float(z)))
    conf.Set3D(True)
    emol.AddConformer(conf, assignId=True)

    # Get non-editable mol for bond perception
    mol = emol.GetMol()

    # Perceive bonds using RDKit's DetermineBonds
    try:
        Chem.rdDetermineBonds.DetermineConnectivity(mol)
        Chem.rdDetermineBonds.DetermineBondOrders(mol)
    except Exception as e:
        raise MolConstructionError(f"Bond perception failed: {e}")

    # Attempt sanitization (may fail for unusual QM structures)
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        # Return unsanitized mol - let caller decide how to handle
        pass

    return mol


def extract_properties(ccdata) -> Dict[str, Any]:
    """
    Extract properties from ccData for JSON storage.

    Args:
        ccdata: cclib ccData object

    Returns:
        Dict of property_name -> value (JSON-serializable)
    """
    properties = {}

    # Common cclib attributes to extract
    extractable = [
        # Energies
        'scfenergies',
        'mpenergies',
        'ccenergies',
        'freeenergy',
        'enthalpy',
        'entropy',
        'zpve',

        # Electronic structure
        'homos',
        'moenergies',
        'mosyms',

        # Geometry
        'atomcoords',
        'atomnos',
        'natom',

        # Frequencies
        'vibfreqs',
        'vibirs',
        'vibdisps',
        'vibramans',

        # Charges
        'atomcharges',
        'atomspins',

        # Optimization
        'geovalues',
        'geotargets',
        'optdone',

        # Orbitals
        'nbasis',
        'nmo',

        # Excited states
        'etenergies',
        'etoscs',
        'etsyms',
        'etsecs',

        # Polarizability
        'polarizabilities',

        # NMR
        'nmr_shielding',

        # Thermochemistry
        'temperature',
        'pressure',
    ]

    for attr in extractable:
        if hasattr(ccdata, attr):
            val = getattr(ccdata, attr)
            if val is not None:
                # Convert numpy arrays to lists for JSON
                if hasattr(val, 'tolist'):
                    val = val.tolist()
                # Handle nested numpy arrays in dicts
                elif isinstance(val, dict):
                    val = _convert_dict_arrays(val)
                properties[attr] = val

    return properties


def _convert_dict_arrays(d: dict) -> dict:
    """Convert numpy arrays in a dictionary to lists recursively."""
    result = {}
    for k, v in d.items():
        if hasattr(v, 'tolist'):
            result[k] = v.tolist()
        elif isinstance(v, dict):
            result[k] = _convert_dict_arrays(v)
        else:
            result[k] = v
    return result


def properties_to_json(properties: Dict[str, Any]) -> str:
    """
    Serialize properties dict to JSON string.

    Args:
        properties: Dict of property_name -> value

    Returns:
        JSON string
    """
    return json.dumps(properties)


def json_to_properties(json_str: str) -> Dict[str, Any]:
    """
    Deserialize JSON string to properties dict.

    Args:
        json_str: JSON string

    Returns:
        Dict of property_name -> value
    """
    if not json_str:
        return {}
    return json.loads(json_str)
