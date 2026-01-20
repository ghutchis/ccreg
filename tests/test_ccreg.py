# Copyright (c) 2026 Geoffrey Hutchison
# SPDX-License-Identifier: MIT
"""
Unit tests for ccreg - Computational Chemistry Registration.
"""

import pytest
import tempfile
import os
import json
import numpy as np

# Import ccreg modules
import ccreg
from ccreg import (
    RegistrationFailureReasons,
    compute_calc_params_hash,
    compute_full_calc_hash,
    normalize_method,
    normalize_basis,
    normalize_program,
)
from ccreg.parsers import (
    extract_metadata,
    fill_missing_metadata,
    _build_mol_from_xyz,
    extract_properties,
    properties_to_json,
    json_to_properties,
)
from ccreg import utils


class TestNormalization:
    """Test method, basis set, and program normalization."""

    def test_normalize_method_dft(self):
        """Test DFT functional normalization."""
        assert normalize_method('b3lyp') == 'B3LYP'
        assert normalize_method('B3LYP') == 'B3LYP'
        assert normalize_method('b3-lyp') == 'B3LYP'
        assert normalize_method('pbe0') == 'PBE0'
        assert normalize_method('m06-2x') == 'M06-2X'
        assert normalize_method('m062x') == 'M06-2X'
        assert normalize_method('wb97x-d3') == 'wB97X-D3'

    def test_normalize_method_wavefunction(self):
        """Test wavefunction method normalization."""
        assert normalize_method('hf') == 'HF'
        assert normalize_method('mp2') == 'MP2'
        assert normalize_method('ccsd(t)') == 'CCSD(T)'
        assert normalize_method('dlpno-ccsd(t)') == 'DLPNO-CCSD(T)'

    def test_normalize_method_semiempirical(self):
        """Test semi-empirical method normalization."""
        assert normalize_method('pm6') == 'PM6'
        assert normalize_method('gfn2-xtb') == 'GFN2-xTB'
        assert normalize_method('gfn2xtb') == 'GFN2-xTB'

    def test_normalize_method_unknown(self):
        """Test that unknown methods are returned unchanged."""
        assert normalize_method('UnknownMethod') == 'UnknownMethod'
        assert normalize_method('CUSTOM-FUNC') == 'CUSTOM-FUNC'

    def test_normalize_method_none(self):
        """Test None handling."""
        assert normalize_method(None) is None

    def test_normalize_method_config_disabled(self):
        """Test normalization can be disabled via config."""
        config = {'normalize_method': False}
        assert normalize_method('b3lyp', config) == 'b3lyp'

    def test_normalize_basis_pople(self):
        """Test Pople basis set normalization."""
        assert normalize_basis('6-31g*') == '6-31G(d)'
        assert normalize_basis('6-31g(d)') == '6-31G(d)'
        assert normalize_basis('6-31g**') == '6-31G(d,p)'
        assert normalize_basis('6-311+g*') == '6-311+G(d)'

    def test_normalize_basis_dunning(self):
        """Test Dunning basis set normalization."""
        assert normalize_basis('cc-pvdz') == 'cc-pVDZ'
        assert normalize_basis('aug-cc-pvtz') == 'aug-cc-pVTZ'

    def test_normalize_basis_def2(self):
        """Test Karlsruhe def2 basis set normalization."""
        assert normalize_basis('def2-svp') == 'def2-SVP'
        assert normalize_basis('def2-tzvp') == 'def2-TZVP'
        assert normalize_basis('def2-qzvpp') == 'def2-QZVPP'

    def test_normalize_basis_unknown(self):
        """Test unknown basis sets are returned unchanged."""
        assert normalize_basis('custom-basis') == 'custom-basis'

    def test_normalize_program(self):
        """Test program name normalization."""
        assert normalize_program('gaussian') == 'Gaussian'
        assert normalize_program('g16') == 'Gaussian'
        assert normalize_program('orca') == 'ORCA'
        assert normalize_program('psi4') == 'Psi4'
        assert normalize_program('nwchem') == 'NWChem'
        assert normalize_program('q-chem') == 'Q-Chem'

    def test_normalize_program_unknown(self):
        """Test unknown programs are returned unchanged."""
        assert normalize_program('CustomQM') == 'CustomQM'


class TestHashComputation:
    """Test hash computation functions."""

    def test_calc_params_hash_deterministic(self):
        """Test that hash computation is deterministic."""
        hash1 = compute_calc_params_hash(
            method='B3LYP',
            basis_set='def2-SVP',
            charge=0,
            multiplicity=1,
            program='ORCA',
            program_version='5.0.0',
        )
        hash2 = compute_calc_params_hash(
            method='B3LYP',
            basis_set='def2-SVP',
            charge=0,
            multiplicity=1,
            program='ORCA',
            program_version='5.0.0',
        )
        assert hash1 == hash2

    def test_calc_params_hash_normalization(self):
        """Test that normalization is applied in hash computation."""
        hash1 = compute_calc_params_hash(
            method='b3lyp',
            basis_set='def2-svp',
            charge=0,
            multiplicity=1,
            program='orca',
        )
        hash2 = compute_calc_params_hash(
            method='B3LYP',
            basis_set='def2-SVP',
            charge=0,
            multiplicity=1,
            program='ORCA',
        )
        assert hash1 == hash2

    def test_calc_params_hash_different_methods(self):
        """Test different methods produce different hashes."""
        hash1 = compute_calc_params_hash(
            method='B3LYP',
            basis_set='def2-SVP',
            charge=0,
            multiplicity=1,
            program='ORCA',
        )
        hash2 = compute_calc_params_hash(
            method='PBE0',
            basis_set='def2-SVP',
            charge=0,
            multiplicity=1,
            program='ORCA',
        )
        assert hash1 != hash2

    def test_full_calc_hash(self):
        """Test full calculation hash includes molregno."""
        params_hash = compute_calc_params_hash(
            method='B3LYP',
            basis_set='def2-SVP',
            charge=0,
            multiplicity=1,
            program='ORCA',
        )

        full_hash1 = compute_full_calc_hash(params_hash, molregno=1)
        full_hash2 = compute_full_calc_hash(params_hash, molregno=2)

        assert full_hash1 != full_hash2
        assert full_hash1 != params_hash

    def test_full_calc_hash_with_conf_id(self):
        """Test full calculation hash includes conf_id when provided."""
        params_hash = compute_calc_params_hash(
            method='B3LYP',
            basis_set='def2-SVP',
            charge=0,
            multiplicity=1,
            program='ORCA',
        )

        full_hash1 = compute_full_calc_hash(params_hash, molregno=1, conf_id=1)
        full_hash2 = compute_full_calc_hash(params_hash, molregno=1, conf_id=2)
        full_hash3 = compute_full_calc_hash(params_hash, molregno=1)

        assert full_hash1 != full_hash2
        assert full_hash1 != full_hash3


class TestMetadataHandling:
    """Test metadata extraction and filling."""

    def test_fill_missing_metadata_all_provided(self):
        """Test when all metadata is provided by overrides."""
        metadata = {}
        result = fill_missing_metadata(
            metadata,
            method='B3LYP',
            basis_set='def2-SVP',
            charge=0,
            multiplicity=1,
            program='ORCA',
            program_version='5.0.0',
        )

        assert result['method'] == 'B3LYP'
        assert result['basis_set'] == 'def2-SVP'
        assert result['charge'] == 0
        assert result['multiplicity'] == 1
        assert result['program'] == 'ORCA'
        assert result['program_version'] == '5.0.0'

    def test_fill_missing_metadata_from_parsed(self):
        """Test metadata from parsed file is used."""
        metadata = {
            'method': 'PBE',
            'basis_set': '6-31G(d)',
            'charge': -1,
            'multiplicity': 2,
            'program': 'Gaussian',
            'program_version': '16',
        }
        result = fill_missing_metadata(metadata)

        assert result['method'] == 'PBE'
        assert result['basis_set'] == '6-31G(d)'
        assert result['charge'] == -1
        assert result['multiplicity'] == 2

    def test_fill_missing_metadata_override_priority(self):
        """Test that explicit overrides take priority."""
        metadata = {
            'method': 'PBE',
            'basis_set': '6-31G(d)',
        }
        result = fill_missing_metadata(
            metadata,
            method='B3LYP',
        )

        assert result['method'] == 'B3LYP'  # Override wins
        assert result['basis_set'] == '6-31G(d)'  # From parsed

    def test_fill_missing_metadata_defaults(self):
        """Test default values are used when nothing provided."""
        result = fill_missing_metadata({})

        assert result['method'] == 'unknown'
        assert result['basis_set'] == 'unknown'
        assert result['charge'] == 0
        assert result['multiplicity'] == 1
        assert result['program'] == 'unknown'


class TestMolConstruction:
    """Test RDKit molecule construction from coordinates."""

    def test_build_mol_from_xyz_water(self):
        """Test building water molecule from xyz data."""
        atomnos = np.array([8, 1, 1])  # O, H, H
        coords = np.array([
            [0.0000, 0.0000, 0.1173],
            [0.0000, 0.7572, -0.4692],
            [0.0000, -0.7572, -0.4692],
        ])

        mol = _build_mol_from_xyz(atomnos, coords)

        assert mol is not None
        assert mol.GetNumAtoms() == 3
        assert mol.GetNumConformers() == 1

    def test_build_mol_from_xyz_methane(self):
        """Test building methane molecule from xyz data."""
        atomnos = np.array([6, 1, 1, 1, 1])  # C, H, H, H, H
        coords = np.array([
            [0.0000, 0.0000, 0.0000],
            [0.6276, 0.6276, 0.6276],
            [0.6276, -0.6276, -0.6276],
            [-0.6276, 0.6276, -0.6276],
            [-0.6276, -0.6276, 0.6276],
        ])

        mol = _build_mol_from_xyz(atomnos, coords)

        assert mol is not None
        assert mol.GetNumAtoms() == 5


class TestPropertyHandling:
    """Test property extraction and serialization."""

    def test_properties_to_json(self):
        """Test JSON serialization of properties."""
        properties = {
            'scfenergies': [-75.123, -75.456],
            'charge': 0,
            'natom': 3,
        }

        json_str = properties_to_json(properties)
        assert isinstance(json_str, str)

        # Should be valid JSON
        parsed = json.loads(json_str)
        assert parsed['charge'] == 0
        assert parsed['natom'] == 3

    def test_json_to_properties(self):
        """Test JSON deserialization of properties."""
        json_str = '{"scfenergies": [-75.123], "charge": 0}'

        properties = json_to_properties(json_str)

        assert properties['scfenergies'] == [-75.123]
        assert properties['charge'] == 0

    def test_json_to_properties_empty(self):
        """Test handling of empty JSON."""
        assert json_to_properties('') == {}
        assert json_to_properties(None) == {}


class TestDatabaseOperations:
    """Test database initialization and operations."""

    @pytest.fixture
    def temp_db(self):
        """Create a temporary database for testing."""
        with tempfile.NamedTemporaryFile(suffix='.sqlt', delete=False) as f:
            db_path = f.name

        config = {
            'dbname': db_path,
            'dbtype': 'sqlite3',
            'use_same_db': False,
            'lwreg_config': {
                'dbname': db_path,
                'dbtype': 'sqlite3',
            },
        }

        yield config, db_path

        # Cleanup
        utils._clear_cached_connection()
        if os.path.exists(db_path):
            os.unlink(db_path)

    def test_initdb(self, temp_db):
        """Test database initialization."""
        config, db_path = temp_db

        # Initialize lwreg first
        import lwreg
        lwreg.utils._initdb(config=config['lwreg_config'], confirm=True)

        # Initialize ccreg
        result = utils._initdb(config=config, confirm=True)
        assert result is True

        # Check tables exist
        cn = utils.connect(config)
        curs = cn.cursor()

        curs.execute("SELECT name FROM sqlite_master WHERE type='table'")
        tables = [row[0] for row in curs.fetchall()]

        assert 'cc_registration_metadata' in tables
        assert 'calculations' in tables
        assert 'calc_properties' in tables

    def test_registration_counts_empty(self, temp_db):
        """Test registration counts on empty database."""
        config, db_path = temp_db

        # Initialize databases
        import lwreg
        lwreg.utils._initdb(config=config['lwreg_config'], confirm=True)
        utils._initdb(config=config, confirm=True)

        mol_count, calc_count = utils.registration_counts(config)
        assert mol_count == 0
        assert calc_count == 0


class TestFailureReasons:
    """Test registration failure reason enum."""

    def test_failure_reasons_exist(self):
        """Test all expected failure reasons exist."""
        assert hasattr(RegistrationFailureReasons, 'PARSE_FAILURE')
        assert hasattr(RegistrationFailureReasons, 'INVALID_FILE')
        assert hasattr(RegistrationFailureReasons, 'MISSING_GEOMETRY')
        assert hasattr(RegistrationFailureReasons, 'MOL_CONSTRUCTION_FAILURE')
        assert hasattr(RegistrationFailureReasons, 'LWREG_FAILURE')
        assert hasattr(RegistrationFailureReasons, 'DUPLICATE')
        assert hasattr(RegistrationFailureReasons, 'DB_ERROR')

    def test_failure_reasons_are_enum(self):
        """Test failure reasons are enum members."""
        import enum
        assert isinstance(RegistrationFailureReasons.PARSE_FAILURE, enum.Enum)


class TestConfiguration:
    """Test configuration handling."""

    def test_default_config(self):
        """Test default configuration values."""
        config = ccreg.defaultConfig()

        assert 'dbname' in config
        assert 'dbtype' in config
        assert config['dbtype'] == 'sqlite3'
        assert 'use_same_db' in config
        assert config['use_same_db'] is True
        assert 'fail_on_duplicate' in config
        assert config['fail_on_duplicate'] is True

    def test_configure_from_lwreg(self):
        """Test configuration from lwreg config."""
        lwreg_config = {
            'dbname': '/path/to/db.sqlt',
            'dbtype': 'sqlite3',
        }

        config = ccreg.configure_from_lwreg(lwreg_config)

        assert config['dbname'] == '/path/to/db.sqlt'
        assert config['dbtype'] == 'sqlite3'
        assert config['lwreg_config'] == lwreg_config


if __name__ == '__main__':
    pytest.main([__file__, '-v'])
