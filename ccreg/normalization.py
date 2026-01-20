# Copyright (c) 2026 Geoffrey Hutchison
# SPDX-License-Identifier: MIT
"""
Normalization utilities for method, basis set, and program names.

Provides canonical forms for common computational chemistry terms to ensure
consistent hashing and querying across different QM programs.
"""

# Method/functional name normalization
# Maps lowercase variants to canonical form
METHOD_ALIASES = {
    # DFT functionals - LDA
    'lda': 'LDA',
    'svwn': 'SVWN',
    'svwn5': 'SVWN5',

    # DFT functionals - GGA
    'blyp': 'BLYP',
    'bp86': 'BP86',
    'pbe': 'PBE',
    'pw91': 'PW91',

    # DFT functionals - meta-GGA
    'tpss': 'TPSS',
    'm06-l': 'M06-L',
    'm06l': 'M06-L',

    # DFT functionals - hybrid
    'b3lyp': 'B3LYP',
    'b3-lyp': 'B3LYP',
    'b3lyp-d3': 'B3LYP-D3',
    'b3lyp-d3bj': 'B3LYP-D3BJ',
    'pbe0': 'PBE0',
    'pbe1pbe': 'PBE0',
    'b97': 'B97',
    'b97-d': 'B97-D',
    'b97-d3': 'B97-D3',

    # DFT functionals - M0x family
    'm06': 'M06',
    'm06-2x': 'M06-2X',
    'm062x': 'M06-2X',
    'm06-hf': 'M06-HF',
    'm06hf': 'M06-HF',

    # DFT functionals - Minnesota
    'mn15': 'MN15',
    'mn15-l': 'MN15-L',

    # DFT functionals - range-separated
    'wb97x': 'wB97X',
    'wb97x-d': 'wB97X-D',
    'wb97x-d3': 'wB97X-D3',
    'wb97x-d3bj': 'wB97X-D3BJ',
    'wb97m-v': 'wB97M-V',
    'wb97m-d3bj': 'wB97M-D3BJ',
    'cam-b3lyp': 'CAM-B3LYP',
    'lc-wpbe': 'LC-wPBE',
    'lcwpbe': 'LC-wPBE',

    # DFT functionals - double hybrid
    'b2plyp': 'B2PLYP',
    'b2plyp-d3': 'B2PLYP-D3',
    'dsd-blyp': 'DSD-BLYP',

    # Wave function methods - HF
    'hf': 'HF',
    'rhf': 'HF',
    'uhf': 'UHF',
    'rohf': 'ROHF',

    # Wave function methods - MP
    'mp2': 'MP2',
    'mp3': 'MP3',
    'mp4': 'MP4',
    'scs-mp2': 'SCS-MP2',
    'ri-mp2': 'RI-MP2',

    # Wave function methods - CC
    'ccsd': 'CCSD',
    'ccsd(t)': 'CCSD(T)',
    'ccsdt': 'CCSD(T)',
    'dlpno-ccsd(t)': 'DLPNO-CCSD(T)',
    'dlpno-ccsdt': 'DLPNO-CCSD(T)',

    # Wave function methods - CI
    'cisd': 'CISD',
    'casscf': 'CASSCF',
    'caspt2': 'CASPT2',
    'nevpt2': 'NEVPT2',

    # Semi-empirical
    'pm3': 'PM3',
    'pm6': 'PM6',
    'pm7': 'PM7',
    'am1': 'AM1',
    'mndo': 'MNDO',
    'rm1': 'RM1',

    # xTB methods
    'gfn0-xtb': 'GFN0-xTB',
    'gfn0xtb': 'GFN0-xTB',
    'gfn1-xtb': 'GFN1-xTB',
    'gfn1xtb': 'GFN1-xTB',
    'gfn2-xtb': 'GFN2-xTB',
    'gfn2xtb': 'GFN2-xTB',
    'xtb': 'GFN2-xTB',
    'gfn-ff': 'GFN-FF',
    'gfnff': 'GFN-FF',
}

# Basis set name normalization
# Maps lowercase variants to canonical form
BASIS_ALIASES = {
    # Pople basis sets
    'sto-3g': 'STO-3G',
    '3-21g': '3-21G',
    '6-31g': '6-31G',
    '6-31g*': '6-31G(d)',
    '6-31g(d)': '6-31G(d)',
    '6-31g**': '6-31G(d,p)',
    '6-31g(d,p)': '6-31G(d,p)',
    '6-31+g': '6-31+G',
    '6-31+g*': '6-31+G(d)',
    '6-31+g(d)': '6-31+G(d)',
    '6-31+g**': '6-31+G(d,p)',
    '6-31+g(d,p)': '6-31+G(d,p)',
    '6-31++g**': '6-31++G(d,p)',
    '6-31++g(d,p)': '6-31++G(d,p)',
    '6-311g': '6-311G',
    '6-311g*': '6-311G(d)',
    '6-311g(d)': '6-311G(d)',
    '6-311g**': '6-311G(d,p)',
    '6-311g(d,p)': '6-311G(d,p)',
    '6-311+g*': '6-311+G(d)',
    '6-311+g(d)': '6-311+G(d)',
    '6-311+g**': '6-311+G(d,p)',
    '6-311+g(d,p)': '6-311+G(d,p)',
    '6-311++g**': '6-311++G(d,p)',
    '6-311++g(d,p)': '6-311++G(d,p)',
    '6-311+g(2d,p)': '6-311+G(2d,p)',
    '6-311+g(2d,2p)': '6-311+G(2d,2p)',
    '6-311++g(2d,2p)': '6-311++G(2d,2p)',
    '6-311++g(3df,3pd)': '6-311++G(3df,3pd)',

    # Dunning correlation-consistent basis sets
    'cc-pvdz': 'cc-pVDZ',
    'cc-pvtz': 'cc-pVTZ',
    'cc-pvqz': 'cc-pVQZ',
    'cc-pv5z': 'cc-pV5Z',
    'cc-pv6z': 'cc-pV6Z',
    'aug-cc-pvdz': 'aug-cc-pVDZ',
    'aug-cc-pvtz': 'aug-cc-pVTZ',
    'aug-cc-pvqz': 'aug-cc-pVQZ',
    'aug-cc-pv5z': 'aug-cc-pV5Z',

    # Core-valence
    'cc-pcvdz': 'cc-pCVDZ',
    'cc-pcvtz': 'cc-pCVTZ',
    'cc-pcvqz': 'cc-pCVQZ',
    'aug-cc-pcvdz': 'aug-cc-pCVDZ',
    'aug-cc-pcvtz': 'aug-cc-pCVTZ',
    'aug-cc-pcvqz': 'aug-cc-pCVQZ',

    # Karlsruhe def2 basis sets
    'def2-sv(p)': 'def2-SV(P)',
    'def2-svp': 'def2-SVP',
    'def2-svpd': 'def2-SVPD',
    'def2-tzvp': 'def2-TZVP',
    'def2-tzvpd': 'def2-TZVPD',
    'def2-tzvpp': 'def2-TZVPP',
    'def2-tzvppd': 'def2-TZVPPD',
    'def2-qzvp': 'def2-QZVP',
    'def2-qzvpd': 'def2-QZVPD',
    'def2-qzvpp': 'def2-QZVPP',
    'def2-qzvppd': 'def2-QZVPPD',

    # Jensen polarization-consistent
    'pc-0': 'pc-0',
    'pc-1': 'pc-1',
    'pc-2': 'pc-2',
    'pc-3': 'pc-3',
    'pc-4': 'pc-4',
    'aug-pc-0': 'aug-pc-0',
    'aug-pc-1': 'aug-pc-1',
    'aug-pc-2': 'aug-pc-2',
    'aug-pc-3': 'aug-pc-3',
    'aug-pc-4': 'aug-pc-4',

    # Auxiliary basis sets (for RI)
    'def2-svp/j': 'def2-SVP/J',
    'def2-tzvp/j': 'def2-TZVP/J',
    'def2-qzvp/j': 'def2-QZVP/J',
    'def2-svp/c': 'def2-SVP/C',
    'def2-tzvp/c': 'def2-TZVP/C',
    'def2-qzvp/c': 'def2-QZVP/C',

    # LANL effective core potentials
    'lanl2dz': 'LANL2DZ',
    'lanl2tz': 'LANL2TZ',
    'lanl08': 'LANL08',

    # Stuttgart ECPs
    'sdd': 'SDD',
    'mdf': 'MDF',
}

# Program name normalization
PROGRAM_ALIASES = {
    'gaussian': 'Gaussian',
    'gaussian03': 'Gaussian',
    'gaussian09': 'Gaussian',
    'gaussian16': 'Gaussian',
    'g03': 'Gaussian',
    'g09': 'Gaussian',
    'g16': 'Gaussian',

    'orca': 'ORCA',

    'psi4': 'Psi4',
    'psi': 'Psi4',

    'nwchem': 'NWChem',

    'qchem': 'Q-Chem',
    'q-chem': 'Q-Chem',

    'gamess': 'GAMESS',
    'gamess-us': 'GAMESS',
    'gamess-uk': 'GAMESS-UK',
    'firefly': 'Firefly',

    'molpro': 'Molpro',

    'turbomole': 'Turbomole',

    'terachem': 'TeraChem',

    'dalton': 'Dalton',

    'adf': 'ADF',

    'jaguar': 'Jaguar',

    'mopac': 'MOPAC',

    'xtb': 'xTB',

    'cfour': 'CFOUR',
    'aces': 'CFOUR',

    'mrcc': 'MRCC',

    'molcas': 'Molcas',
    'openmolcas': 'OpenMolcas',
}


def normalize_method(method: str, config: dict = None) -> str:
    """
    Normalize method/functional name to canonical form.

    Args:
        method: Method name to normalize
        config: Optional config dict; if normalize_method=False, returns unchanged

    Returns:
        Normalized method name, or original if not in alias table
    """
    if method is None:
        return None
    if config and not config.get('normalize_method', True):
        return method
    return METHOD_ALIASES.get(method.lower(), method)


def normalize_basis(basis: str, config: dict = None) -> str:
    """
    Normalize basis set name to canonical form.

    Args:
        basis: Basis set name to normalize
        config: Optional config dict; if normalize_basis=False, returns unchanged

    Returns:
        Normalized basis set name, or original if not in alias table
    """
    if basis is None:
        return None
    if config and not config.get('normalize_basis', True):
        return basis
    return BASIS_ALIASES.get(basis.lower(), basis)


def normalize_program(program: str) -> str:
    """
    Normalize program name to canonical form.

    Args:
        program: Program name to normalize

    Returns:
        Normalized program name, or original if not in alias table
    """
    if program is None:
        return None
    return PROGRAM_ALIASES.get(program.lower(), program)
