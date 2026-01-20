# ccreg - Computational Chemistry Registration

A registration system for computational chemistry calculations built on [lwreg](https://github.com/rinikerlab/lightweight-registration). Parses quantum mechanical (QM) output files with [cclib](https://cclib.github.io/) and links calculations to lwreg-registered molecules.

## Features

- **Register QM calculations** from Gaussian, ORCA, Psi4, NWChem, Q-Chem, GAMESS, and other programs supported by cclib
- **Link calculations to molecules** via lwreg's molecular registration system
- **Flexible querying** by method, basis set, charge, multiplicity, program, or molecule
- **Store parsed properties** (energies, frequencies, charges, etc.) as searchable JSON
- **Two-layer hash system** for both cross-molecule queries and duplicate detection
- **Automatic normalization** of method/functional and basis set names

## Installation

```bash
pip install ccreg
```

Or install from source:

```bash
git clone https://github.com/ghutchis/ccreg.git
cd ccreg
pip install -e .
```

### Dependencies

- [lwreg](https://github.com/rinikerlab/lightweight-registration) >= 0.2.0
- [cclib](https://cclib.github.io/) >= 1.8
- [RDKit](https://www.rdkit.org/)
- Click
- NumPy

## Quick Start

### Initialize the database

```bash
# If you have an existing lwreg database, ccreg can share it
ccreg --lwreg-config ./lwreg_config.json initdb --confirm yes

# Or create a standalone ccreg database
ccreg --config ./ccreg_config.json initdb --confirm yes
```

### Register a calculation

```bash
# Register a single calculation
ccreg register benzene_opt.log

# Override parsed metadata if needed
ccreg register water.out --method B3LYP --basis def2-SVP

# Link to an existing lwreg molecule
ccreg register conformer.log --molregno 42
```

### Bulk register

```bash
# Register all .log files in a directory
ccreg bulk-register ./calculations/

# Recursive search with custom pattern
ccreg bulk-register ./project/ --pattern "*.out" --recursive
```

### Query calculations

```bash
# Find all B3LYP/def2-SVP calculations
ccreg query --method B3LYP --basis def2-SVP

# Find all calculations for a molecule
ccreg query --molregno 42

# Find all ORCA calculations with specific charge
ccreg query --program ORCA --charge 0 --multiplicity 1
```

### Retrieve calculation details

```bash
# Get calculation details as JSON
ccreg retrieve --calc-id 1

# Multiple calculations
ccreg retrieve --calc-ids 1,2,3 --format table
```

### View statistics

```bash
ccreg counts
ccreg list-methods
ccreg list-basis-sets
ccreg list-programs
```

## Python API

```python
import ccreg

# Configure to use existing lwreg database
config = ccreg.configure_from_lwreg('./lwreg_config.json')

# Or use standalone config
config = ccreg.defaultConfig()
config['dbname'] = './my_calculations.sqlt'

# Initialize database
ccreg.initdb(config)

# Register a calculation
calc_id = ccreg.register(
    config=config,
    file_path='benzene_opt.log',
)

# Query for calculations
calc_ids = ccreg.query(
    config=config,
    method='B3LYP',
    basis_set='def2-SVP',
)

# Retrieve calculation details
data = ccreg.retrieve(
    config=config,
    calc_id=calc_id,
    include_properties=True,
)

# Access parsed properties
props = data[calc_id]['properties']
print(f"SCF Energy: {props['scfenergies'][-1]} eV")
```

## Configuration

### Configuration options

```python
config = {
    # Database settings
    "dbname": "./ccreg.sqlt",
    "dbtype": "sqlite3",  # or "postgresql"

    # lwreg integration
    "lwreg_config": None,       # Path or dict for lwreg config
    "use_same_db": True,        # Share database with lwreg
    "register_conformer": False, # Register geometry as lwreg conformer

    # Behavior
    "fail_on_duplicate": True,  # Fail or return existing ID
    "store_properties": True,   # Store parsed properties as JSON

    # Normalization
    "normalize_method": True,   # Normalize method names
    "normalize_basis": True,    # Normalize basis set names
}
```

### Environment variables

- `CCREG_CONFIG`: Path to ccreg configuration file

## Database Schema

### calculations table

| Column | Type | Description |
|--------|------|-------------|
| calc_id | INTEGER | Primary key |
| molregno | INTEGER | Foreign key to lwreg hashes |
| conf_id | INTEGER | Optional foreign key to lwreg conformers |
| calc_params_hash | TEXT | Hash of method+basis+charge+mult+program+version |
| full_calc_hash | TEXT | Unique hash including molregno |
| method | TEXT | Normalized method/functional name |
| basis_set | TEXT | Normalized basis set name |
| charge | INTEGER | Total charge |
| multiplicity | INTEGER | Spin multiplicity |
| program | TEXT | QM program name |
| program_version | TEXT | Program version |
| file_path | TEXT | Original file location |
| timestamp | DATETIME | Registration timestamp |

### calc_properties table

| Column | Type | Description |
|--------|------|-------------|
| calc_id | INTEGER | Foreign key to calculations |
| properties | TEXT/JSONB | JSON blob of parsed properties |

## Hash System

ccreg uses a two-layer hash system:

1. **calc_params_hash**: SHA256 of normalized method, basis set, charge, multiplicity, program, and version. This enables queries like "find all B3LYP/def2-SVP calculations" across different molecules.

2. **full_calc_hash**: SHA256 of calc_params_hash + molregno + conf_id. This ensures uniqueness - the same calculation on the same molecule/conformer won't be registered twice.

## Normalization

ccreg automatically normalizes method and basis set names for consistent hashing and querying:

| Input | Normalized |
|-------|------------|
| b3lyp, B3-LYP | B3LYP |
| m06-2x, m062x | M06-2X |
| 6-31g*, 6-31g(d) | 6-31G(d) |
| cc-pvdz | cc-pVDZ |
| def2-svp | def2-SVP |
| gaussian, g16 | Gaussian |
| orca | ORCA |

## Supported Programs

Any program supported by cclib:

- Gaussian (03, 09, 16)
- ORCA
- Psi4
- NWChem
- Q-Chem
- GAMESS (US and UK)
- Molpro
- Turbomole
- ADF
- Jaguar
- MOPAC
- Dalton
- CFOUR
- And more...

## License

MIT License - see [LICENSE](LICENSE) for details.

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## See Also

- [lwreg](https://github.com/rinikerlab/lightweight-registration) - Lightweight compound registration
- [cclib](https://cclib.github.io/) - Parsers for computational chemistry output files
- [RDKit](https://www.rdkit.org/) - Cheminformatics toolkit
