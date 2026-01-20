#!/usr/bin/env python
# Copyright (c) 2026 Geoffrey Hutchison
# SPDX-License-Identifier: MIT
"""
CLI interface for ccreg - Computational Chemistry Registration.
"""

import click
import json
import logging
import os
import sys
import glob

from . import utils
from . import __version__


@click.group(invoke_without_command=True)
@click.version_option(version=__version__, prog_name='ccreg')
@click.option('--config', default='', help='Path to ccreg config file')
@click.option('--lwreg-config', default='', help='Path to lwreg config file')
@click.pass_context
def cli(ctx, config='', lwreg_config=''):
    """ccreg - Computational Chemistry Registration CLI

    Register, query, and retrieve computational chemistry calculations.
    Built on top of lwreg for molecular registration and cclib for parsing.

    \b
    Commands:
      initdb          Initialize the database tables
      register        Register a single calculation from a QM output file
      bulk-register   Register multiple calculations from a directory
      query           Search for calculations by criteria
      retrieve        Get detailed calculation data
      counts          Show registration statistics
      list-methods    List all registered methods/functionals
      list-basis-sets List all registered basis sets
      list-programs   List all registered QM programs

    \b
    Configuration:
      Set CCREG_CONFIG environment variable or use --config option
      to specify the configuration file path.

    \b
    Examples:
      ccreg register benzene.log
      ccreg query --method B3LYP --basis def2-SVP
      ccreg retrieve --calc-id 1
    """
    # Show help if no command provided
    if ctx.invoked_subcommand is None:
        click.echo(ctx.get_help())
        return

    if config == '' and 'CCREG_CONFIG' in os.environ:
        config = os.environ['CCREG_CONFIG']

    if config:
        utils._configure(filename=config)
    elif lwreg_config:
        cfg = utils.configure_from_lwreg(lwreg_config)
        utils.set_default_config(cfg)


@cli.command()
@click.option('--confirm', default='no', help='Confirm database initialization (yes/no)')
def initdb(confirm='no'):
    """Initialize the ccreg database tables.

    WARNING: This will destroy any existing ccreg data in the database.
    Use --confirm yes to proceed.
    """
    if confirm != 'yes':
        click.echo("initdb not confirmed, aborting")
        click.echo("Use --confirm yes to initialize the database")
        return
    utils._initdb(confirm=True)
    click.echo("ccreg database initialized")


@cli.command()
@click.argument('file_path', type=click.Path(exists=True))
@click.option('--molregno', type=int, default=None,
              help='Existing lwreg molregno to link to')
@click.option('--smiles', default=None,
              help='SMILES for molecule registration (if mol not in file)')
@click.option('--method', default=None,
              help='Override calculation method/functional')
@click.option('--basis', default=None,
              help='Override basis set')
@click.option('--charge', type=int, default=None,
              help='Override total charge')
@click.option('--multiplicity', type=int, default=None,
              help='Override spin multiplicity')
@click.option('--program', default=None,
              help='Override program name')
@click.option('--program-version', default=None,
              help='Override program version')
@click.option('--fail-on-duplicate/--no-fail-on-duplicate', default=True,
              help='Fail or return existing ID on duplicate')
@click.option('--register-conformer/--no-register-conformer', default=False,
              help='Register geometry as lwreg conformer')
@click.option('--no-verbose', default=False, is_flag=True,
              help='Suppress output')
def register(file_path, molregno, smiles, method, basis, charge, multiplicity,
             program, program_version, fail_on_duplicate, register_conformer, no_verbose):
    """Register a computational chemistry calculation.

    FILE_PATH is the path to a QM output file (Gaussian, ORCA, Psi4, etc.)
    that will be parsed with cclib.

    Examples:

        ccreg register benzene_opt.log

        ccreg register water.out --method B3LYP --basis def2-SVP

        ccreg register complex.log --molregno 42
    """
    try:
        result = utils.register(
            file_path=file_path,
            molregno=molregno,
            smiles=smiles,
            method=method,
            basis_set=basis,
            charge=charge,
            multiplicity=multiplicity,
            program=program,
            program_version=program_version,
            fail_on_duplicate=fail_on_duplicate,
            register_conformer=register_conformer,
            no_verbose=no_verbose,
        )

        if isinstance(result, utils.RegistrationFailureReasons):
            click.echo(f"Registration failed: {result.name}", err=True)
            sys.exit(1)

        if not no_verbose:
            click.echo(f"Registered calculation: calc_id={result}")

    except utils._violations:
        logging.error("Calculation already registered")
        sys.exit(1)


@cli.command('bulk-register')
@click.argument('directory', type=click.Path(exists=True))
@click.option('--pattern', default='*.log',
              help='File pattern to match (default: *.log)')
@click.option('--recursive/--no-recursive', default=False,
              help='Search recursively in subdirectories')
@click.option('--fail-on-duplicate/--no-fail-on-duplicate', default=False,
              help='Fail or skip on duplicate')
@click.option('--progress/--no-progress', default=True,
              help='Show progress bar')
def bulk_register(directory, pattern, recursive, fail_on_duplicate, progress):
    """Bulk register calculations from a directory.

    DIRECTORY is the path to search for QM output files.

    Examples:

        ccreg bulk-register ./calculations/

        ccreg bulk-register ./project/ --pattern "*.out" --recursive

        ccreg bulk-register ./data/ --pattern "*.g09" --no-progress
    """
    if recursive:
        files = glob.glob(os.path.join(directory, '**', pattern), recursive=True)
    else:
        files = glob.glob(os.path.join(directory, pattern))

    if not files:
        click.echo(f"No files matching '{pattern}' found in {directory}")
        return

    click.echo(f"Found {len(files)} files to process")

    results = utils.bulk_register(
        file_paths=files,
        fail_on_duplicate=fail_on_duplicate,
        show_progress=progress,
    )

    success = sum(1 for r in results if not isinstance(r, utils.RegistrationFailureReasons))
    failures = len(results) - success
    click.echo(f"Registered: {success}, Failed: {failures}")

    # Report failure types
    if failures > 0:
        failure_counts = {}
        for r in results:
            if isinstance(r, utils.RegistrationFailureReasons):
                name = r.name
                failure_counts[name] = failure_counts.get(name, 0) + 1
        for name, count in sorted(failure_counts.items()):
            click.echo(f"  {name}: {count}")


@cli.command()
@click.option('--calc-id', type=int, default=None,
              help='Query by calculation ID')
@click.option('--molregno', type=int, default=None,
              help='Query by molecule registry number')
@click.option('--method', default=None,
              help='Query by method/functional')
@click.option('--basis', default=None,
              help='Query by basis set')
@click.option('--program', default=None,
              help='Query by QM program')
@click.option('--charge', type=int, default=None,
              help='Query by total charge')
@click.option('--multiplicity', type=int, default=None,
              help='Query by spin multiplicity')
@click.option('--no-verbose', default=False, is_flag=True,
              help='Suppress verbose output')
def query(calc_id, molregno, method, basis, program, charge, multiplicity, no_verbose):
    """Query for registered calculations.

    Search by any combination of criteria. Multiple criteria are AND'd together.

    Examples:

        ccreg query --method B3LYP --basis def2-SVP

        ccreg query --molregno 42

        ccreg query --program ORCA --charge 0 --multiplicity 1
    """
    results = utils.query(
        calc_id=calc_id,
        molregno=molregno,
        method=method,
        basis_set=basis,
        program=program,
        charge=charge,
        multiplicity=multiplicity,
        no_verbose=no_verbose,
    )

    if results:
        click.echo(' '.join(str(x) for x in results))
    else:
        click.echo('not found')


@cli.command()
@click.option('--calc-id', type=int, default=None,
              help='Retrieve specific calculation')
@click.option('--calc-ids', default=None,
              help='Comma-separated list of calc_ids')
@click.option('--include-properties/--no-include-properties', default=True,
              help='Include parsed properties')
@click.option('--format', 'output_format', type=click.Choice(['json', 'table']), default='json',
              help='Output format')
@click.option('--no-verbose', default=False, is_flag=True)
def retrieve(calc_id, calc_ids, include_properties, output_format, no_verbose):
    """Retrieve calculation details.

    Examples:

        ccreg retrieve --calc-id 1

        ccreg retrieve --calc-ids 1,2,3 --format table

        ccreg retrieve --calc-id 5 --no-include-properties
    """
    if calc_ids:
        calc_ids = [int(x.strip()) for x in calc_ids.split(',')]

    if calc_id is None and calc_ids is None:
        click.echo("Error: Either --calc-id or --calc-ids must be provided", err=True)
        sys.exit(1)

    results = utils.retrieve(
        calc_id=calc_id,
        calc_ids=calc_ids,
        include_properties=include_properties,
        no_verbose=True,  # We'll handle output ourselves
    )

    if not results:
        click.echo('not found')
        return

    if output_format == 'json':
        # Convert to JSON-serializable format (exclude non-serializable objects)
        output = {}
        for cid, data in results.items():
            output[cid] = {k: v for k, v in data.items() if k != 'mol'}
            # Convert timestamp to string if present
            if 'timestamp' in output[cid] and output[cid]['timestamp'] is not None:
                output[cid]['timestamp'] = str(output[cid]['timestamp'])
        click.echo(json.dumps(output, indent=2))
    else:
        # Table format
        for cid, data in results.items():
            click.echo(f"calc_id: {cid}")
            for k, v in data.items():
                if k == 'properties':
                    click.echo(f"  properties: {len(v)} items" if v else "  properties: none")
                elif k != 'mol':
                    click.echo(f"  {k}: {v}")
            click.echo()


@cli.command()
def counts():
    """Show registration counts.

    Displays the number of unique molecules and total calculations
    registered in the database.
    """
    mol_count, calc_count = utils.registration_counts()
    click.echo(f"Molecules: {mol_count}")
    click.echo(f"Calculations: {calc_count}")


@cli.command('list-methods')
def list_methods():
    """List all registered methods/functionals."""
    config = utils._configure()
    cn = utils.connect(config)
    curs = cn.cursor()
    curs.execute(f'SELECT DISTINCT method FROM {utils.calculationsTableName} ORDER BY method')
    methods = [row[0] for row in curs.fetchall() if row[0]]
    if methods:
        for m in methods:
            click.echo(m)
    else:
        click.echo('No methods registered')


@cli.command('list-basis-sets')
def list_basis_sets():
    """List all registered basis sets."""
    config = utils._configure()
    cn = utils.connect(config)
    curs = cn.cursor()
    curs.execute(f'SELECT DISTINCT basis_set FROM {utils.calculationsTableName} ORDER BY basis_set')
    basis_sets = [row[0] for row in curs.fetchall() if row[0]]
    if basis_sets:
        for b in basis_sets:
            click.echo(b)
    else:
        click.echo('No basis sets registered')


@cli.command('list-programs')
def list_programs():
    """List all registered QM programs."""
    config = utils._configure()
    cn = utils.connect(config)
    curs = cn.cursor()
    curs.execute(f'SELECT DISTINCT program FROM {utils.calculationsTableName} ORDER BY program')
    programs = [row[0] for row in curs.fetchall() if row[0]]
    if programs:
        for p in programs:
            click.echo(p)
    else:
        click.echo('No programs registered')


if __name__ == '__main__':
    cli()
