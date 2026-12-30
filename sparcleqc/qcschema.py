"""
QCSchema version of the Psi4 input files, for QCEngine and QCArchive.

The elements of the point charges are kept under extras. Programs ignore extras, so
they do not change the computation.
"""

import json
import os
import warnings
from typing import Dict, List, Optional

import pandas as pd
import parmed as pmd
from parmed.charmm import CharmmParameterSet

BOHR_TO_ANGSTROM = 0.52917721067  # CODATA 2014, as in the Psi4 input files


def topology_atomic_numbers(topology_path: str, charmm_files: Optional[List[str]] = None) -> List[int]:
    """
    Reads the atomic number of every atom from an Amber or CHARMM topology.
    Atom names are not used, because they are ambiguous (CA is a carbon or a calcium).

    Parameters
    ----------
    topology_path: str
        path to the prmtop or psf
    charmm_files: List[str] or None
        paths to the prm and rtf, for a psf

    Returns
    -------
    numbers: List[int]
        atomic numbers in the order of the topology. 0 for extra points and for
        atoms whose element is not certain, see psf_atomic_number.
    """
    if topology_path.endswith('.psf'):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            types = CharmmParameterSet(*(charmm_files or [])).atom_types_str
        return [psf_atomic_number(atom, types) for atom in pmd.load_file(topology_path).atoms]
    return [max(atom.atomic_number, 0) for atom in pmd.load_file(topology_path).atoms]


def psf_atomic_number(atom: pmd.Atom, types: Dict[str, pmd.AtomType]) -> int:
    """
    Finds the element of a psf atom. A psf has masses but no elements, and hydrogen mass
    repartitioning can make a nitrogen as heavy as a carbon. The masses of the atom types
    do not have this problem.

    Parameters
    ----------
    atom: pmd.Atom
        atom of the psf
    types: Dict[str, pmd.AtomType]
        atom types of the prm and rtf

    Returns
    -------
    number: int
        Atomic number from the atom type, or 0 without a mass. For a type that is not in
        the files (water, for example) it is from the mass, or 0 if that mass matches no
        element or can be repartitioned.
    """
    if atom.mass == 0:  # lone pairs and dummies; an rtf can call them hydrogen
        return 0
    if atom.type in types:
        return max(types[atom.type].atomic_number, 0)
    if any(1.1 < neighbor.mass < 5 for neighbor in [atom, *atom.bond_partners]):
        return 0
    number = max(atom.atomic_number, 0)  # the element with the closest mass
    if number and abs(pmd.periodic_table.Mass[pmd.periodic_table.Element[number]] - atom.mass) > 0.1:
        return 0
    return number


def external_atomic_numbers(mm_env: List[str], df: pd.DataFrame, with_HL: Dict[str, List[int]], topology_numbers: List[int]) -> List[int]:
    """
    Finds the element of every point charge

    Parameters
    ----------
    mm_env: List[str]
        list of the charges along with xyz coords
    df: pd.DataFrame
        dataframe containing all atoms in the system, indexed by CX_PDB_ID
    with_HL: Dict[str, List[int]]
        Dictionary with key of the region and value with a list of atoms in that region
    topology_numbers: List[int]
        atomic numbers in the order of the mol2

    Returns
    -------
    numbers: List[int]
        One atomic number per charge. 0 for charges that are no atoms (midpoints of
        cut bonds and extra points of water) and for M1 atoms, because the link
        hydrogen of the QM region stands in their place.
    """
    M1_atoms = [idx for key, atoms in with_HL.items() if key.startswith('M1_') for idx in atoms]
    atoms = df[df['MOL2_ID'].notna() & ~df.index.isin(M1_atoms)]
    element_at = {
        (float(x), float(y), float(z)): topology_numbers[int(mol2_id) - 1]
        for mol2_id, x, y, z in zip(atoms['MOL2_ID'], atoms['X'], atoms['Y'], atoms['Z'])
    }
    values = [float(value) for value in mm_env]
    return [element_at.get(tuple(values[n+1:n+4]), 0) for n in range(0, len(values), 4)]


def read_atomic_numbers(mm_env: Optional[List[str]], topology_path: str, charmm_files: Optional[List[str]] = None) -> Optional[List[int]]:
    """
    Finds the element of every point charge from the files in the working directory

    Parameters
    ----------
    mm_env: List[str] or None
        list of the charges along with xyz coords
    topology_path: str
        path to the prmtop or psf that the mol2 was made from
    charmm_files: List[str] or None
        paths to the prm and rtf, for a psf. Relative paths start at the parent directory,
        where the input file is

    Returns
    -------
    numbers: List[int] or None
        see external_atomic_numbers
    """
    if mm_env is None:
        return None
    df = pd.read_csv('dataframe.csv', index_col=['CX_PDB_ID'])
    with open('with_HL.dat', 'r') as dictfile:
        with_HL = json.load(dictfile)
    paths = [os.path.join('..', path) for path in charmm_files or []]  # absolute paths stay as they are
    return external_atomic_numbers(mm_env, df, with_HL, topology_atomic_numbers(topology_path, paths))


def qcschema_molecule(monomers: List[tuple]) -> Dict:
    """
    Makes a QCSchema molecule with one fragment per monomer

    Parameters
    ----------
    monomers: List[tuple]
        charge and list of the element names along with xyz coords of each monomer.
        Names of ghost atoms start with @

    Returns
    -------
    molecule: Dict
        QCSchema molecule, fixed in space because of the point charges
    """
    symbols, geometry, real, fragments = [], [], [], []
    for _, atoms in monomers:
        first = len(symbols)
        for n in range(0, len(atoms), 4):
            real.append(not atoms[n].startswith('@'))
            symbols.append(atoms[n].lstrip('@').capitalize())
            geometry += [float(x) / BOHR_TO_ANGSTROM for x in atoms[n+1:n+4]]
        fragments.append(list(range(first, len(symbols))))
    charges = [float(charge) for charge, _ in monomers]
    return {
        'schema_name': 'qcschema_molecule',
        'schema_version': 2,
        'symbols': symbols,
        'geometry': geometry,
        'real': real,
        'fragments': fragments,
        'fragment_charges': charges,
        'fragment_multiplicities': [1] * len(monomers),
        'molecular_charge': sum(charges),
        'molecular_multiplicity': 1,
        'fix_com': True,
        'fix_orientation': True,
        'fix_symmetry': 'c1',
    }


def write_qcschema_file(filepath: str, qm_lig, c_ligand: str, qm_pro, c_QM: str, mm_env, mm_numbers, method: str, basis_set: str, psi4_options: Dict, do_fsapt=None) -> None:
    """
    Writes the computation of a Psi4 input file as a QCSchema AtomicInput

    Parameters
    ----------
    filepath: str
        file to write
    qm_lig, qm_pro: List[str] or None
        element names along with xyz coords
    c_ligand, c_QM: str
        charges of the ligand and of the QM protein
    mm_env: List[str] or None
        list of the charges along with xyz coords
    mm_numbers: List[int] or None
        atomic number per charge, see external_atomic_numbers
    method, basis_set: str
        level of theory
    psi4_options: Dict
        Psi4 options
    do_fsapt: false or None
        if fsapt needs to be turned off this option will be False

    Returns
    -------
    None
    """
    keywords = dict(psi4_options)
    if do_fsapt == False:
        keywords['fisapt_do_fsapt'] = 'false'
    extras = {}
    if mm_env is not None:
        values = [float(value) for value in mm_env]
        field = [
            [values[n]] + [x / BOHR_TO_ANGSTROM for x in values[n+1:n+4]]
            for n in range(0, len(values), 4)
        ]
        keywords['function_kwargs'] = {'external_potentials': {'B': field}}
        if mm_numbers is not None:
            extras['external_atomic_numbers'] = {'B': mm_numbers}
    monomers = [(c, atoms) for c, atoms in ((c_ligand, qm_lig), (c_QM, qm_pro)) if atoms is not None]
    with open(filepath, 'w') as jsonfile:
        json.dump({
            'schema_name': 'qcschema_input',
            'schema_version': 1,
            'molecule': qcschema_molecule(monomers),
            'driver': 'energy',
            'model': {'method': method, 'basis': basis_set},
            'keywords': keywords,
            'extras': extras,
        }, jsonfile)
