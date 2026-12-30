"""Export of the QM region and its point charges for use outside of a QM program."""

import json
from typing import Dict, List, Optional

import pandas as pd
import parmed as pmd

BOHR_TO_ANGSTROM = 0.52917721067  # CODATA 2014, as in the Psi4 input files


def topology_atomic_numbers(topology_path: str) -> List[int]:
    """
    Reads the atomic number of every atom from an Amber or CHARMM topology.
    Atom names are not used, because they are ambiguous (CA is a carbon or a calcium).

    Parameters
    ----------
    topology_path: str
        path to the prmtop or psf

    Returns
    -------
    numbers: List[int]
        atomic numbers in the order of the topology. 0 for extra points and for
        atoms whose mass belongs to no element.
    """
    numbers = []
    for atom in pmd.load_file(topology_path).atoms:
        number = max(atom.atomic_number, 0)
        # A psf has no elements, and ParmEd takes the one with the closest mass.
        # That is wrong if mass was moved from heavy atoms to hydrogens.
        if topology_path.endswith('.psf') and number:
            mass = pmd.periodic_table.Mass[pmd.periodic_table.Element[number]]
            if abs(mass - atom.mass) > 0.1:
                number = 0
        numbers.append(number)
    return numbers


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


def write_external_charges(filepath: str, qm_lig: List[str], c_ligand: str, qm_pro: List[str], c_QM: str, mm_env: Optional[List[str]], topology_path: str) -> None:
    """
    Writes the QM dimer and the charges around it to a JSON file, with the keys

    - molecule: Psi4/QCElemental string with the ligand as the first monomer and the
      QM protein as the second
    - external_potentials: {"B": [[q, x, y, z], ...]} in bohr, as Psi4 takes them
    - external_atomic_numbers: {"B": [Z, ...]}, see external_atomic_numbers

    Parameters
    ----------
    filepath: str
        file to write
    qm_lig, qm_pro: List[str]
        element names along with xyz coords
    c_ligand, c_QM: str
        charges of the ligand and of the QM protein
    mm_env: List[str] or None
        list of the charges along with xyz coords
    topology_path: str
        path to the prmtop or psf that the mol2 was made from

    Returns
    -------
    None
    """
    potentials, numbers = {}, {}
    if mm_env is not None:
        df = pd.read_csv('dataframe.csv', index_col=['CX_PDB_ID'])
        with open('with_HL.dat', 'r') as dictfile:
            with_HL = json.load(dictfile)
        values = [float(value) for value in mm_env]
        potentials['B'] = [
            [values[n]] + [x / BOHR_TO_ANGSTROM for x in values[n+1:n+4]]
            for n in range(0, len(values), 4)
        ]
        numbers['B'] = external_atomic_numbers(mm_env, df, with_HL, topology_atomic_numbers(topology_path))
    molecule = f"{c_ligand} 1\n{' '.join(qm_lig)}--\n{c_QM} 1\n{' '.join(qm_pro)}units angstrom\n"
    with open(filepath, 'w') as jsonfile:
        json.dump({
            'molecule': molecule,
            'external_potentials': potentials,
            'external_atomic_numbers': numbers,
        }, jsonfile)
