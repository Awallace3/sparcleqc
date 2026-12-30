"""
Tests for the QCSchema version of the Psi4 input files.
"""

import ast
import json
import re
from collections import Counter
from pathlib import Path

import pandas as pd
import parmed as pmd
import pytest
from parmed.tools import HMassRepartition

from sparcleqc.qcschema import (
    BOHR_TO_ANGSTROM,
    external_atomic_numbers,
    psf_atomic_number,
    qcschema_molecule,
    topology_atomic_numbers,
)
from sparcleqc.tests.test_sparcle_qc import TEST_DATA_DIR, run_sparcle_test

OPTIONS = {
    "input_filename": "export.in",
    "cutoff": 6,
    "seed": "ligand",
    "ligand_charge": 0,
    "basis_set": "aug-cc-pv(D+d)z",
    "software": "psi4",
    "mem": "100 GB",
    "nthreads": 16,
}
AMBER = {
    "pdb_file": "3QXP_templated_amber.pdb",
    "amber_ff": "ff19SB",
    "water_model": "opc",
}
CHARMM = {
    "pdb_file": "3qxp.pdb",
    "charmm_rtf": "top_all36_prot.rtf",
    "charmm_prm": "par_all36m_prot.prm",
    "cutoff": 5,
}


def _psi4_input(path):
    """Atoms of each monomer, point charges and options in a Psi4 input file."""
    text = path.read_text()
    geometry = re.search(r"geometry\('''\n(.*?)units angstrom", text, re.S).group(1)
    atoms = [line.split() for line in geometry.splitlines() if len(line.split()) == 4]
    field = re.search(r"Chargefield_B = np.array\(\[\n(.*?)\]\)", text, re.S)
    charges = [float(x) for x in field.group(1).split(",")] if field else []
    options = re.search(r"set_options\((\{.*?\})\)", text, re.S).group(1)
    return atoms, charges, ast.literal_eval(options)


@pytest.mark.slow
@pytest.mark.psi4
@pytest.mark.parametrize(
    "system, scheme, method, n_zero",
    [
        # midpoints of the cut bonds
        pytest.param(AMBER, "BRCD", "fisapt0", 30, marks=pytest.mark.amber),
        pytest.param(CHARMM, "BRC", "fisapt0", 35, marks=pytest.mark.charmm),
        # M1 atoms
        pytest.param(AMBER, "Z2", "hf", 12, marks=pytest.mark.amber),
    ],
)
def test_qcschema_is_the_psi4_input(run_sparcle_test, system, scheme, method, n_zero):
    run_sparcle_test({**OPTIONS, **system, "charge_scheme": scheme, "method": method})
    inputs = sorted(Path.cwd().glob("*/*_psi4_file*.py"))
    assert len(inputs) == (1 if method == "fisapt0" else 3)
    # Every real atom in the field has the element that its name starts with.
    names = {}
    for line in (inputs[0].parent / "cx_autocap_fixed.pdb").read_text().splitlines():
        if line[:6].strip() in ("ATOM", "HETATM"):
            xyz = tuple(float(line[a:b]) for a, b in ((30, 38), (38, 46), (46, 54)))
            names[xyz] = line[12:16].strip().lstrip("0123456789")[0]
    letters = {1: "H", 6: "C", 7: "N", 8: "O", 16: "S"}

    for path in inputs:
        schema = json.loads(path.with_suffix(".json").read_text())
        atoms, charges, options = _psi4_input(path)
        molecule, keywords = schema["molecule"], schema["keywords"]
        ghost = ["" if real else "@" for real in molecule["real"]]
        symbols = [f"{g}{x}".upper() for g, x in zip(ghost, molecule["symbols"])]
        assert symbols == [atom[0].upper() for atom in atoms]
        assert [x * BOHR_TO_ANGSTROM for x in molecule["geometry"]] == pytest.approx(
            [float(x) for atom in atoms for x in atom[1:]]
        )
        field = keywords.pop("function_kwargs", {}).get("external_potentials", {})
        assert {**keywords, "basis": schema["model"]["basis"]} == options
        if path.stem.endswith("_lig"):
            assert not charges and not field and not schema["extras"]
            continue
        rows = [[q, *(x * BOHR_TO_ANGSTROM for x in xyz)] for q, *xyz in field["B"]]
        assert sum(rows, []) == pytest.approx(charges)
        numbers = schema["extras"]["external_atomic_numbers"]["B"]
        assert len(numbers) == len(rows)
        assert numbers.count(0) == n_zero
        for (_, *xyz), number in zip(rows, numbers):
            if number:
                assert names[tuple(round(x, 3) for x in xyz)] == letters[number]


def test_ghost_atoms_keep_their_fragment():
    ligand = ["@CL", "0.0", "0.0", "0.0\n", "@H", "0.0", "0.0", "1.3\n"]
    molecule = qcschema_molecule([(0, ligand), ("-1", ["F", "0.0", "0.0", "4.0\n"])])
    assert molecule["symbols"] == ["Cl", "H", "F"]
    assert molecule["real"] == [False, False, True]
    assert molecule["fragments"] == [[0, 1], [2]]
    assert molecule["fragment_charges"] == [0.0, -1.0]
    assert molecule["molecular_charge"] == -1.0


def test_charges_that_are_no_atoms_get_zero():
    df = pd.DataFrame(
        {
            "MOL2_ID": [1, 2, 3, 4, 5],
            "X": [0.0, 1.5, 3.0, 4.0, 4.1],
            "Y": 0.0,
            "Z": 0.0,
        },
        index=[1.0, 2.0, 3.0, 4.0, 5.5],
    )
    with_HL = {"QM": [1], "M1_1": [2], "M2_1": [3], "MM": [4]}
    topology = [6, 6, 7, 8, 0]  # the last one is the extra point of a water
    mm_env = "0.0 1.5 0.0 0.0\n 0.1 2.25 0.0 0.0\n 0.2 3.0 0.0 0.0\n -1.0 4.0 0.0 0.0\n 0.5 4.1 0.0 0.0\n"
    numbers = external_atomic_numbers(mm_env.split(), df, with_HL, topology)
    assert numbers == [0, 0, 7, 8, 0]


CHARMM_FILES = [str(TEST_DATA_DIR / CHARMM[key]) for key in ("charmm_prm", "charmm_rtf")]


@pytest.mark.parametrize("hydrogen_mass", [3.024, 4.0, 4.032])
def test_repartitioned_masses_do_not_change_the_elements(tmp_path, hydrogen_mass):
    source = str(TEST_DATA_DIR / "3qxp.psf")
    numbers = topology_atomic_numbers(source, CHARMM_FILES)
    assert Counter(numbers) == {1: 2813, 6: 1596, 8: 590, 7: 416, 16: 8}
    protein = pmd.load_file(source)
    HMassRepartition(protein, hydrogen_mass).execute()
    path = str(tmp_path / "3qxp.psf")
    protein.save(path)
    assert topology_atomic_numbers(path, CHARMM_FILES) == numbers


@pytest.mark.parametrize("hydrogen_mass", [3.024, 4.0, 4.032])
def test_atoms_with_unknown_types_and_repartitioned_masses_get_zero(tmp_path, hydrogen_mass):
    # Water is not in the rtf. With hydrogens of 3.024 u its oxygen is as heavy as a carbon.
    source = str(TEST_DATA_DIR / "3qxp.psf")
    numbers = topology_atomic_numbers(source, CHARMM_FILES)
    protein = pmd.load_file(source)
    HMassRepartition(protein, hydrogen_mass, "dowater").execute()
    path = str(tmp_path / "3qxp.psf")
    protein.save(path)
    expected = [0 if a.residue.name == "TIP3" else n for a, n in zip(protein.atoms, numbers)]
    assert expected.count(0) == 468
    assert topology_atomic_numbers(path, CHARMM_FILES) == expected


def test_massless_dummies_get_zero():
    # top_all27_prot_na.rtf has "MASS 99 DUM 0.00000 H"
    types = {"DUM": pmd.AtomType("DUM", None, 0.0, 1)}
    assert psf_atomic_number(pmd.Atom(type="DUM", mass=0.0), types) == 0
