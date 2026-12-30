"""
Tests for the JSON export of the QM region and its point charges.
"""

import json
import re
from collections import Counter
from pathlib import Path

import pandas as pd
import pytest

from sparcleqc.external_charges import (
    BOHR_TO_ANGSTROM,
    external_atomic_numbers,
    topology_atomic_numbers,
)
from sparcleqc.tests.test_sparcle_qc import TEST_DATA_DIR, run_sparcle_test

OPTIONS = {
    "input_filename": "export.in",
    "cutoff": 6,
    "seed": "ligand",
    "ligand_charge": 0,
    "method": "fisapt0",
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
}


@pytest.mark.slow
@pytest.mark.psi4
@pytest.mark.parametrize(
    "system, scheme, n_zero",
    [
        # midpoints of the cut bonds
        pytest.param(AMBER, "BRCD", 30, marks=pytest.mark.amber),
        pytest.param(CHARMM, "BRC", 35, marks=pytest.mark.charmm),
        # M1 atoms
        pytest.param(AMBER, "Z2", 12, marks=pytest.mark.amber),
    ],
)
def test_export_matches_psi4_input(run_sparcle_test, system, scheme, n_zero):
    if system is CHARMM:
        inputs = {**OPTIONS, **system, "charge_scheme": scheme, "cutoff": 5}
    else:
        inputs = {**OPTIONS, **system, "charge_scheme": scheme}
    qm_atoms, mm_atoms, _, mm_charge = run_sparcle_test(inputs)
    (path,) = Path.cwd().glob("*/*_external_charges.json")
    export = json.loads(path.read_text())
    charges = export["external_potentials"]["B"]
    numbers = export["external_atomic_numbers"]["B"]
    assert len(charges) == len(numbers) == mm_atoms
    assert sum(row[0] for row in charges) == pytest.approx(mm_charge, abs=0.01)
    assert numbers.count(0) == n_zero

    (psi4_input,) = path.parent.glob("*_psi4_file.py")
    text = psi4_input.read_text()
    field = re.search(r"Chargefield_B = np.array\(\[\n(.*?)\]\)", text, re.S).group(1)
    first = [float(value) for value in field.split("\n")[0].split(",")]
    assert charges[0][0] == first[0]
    assert [x * BOHR_TO_ANGSTROM for x in charges[0][1:]] == pytest.approx(first[1:])
    atoms = [line for line in export["molecule"].splitlines() if len(line.split()) == 4]
    assert len(atoms) == qm_atoms

    # Every real atom in the field has the element that its name starts with.
    names = {}
    for line in (path.parent / "cx_autocap_fixed.pdb").read_text().splitlines():
        if line[:6].strip() in ("ATOM", "HETATM"):
            xyz = tuple(float(line[a:b]) for a, b in ((30, 38), (38, 46), (46, 54)))
            names[xyz] = line[12:16].strip().lstrip("0123456789")[0]
    symbols = {1: "H", 6: "C", 7: "N", 8: "O", 16: "S"}
    for (_, *xyz), number in zip(charges, numbers):
        if number:
            position = tuple(round(x * BOHR_TO_ANGSTROM, 3) for x in xyz)
            assert names[position] == symbols[number]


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


def test_repartitioned_masses_are_not_taken_for_other_elements(tmp_path):
    source = (TEST_DATA_DIR / "3qxp.psf").read_text()
    path = tmp_path / "3qxp.psf"
    path.write_text(source)
    counts = Counter(topology_atomic_numbers(str(path)))
    assert counts == {1: 2813, 6: 1596, 8: 590, 7: 416, 16: 8}
    # A hydrogen of 3.024 u is closest to helium.
    path.write_text(source.replace(" 1.00800 ", " 3.02400 "))
    counts = Counter(topology_atomic_numbers(str(path)))
    assert counts == {0: 2813, 6: 1596, 8: 590, 7: 416, 16: 8}
