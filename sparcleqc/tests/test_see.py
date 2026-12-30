"""
Tests for the SEE charge scheme, which leaves all charges of the MM region as they are.
"""

import pandas as pd
import pytest

from sparcleqc import create_est_inp

COLUMNS = ["CX_PDB_ID", "MOL2_ID", "MOL2_RES", "MOL2_AT", "q", "X", "Y", "Z"]
ATOMS = [
    (1, 1, "ALA_1", "C", 0.6, 0.0, 0.0, 0.0),  # Q1, in the QM region
    (2, 2, "ALA_1", "CT", -0.1, 1.5, 0.0, 0.0),  # M1
    (3, 3, "ALA_1", "N", -0.4, 2.0, 1.4, 0.0),  # M2
    (4, 4, "ALA_1", "H", 0.3, 3.0, 1.4, 0.0),  # M3
    (5, 5, "NA", "Na+", 1.0, 9.0, 0.0, 0.0),
    (6, 6, "WAT", "OW", 0.0, 0.0, 9.0, 0.0),
    (7, 7, "WAT", "HW", 0.7, 0.8, 9.6, 0.0),
    (8, 8, "WAT", "HW", 0.7, -0.8, 9.6, 0.0),
    # The fourth point of a water has no PDB ID; its index is that of O plus 3.5.
    (9.5, 9, "WAT", "EP", -1.4, 0.0, 9.2, 0.0),
]
CUT = {"Q1_1": [1], "M1_1": [2], "M2_1": [3], "M3_1": [4], "HL_1": [10]}


def _see(with_HL, num_bonds_broken):
    df = pd.DataFrame(ATOMS, columns=COLUMNS).set_index("CX_PDB_ID")
    mm_env = create_est_inp.SEE(df, with_HL, num_bonds_broken)
    values = [float(value) for value in mm_env]
    return [tuple(values[n:n+4]) for n in range(0, len(values), 4)]


def test_every_atom_outside_the_qm_region_keeps_its_charge():
    charges = _see({"QM": [], "MM": [5, 6, 7, 8], **CUT}, 1)
    assert sorted(charges) == sorted(atom[4:] for atom in ATOMS[1:])
    assert sum(q for q, *_ in charges) == pytest.approx(0.8)


def test_charges_are_kept_without_a_cut_bond():
    charges = _see({"QM": [1, 2, 3, 4], "MM": [5, 6, 7, 8]}, 0)
    assert sorted(charges) == sorted(atom[4:] for atom in ATOMS[4:])
