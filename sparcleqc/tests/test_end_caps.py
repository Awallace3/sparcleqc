"""
Tests that ACE and NME caps are not cut and that the cuts next to them are C_a - C_o bonds.
"""

import json
from collections import Counter
from pathlib import Path

import pytest

import sparcleqc
from sparcleqc.cut_protein import run_cut_protein

# ACE-GLN-GLU-NME and a water as the ligand
PEPTIDE = Path(__file__).resolve().parent / "ace_gln_glu_nme_water.pdb"


def _cut(workdir, monkeypatch, seed, cutoff, cap="NME"):
    """Cut bonds, as names of the QM and the MM atom, and QM atoms per residue."""
    monkeypatch.chdir(workdir)
    Path("test.out").touch()
    text = PEPTIDE.read_text().replace("NME", cap)
    Path("cx.pdb").write_text(text)
    names = {
        int(line[6:11]): (line[17:20], line[12:16].strip())
        for line in text.splitlines()
        if line.startswith("ATOM")
    }
    run_cut_protein("cx.pdb", str(seed), str(cutoff))
    regions = json.loads(Path("pre-dictionary.dat").read_text())
    cuts, qm_atoms = [], set(regions["QM"])
    for key in regions:
        if key.startswith("M1_"):
            q1_atoms = regions["Q1" + key[2:]]
            qm_atoms.update(q1_atoms)
            for q1 in q1_atoms:
                cuts.append((".".join(names[q1]), ".".join(names[regions[key][0]])))
    return cuts, Counter(names[atom][0] for atom in qm_atoms)


@pytest.mark.parametrize(
    "seed, cutoff",
    [
        pytest.param(7, 1.4, id="cap within the cutoff"),
        pytest.param(17, 1.4, id="cap beyond the cutoff"),
    ],
)
def test_ace_stays_with_the_next_residue(tmp_path, monkeypatch, seed, cutoff):
    cuts, atoms = _cut(tmp_path, monkeypatch, seed, cutoff)
    assert cuts == [("GLN.CA", "GLN.C")]
    # All of GLN except for C and O
    assert atoms == {"ACE": 6, "GLN": 15}


def test_ace_is_in_the_mm_region_if_the_next_residue_is(tmp_path, monkeypatch):
    cuts, atoms = _cut(tmp_path, monkeypatch, 39, 1.4)
    assert cuts == [("GLN.C", "GLN.CA")]
    assert atoms == {"GLN": 2, "GLU": 15, "NME": 6}


@pytest.mark.parametrize("cap", ["NME", "NMA"])
def test_c_terminal_cap_is_not_cut(tmp_path, monkeypatch, cap):
    cuts, atoms = _cut(tmp_path, monkeypatch, 41, 1.2, cap)
    assert cuts == [("GLU.C", "GLU.CA")]
    assert atoms == {"GLU": 2, cap: 6}


@pytest.mark.slow
@pytest.mark.psi4
@pytest.mark.amber
@pytest.mark.sapt
@pytest.mark.brc
def test_input_file_next_to_an_ace_cap(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    counts = sparcleqc.run_sparcle(
        user_options={
            "input_filename": "peptide.in",
            "pdb_file": str(PEPTIDE),
            "pre-capped": "true",
            "cutoff": "1.4",
            "seed": "7",
            "seed_file": str(PEPTIDE),
            "charge_scheme": "BRC",
            "ligand_charge": "0",
            "method": "fisapt0",
            "basis_set": "jun-cc-pv(D+d)z",
            "amber_ff": "ff19SB",
            "water_model": "tip3p",
            "software": "psi4",
            "mem": "8 GB",
            "nthreads": "4",
        }
    )
    # Water, ACE, GLN without C and O, and the link hydrogen; GLU has the charge.
    assert counts == (3 + 6 + 15 + 1, 24, 0.0, -1.0)
