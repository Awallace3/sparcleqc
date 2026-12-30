"""
Unit and regression test for the sparcleqc package.
"""

# Import package, test suite, and other packages as needed
import re
import sys
import shutil
import pytest
import os
from pathlib import Path
import sparcleqc
import sparcleqc.combine_data as combine_data
from sparcleqc.amber_prep import normalize_residue_names_for_amber_prep


slow = pytest.mark.slow
smoke = pytest.mark.smoke
validation = pytest.mark.validation

psi4 = pytest.mark.psi4
qchem = pytest.mark.qchem
nwchem = pytest.mark.nwchem

amber = pytest.mark.amber
charmm = pytest.mark.charmm

sapt = pytest.mark.sapt
hf = pytest.mark.hf

brc = pytest.mark.brc
dz = pytest.mark.dz
z = pytest.mark.z
see = pytest.mark.see

template = pytest.mark.template


TEST_DATA_DIR = Path(__file__).resolve().parent
PATH_OPTION_KEYS = {
    "pdb_file",
    "seed_file",
    "template_path",
    "charmm_rtf",
    "charmm_prm",
}


def _sanitize_name(name):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", name)


@pytest.fixture
def run_sparcle_test(request, tmp_path_factory, monkeypatch):
    test_name = _sanitize_name(request.node.name)
    workdir = tmp_path_factory.mktemp(test_name, numbered=True)
    monkeypatch.chdir(workdir)

    ligand_src = TEST_DATA_DIR / "ligand.pdb"
    shutil.copy(ligand_src, workdir / ligand_src.name)

    def _run(inputs, case_name=None):
        prepared_inputs = dict(inputs)
        input_stem = case_name or Path(prepared_inputs["input_filename"]).stem
        prepared_inputs["input_filename"] = f"{test_name}_{_sanitize_name(input_stem)}.in"

        for key in PATH_OPTION_KEYS.intersection(prepared_inputs):
            prepared_inputs[key] = str((TEST_DATA_DIR / prepared_inputs[key]).resolve())

        return sparcleqc.run_sparcle(user_options=prepared_inputs)

    return _run


@smoke
def test_sparcleqc_imported():
    """Sample test, will always pass so long as import statement worked."""
    assert "sparcleqc" in sys.modules


@slow
@psi4
@amber
@sapt
@brc
def test_run_sapt_psi4_amber(run_sparcle_test):
    inputs = {
        "input_filename": "test1.in",
        "pdb_file": "4yff_cl_cleaned.pdb",
        "pre-capped": "True",
        "cutoff": 8.5,
        "seed": 4247,
        "seed_file": "4yff_cl_cleaned.pdb",
        "charge_scheme": "BRC",
        "ligand_charge": 0,
        "method": "fisapt0",
        "fisapt_partition": "True",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
        "cp": "true",
    }
    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = (392, 3903, 0.0, -0.0)
    assert output_dictionary == true_dictionary


@slow
@psi4
@amber
@hf
@brc
def test_run_hf_psi4_amber(run_sparcle_test):
    inputs = {
        "input_filename": "test2.in",
        "pdb_file": "4yff_cl_cleaned.pdb",
        "pre-capped": "True",
        "cutoff": 8.5,
        "seed": 4247,
        "seed_file": "4yff_cl_cleaned.pdb",
        "charge_scheme": "BRC",
        "ligand_charge": 0,
        "method": "hf",
        "fisapt_partition": "True",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
        "cp": "true",
    }
    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [392, 3903, 0.0, -0.0],
        "Ligand": [19, 0, 0.0, 0.0],
        "Protein": [373, 3903, 0.0, -0.0],
    }
    assert output_dictionary == true_dictionary


@slow
@psi4
@charmm
@sapt
@brc
def test_run_sapt_psi4_charmm(run_sparcle_test):
    inputs = {
        "input_filename": "test3.in",
        "pdb_file": "3qxp.pdb",
        "cutoff": 5,
        "seed": "ligand",
        "charge_scheme": "BRC",
        "ligand_charge": 0,
        "method": "fisapt0",
        "fisapt_partition": "True",
        "basis_set": "aug-cc-pv(D+d)z",
        "charmm_rtf": "top_all36_prot.rtf",
        "charmm_prm": "par_all36m_prot.prm",
        "water_model": "tip3p",
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
        "cp": "true",
    }
    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = (542, 4957, 1.0, 2.0)
    assert output_dictionary == true_dictionary


@slow
@psi4
@charmm
@hf
@dz
def test_run_hf_psi4_charmm(run_sparcle_test):
    inputs = {
        "input_filename": "test4.in",
        "pdb_file": "3qxp.pdb",
        "cutoff": 5,
        "seed": "ligand",
        "charge_scheme": "DZ3",
        "ligand_charge": 0,
        "method": "hf",
        "fisapt_partition": "True",
        "basis_set": "aug-cc-pv(D+d)z",
        "charmm_rtf": "top_all36_prot.rtf",
        "charmm_prm": "par_all36m_prot.prm",
        "water_model": "tip3p",
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
        "cp": "true",
    }
    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [542, 4845, 1.0, 2.0],
        "Ligand": [41, 0, 0.0, 0.0],
        "Protein": [501, 4845, 1.0, 2.0],
    }
    assert output_dictionary == true_dictionary


@slow
@qchem
@amber
@sapt
@brc
def test_run_sapt_qchem_amber(run_sparcle_test):
    inputs = {
        "input_filename": "test5.in",
        "pdb_file": "4yff_cl_cleaned.pdb",
        "pre-capped": "True",
        "cutoff": 8.5,
        "seed": 4247,
        "seed_file": "4yff_cl_cleaned.pdb",
        "charge_scheme": "BRC",
        "ligand_charge": 0,
        "method": "sapt0",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "q-chem",
        "mem": "60 GB",
        "nthreads": 2,
    }
    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = (392, 3903, 0.0, -0.0)
    assert output_dictionary == true_dictionary


@slow
@qchem
@amber
@hf
@brc
def test_run_hf_qchem_amber(run_sparcle_test):
    inputs = {
        "input_filename": "test6.in",
        "pdb_file": "4yff_cl_cleaned.pdb",
        "pre-capped": "True",
        "cutoff": 8.5,
        "seed": 4247,
        "seed_file": "4yff_cl_cleaned.pdb",
        "charge_scheme": "BRC",
        "ligand_charge": 0,
        "method": "hf",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "q-chem",
        "mem": "60 GB",
        "nthreads": 2,
        "cp": "false",
    }
    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [392, 3903, 0.0, -0.0],
        "Ligand": [19, 0, 0.0, 0.0],
        "Protein": [373, 3903, 0.0, -0.0],
    }
    assert output_dictionary == true_dictionary


@slow
@qchem
@charmm
@sapt
@brc
def test_run_sapt_qchem_charmm(run_sparcle_test):
    inputs = {
        "input_filename": "test7.in",
        "pdb_file": "3qxp.pdb",
        "cutoff": 5,
        "seed": "ligand",
        "charge_scheme": "BRC",
        "ligand_charge": 0,
        "method": "sapt0",
        "basis_set": "aug-cc-pv(D+d)z",
        "charmm_rtf": "top_all36_prot.rtf",
        "charmm_prm": "par_all36m_prot.prm",
        "water_model": "tip3p",
        "software": "q-chem",
        "mem": "100 GB",
        "nthreads": 16,
        "cp": "true",
    }
    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = (542, 4957, 1.0, 2.0)
    assert output_dictionary == true_dictionary


@slow
@qchem
@charmm
@hf
@dz
def test_run_hf_qchem_charmm(run_sparcle_test):
    inputs = {
        "input_filename": "test8.in",
        "pdb_file": "3qxp.pdb",
        "cutoff": 5,
        "seed": "ligand",
        "charge_scheme": "DZ3",
        "ligand_charge": 0,
        "method": "hf",
        "fisapt_partition": "True",
        "basis_set": "aug-cc-pv(D+d)z",
        "charmm_rtf": "top_all36_prot.rtf",
        "charmm_prm": "par_all36m_prot.prm",
        "water_model": "tip3p",
        "software": "q-chem",
        "mem": "100 GB",
        "nthreads": 16,
        "cp": "true",
    }
    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [542, 4845, 1.0, 2.0],
        "Ligand": [41, 0, 0.0, 0.0],
        "Protein": [501, 4845, 1.0, 2.0],
    }
    assert output_dictionary == true_dictionary


@slow
@nwchem
@amber
@hf
@brc
def test_run_hf_nwchem_amber(run_sparcle_test):
    inputs = {
        "input_filename": "test9.in",
        "pdb_file": "4yff_cl_cleaned.pdb",
        "pre-capped": "True",
        "cutoff": 8.5,
        "seed": 4247,
        "seed_file": "4yff_cl_cleaned.pdb",
        "charge_scheme": "BRC",
        "ligand_charge": 0,
        "method": "hf",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "nwchem",
        "nwchem_scratch": "/scratch/ipberry",
        "nwchem_perm": "/scratch/ipberry",
        "mem": "60 GB",
        "nthreads": 2,
        "cp": "false",
    }
    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [392, 3903, 0.0, -0.0],
        "Ligand": [19, 0, 0.0, 0.0],
        "Protein": [373, 3903, 0.0, -0.0],
    }
    assert output_dictionary == true_dictionary


@slow
@nwchem
@charmm
@hf
@dz
def test_run_hf_nwchem_charmm(run_sparcle_test):
    inputs = {
        "input_filename": "test10.in",
        "pdb_file": "3qxp.pdb",
        "cutoff": 5,
        "seed": "ligand",
        "charge_scheme": "DZ3",
        "ligand_charge": 0,
        "method": "hf",
        "fisapt_partition": "True",
        "basis_set": "aug-cc-pv(D+d)z",
        "charmm_rtf": "top_all36_prot.rtf",
        "charmm_prm": "par_all36m_prot.prm",
        "water_model": "tip3p",
        "software": "nwchem",
        "nwchem_scratch": "/scratch/ipberry",
        "nwchem_perm": "/scratch/ipberry",
        "mem": "100 GB",
        "nthreads": 16,
        "cp": "true",
    }
    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [542, 4845, 1.0, 2.0],
        "Ligand": [41, 0, 0.0, 0.0],
        "Protein": [501, 4845, 1.0, 2.0],
    }
    assert output_dictionary == true_dictionary


@slow
@psi4
@amber
@sapt
@dz
def test_run_dz1(run_sparcle_test):
    inputs = {
        "input_filename": "test11.in",
        "pdb_file": "3QXP_templated_amber.pdb",
        "cutoff": 5,
        "seed": "ligand",
        "charge_scheme": "DZ1",
        "ligand_charge": 0,
        "method": "sapt0",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
    }

    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = (586, 4330, 2.0, 2.0)
    assert output_dictionary == true_dictionary


@slow
@psi4
@amber
@sapt
@dz
def test_run_dz2(run_sparcle_test):
    inputs = {
        "input_filename": "test12.in",
        "pdb_file": "3QXP_templated_amber.pdb",
        "cutoff": 5,
        "seed": "ligand",
        "charge_scheme": "DZ2",
        "ligand_charge": 0,
        "method": "sapt0",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
    }

    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = (586, 4290, 2.0, 2.0)
    assert output_dictionary == true_dictionary


@slow
@psi4
@amber
@hf
@z
def test_run_z1(run_sparcle_test):
    inputs = {
        "input_filename": "test13.in",
        "pdb_file": "3QXP_templated_amber.pdb",
        "cutoff": 6,
        "seed": "ligand",
        "charge_scheme": "Z1",
        "ligand_charge": 0,
        "method": "hf",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
    }

    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [721, 4207, 1.0, -0.3],
        "Ligand": [41, 0, 0.0, 0.0],
        "Protein": [680, 4207, 1.0, -0.3],
    }
    assert output_dictionary == true_dictionary


@slow
@psi4
@amber
@hf
@z
def test_run_z2(run_sparcle_test):
    inputs = {
        "input_filename": "test14.in",
        "pdb_file": "3QXP_templated_amber.pdb",
        "cutoff": 6,
        "seed": "ligand",
        "charge_scheme": "Z2",
        "ligand_charge": 0,
        "method": "hf",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
    }

    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [721, 4207, 1.0, 6.97],
        "Ligand": [41, 0, 0.0, 0.0],
        "Protein": [680, 4207, 1.0, 6.97],
    }
    assert output_dictionary == true_dictionary


@slow
@psi4
@amber
@hf
@z
def test_run_z3(run_sparcle_test):
    inputs = {
        "input_filename": "test15.in",
        "pdb_file": "3QXP_templated_amber.pdb",
        "cutoff": 6,
        "seed": "ligand",
        "charge_scheme": "Z3",
        "ligand_charge": 0,
        "method": "hf",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
    }

    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [721, 4207, 1.0, 4.97],
        "Ligand": [41, 0, 0.0, 0.0],
        "Protein": [680, 4207, 1.0, 4.97],
    }
    assert output_dictionary == true_dictionary


@slow
@psi4
@amber
@hf
@brc
def test_run_brcd(run_sparcle_test):
    inputs = {
        "input_filename": "test16.in",
        "pdb_file": "3QXP_templated_amber.pdb",
        "cutoff": 6,
        "seed": "ligand",
        "charge_scheme": "BRCD",
        "ligand_charge": 0,
        "method": "hf",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
    }

    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [721, 4225, 1.0, 3.0],
        "Ligand": [41, 0, 0.0, 0.0],
        "Protein": [680, 4225, 1.0, 3.0],
    }
    assert output_dictionary == true_dictionary


@slow
@psi4
@amber
@hf
@brc
def test_run_brc2(run_sparcle_test):
    inputs = {
        "input_filename": "test17.in",
        "pdb_file": "3QXP_templated_amber.pdb",
        "cutoff": 6,
        "seed": "ligand",
        "charge_scheme": "BRC2",
        "ligand_charge": 0,
        "method": "hf",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
    }

    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [721, 4195, 1.0, 3.0],
        "Ligand": [41, 0, 0.0, 0.0],
        "Protein": [680, 4195, 1.0, 3.0],
    }
    assert output_dictionary == true_dictionary


@slow
@psi4
@amber
@hf
@see
def test_run_see(run_sparcle_test):
    inputs = {
        "input_filename": "test18.in",
        "pdb_file": "3QXP_templated_amber.pdb",
        "cutoff": 6,
        "seed": "ligand",
        "charge_scheme": "SEE",
        "ligand_charge": 0,
        "method": "hf",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
    }

    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [721, 4207, 1.0, 3.16],
        "Ligand": [41, 0, 0.0, 0.0],
        "Protein": [680, 4207, 1.0, 3.16],
    }
    assert output_dictionary == true_dictionary


@validation
@psi4
def test_exit(run_sparcle_test):
    exits = []
    true_exits = []
    inputs = [
        {
            "input_filename": "test20.in",
            "pdb_file": "doesnt_exit.pdb",
            "cutoff": 6,
            "seed": "ligand",
            "charge_scheme": "BRC",
            "ligand_charge": 0,
            "method": "hf",
            "basis_set": "aug-cc-pv(D+d)z",
            "amber_ff": "ff19SB",
            "water_model": "opc",
            "o_charge": 0,
            "h_charge": 0.6791,
            "ep_charge": -1.3582,
            "software": "psi4",
            "mem": "100 GB",
            "nthreads": 16,
        },
        {
            "input_filename": "test21.in",
            "pdb_file": "3QXP_templated_amber.pdb",
            "cutoff": 6,
            "seed": "ligand",
            "charge_scheme": "ABC",
            "ligand_charge": 0,
            "method": "hf",
            "basis_set": "aug-cc-pv(D+d)z",
            "amber_ff": "ff19SB",
            "water_model": "opc",
            "o_charge": 0,
            "h_charge": 0.6791,
            "ep_charge": -1.3582,
            "software": "psi4",
            "mem": "100 GB",
            "nthreads": 16,
        },
        {
            "input_filename": "test22.in",
            "pdb_file": "3QXP_templated_amber.pdb",
            "cutoff": "six",
            "seed": "ligand",
            "charge_scheme": "BRC",
            "ligand_charge": 0,
            "method": "hf",
            "basis_set": "aug-cc-pv(D+d)z",
            "amber_ff": "ff19SB",
            "water_model": "opc",
            "o_charge": 0,
            "h_charge": 0.6791,
            "ep_charge": -1.3582,
            "software": "psi4",
            "mem": "100 GB",
            "nthreads": 16,
        },
        {
            "input_filename": "test23.in",
            "pdb_file": "3QXP_templated_amber.pdb",
            "cutoff": 6,
            "seed": "ligand",
            "charge_scheme": "BRC",
            "ligand_charge": 0,
            "method": "hf",
            "basis_set": "aug-cc-pv(D+d)z",
            "amber_ff": "ff19SB",
            "water_model": "opc",
            "o_charge": 0,
            "ep_charge": -1.3582,
            "software": "psi4",
            "mem": "100 GB",
            "nthreads": 16,
        },
        {
            "input_filename": "test24.in",
            "pdb_file": "3qxp.pdb",
            "cutoff": "6",
            "seed": "ligand",
            "charge_scheme": "BRC",
            "ligand_charge": 0,
            "method": "hf",
            "basis_set": "aug-cc-pv(D+d)z",
            "charmm_rtf": "top_all36_prot.rtf",
            "water_model": "tip3p",
            "software": "psi4",
            "mem": "100 GB",
            "nthreads": 16,
        },
    ]
    for input_test in inputs:
        with pytest.raises(SystemExit) as e:
            run_sparcle_test(input_test, case_name=Path(input_test["input_filename"]).stem)
        exits.append(e.type)
        true_exits.append(SystemExit)

    assert exits == true_exits


@validation
def test_mol2_parser_handles_wrapped_and_missing_atom_type_records(tmp_path):
    mol2_path = tmp_path / "wrapped_missing_type.mol2"
    mol2_path.write_text(
        """@<TRIPOS>MOLECULE
test
 2 0 0 0 0
SMALL
USER_CHARGES
@<TRIPOS>ATOM
  1 N       2.361000   18.948000  -15.434000 N3    1 NGLY \xea*
   0.2943 ****
  2 CH3    82.044000  150.902000  -42.552000      36 NME     0.0000 ****
@<TRIPOS>BOND
""",
        encoding="latin1",
    )

    records = combine_data.mol2_atom_records(str(mol2_path))
    assert len(records) == 2

    atom_type, residue_number, residue_name, charge = combine_data.mol2_atom_metadata(records[0])
    assert (atom_type, residue_number, residue_name, charge) == ("N3", "1", "NGLY", 0.2943)

    atom_type, residue_number, residue_name, charge = combine_data.mol2_atom_metadata(records[1])
    assert (atom_type, residue_number, residue_name, charge) == ("", "36", "NME", 0.0)

    df = combine_data.mol2_to_df(str(mol2_path), {"MOL2_ID": []})
    assert df.loc["1", "MOL2_AT"] == "N3"
    assert df.loc["1", "MOL2_RES"] == "NGLY"
    assert df.loc["1", "q"] == pytest.approx(0.2943)
    assert df.loc["2", "MOL2_AT"] == ""
    assert df.loc["2", "MOL2_RES"] == "NME"
    assert df.loc["2", "q"] == pytest.approx(0.0)


@validation
def test_amber_prep_normalizes_sem_alias_to_ser(tmp_path):
    pdb_path = tmp_path / "sem_alias.pdb"
    pdb_path.write_text(
        """ATOM      1  N   SEM   177       0.000   0.000   0.000  1.00  0.00           N  
ATOM      2  H   SEM   177       0.100   0.000   0.000  1.00  0.00           H  
ATOM      3  CA  SEM   177       0.200   0.000   0.000  1.00  0.00           C  
ATOM      4  HA  SEM   177       0.300   0.000   0.000  1.00  0.00           H  
ATOM      5  CB  SEM   177       0.400   0.000   0.000  1.00  0.00           C  
ATOM      6  HB2 SEM   177       0.500   0.000   0.000  1.00  0.00           H  
ATOM      7  HB3 SEM   177       0.600   0.000   0.000  1.00  0.00           H  
ATOM      8  OG  SEM   177       0.700   0.000   0.000  1.00  0.00           O  
ATOM      9  C   SEM   177       0.800   0.000   0.000  1.00  0.00           C  
ATOM     10  O   SEM   177       0.900   0.000   0.000  1.00  0.00           O  
TER
END
"""
    )

    assert normalize_residue_names_for_amber_prep(str(pdb_path)) is True
    normalized = pdb_path.read_text()
    assert ' SEM ' not in normalized
    assert normalized.count(' SER ') == 10


@slow
@psi4
@amber
@hf
@brc
@template
def test_run_convert(run_sparcle_test):
    inputs = {
        "input_filename": "test19.in",
        "pdb_file": "3QU0_templated_from_3QXP_amber.pdb",
        "template_path": "reference_convert/cx_autocap_fixed.pdb",
        "cutoff": 6,
        "seed": "ligand",
        "charge_scheme": "BRC",
        "ligand_charge": 0,
        "method": "hf",
        "basis_set": "aug-cc-pv(D+d)z",
        "amber_ff": "ff19SB",
        "water_model": "opc",
        "o_charge": 0,
        "h_charge": 0.6791,
        "ep_charge": -1.3582,
        "software": "psi4",
        "mem": "100 GB",
        "nthreads": 16,
    }

    output_dictionary = run_sparcle_test(inputs)
    true_dictionary = {
        "Complex": [718, 4225, 1.0, 3.0],
        "Ligand": [38, 0, 0.0, 0.0],
        "Protein": [680, 4225, 1.0, 3.0],
    }
    assert output_dictionary == true_dictionary
