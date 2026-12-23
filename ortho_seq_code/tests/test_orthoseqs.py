import numpy as np
import pytest
from ortho_seq_code.orthogonal_polynomial import ortho_poly_command
import os
import tempfile

from click.testing import CliRunner

from ortho_seq_code.orthogonal_polynomial import orthogonal_polynomial
from ortho_seq_code.tests import orthoseqs_tst_utils as utils
from ortho_seq_code.utils import get_seq_info


def test_cli(protein_seqs_no_padding, protein_pheno_no_padding):
    molecule = "protein"
    poly_order = "first"
    alphbt_input = None
    min_pct = 75
    pheno_name = None

    runner = CliRunner()

    with tempfile.TemporaryDirectory() as out_dir:
        result = runner.invoke(
            ortho_poly_command,
            [
                protein_seqs_no_padding,
                "--pheno_file",
                protein_pheno_no_padding,
                "--molecule",
                molecule,
                "--poly_order",
                poly_order,
                "--out_dir",
                out_dir,
                "--alphbt_input",
                alphbt_input,
                "--min_pct",
                min_pct,
                "--pheno_name",
                pheno_name,
            ],
        )

    assert result.exit_code == 0


def test_cli_with_padding(protein_seqs_padding, protein_pheno_padding):
    molecule = "protein"
    poly_order = "first"
    alphbt_input = None
    min_pct = 75
    pheno_name = None

    runner = CliRunner()

    with tempfile.TemporaryDirectory() as out_dir:
        result = runner.invoke(
            ortho_poly_command,
            [
                protein_seqs_padding,
                "--pheno_file",
                protein_pheno_padding,
                "--molecule",
                molecule,
                "--poly_order",
                poly_order,
                "--out_dir",
                out_dir,
                "--alphbt_input",
                alphbt_input,
                "--min_pct",
                min_pct,
                "--pheno_name",
                pheno_name,
            ],
        )

    assert result.exit_code == 0


def test_cli_precomputed(
    protein_seqs_no_padding, protein_pheno_no_padding, protein_data_dir
):
    molecule = "protein"
    poly_order = "first"
    alphbt_input = None
    min_pct = 75
    pheno_name = None

    runner = CliRunner()

    with tempfile.TemporaryDirectory() as out_dir:
        result = runner.invoke(
            ortho_poly_command,
            [
                protein_seqs_no_padding,
                "--pheno_file",
                protein_pheno_no_padding,
                "--molecule",
                molecule,
                "--poly_order",
                poly_order,
                "--out_dir",
                out_dir,
                "--precomputed",
                protein_data_dir,
                "--alphbt_input",
                alphbt_input,
                "--min_pct",
                min_pct,
                "--pheno_name",
                pheno_name,
            ],
        )

    assert result.exit_code == 0


def assert_equality(expected_path, actual_path):
    assert os.path.exists(expected_path)
    assert os.path.exists(actual_path)
    obtained_arrays = np.load(actual_path)
    expected_arrays = np.load(expected_path)
    for key, obtained_array in obtained_arrays.items():
        expected_array = expected_arrays[key]
        np.testing.assert_array_almost_equal(
            expected_array, obtained_array, decimal=8, err_msg="error at {}".format(key)
        )


def test_nucleotide_first_order(
    nucleotide_first_order_data_dir, nucleotide_params_first_order
):

    with utils.TempDirectory() as location:
        nucleotide_params_first_order = nucleotide_params_first_order._replace(
            out_dir=location
        )
        location += "0"  # Test file paths already exists, but location isn't updated with out_dir, this will update it
        orthogonal_polynomial(*nucleotide_params_first_order)
        basename = os.path.basename(nucleotide_params_first_order.seqs_filename)
        basename_pheno = os.path.basename(nucleotide_params_first_order.pheno_filename)
        expected_path = os.path.join(nucleotide_first_order_data_dir, basename + ".npz")
        obtained_path = os.path.join(location, basename + ".npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            nucleotide_first_order_data_dir, basename_pheno + "_regressions.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_regressions.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            nucleotide_first_order_data_dir, basename_pheno + "_covs_with_F.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_covs_with_F.npz")
        expected_path = np.load(
            os.path.join(nucleotide_first_order_data_dir, basename_pheno + "_Fm.npy")
        )
        obtained_path = np.load(os.path.join(location, basename_pheno + "_Fm.npy"))
        np.testing.assert_array_equal(expected_path, obtained_path)


def test_nucleotide_second_order(
    nucleotide_second_order_data_dir, nucleotide_params_second_order
):
    with utils.TempDirectory() as location:
        nucleotide_params_second_order = nucleotide_params_second_order._replace(
            out_dir=location
        )
        location += "0"
        orthogonal_polynomial(*nucleotide_params_second_order)

        basename = os.path.basename(nucleotide_params_second_order.seqs_filename)
        basename_pheno = os.path.basename(nucleotide_params_second_order.pheno_filename)
        expected_path = os.path.join(
            nucleotide_second_order_data_dir, basename + ".npz"
        )
        obtained_path = os.path.join(location, basename + ".npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            nucleotide_second_order_data_dir, basename_pheno + "_regressions.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_regressions.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            nucleotide_second_order_data_dir, basename_pheno + "_covs_with_F.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_covs_with_F.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = np.load(
            os.path.join(nucleotide_second_order_data_dir, basename_pheno + "_Fm.npy")
        )
        obtained_path = np.load(os.path.join(location, basename_pheno + "_Fm.npy"))
        np.testing.assert_array_equal(expected_path, obtained_path)


def test_protein_first_order(protein_data_dir, protein_params_first_order):

    with utils.TempDirectory() as location:
        protein_params_first_order = protein_params_first_order._replace(
            out_dir=location
        )
        location += "0"
        orthogonal_polynomial(*protein_params_first_order)

        basefile = os.path.abspath(protein_params_first_order.seqs_filename)
        assert get_seq_info(basefile, None, None, False)[:-4] == [18, 6, 6]

        basename = os.path.basename(protein_params_first_order.seqs_filename)

        basename_pheno = os.path.basename(protein_params_first_order.pheno_filename)
        expected_path = os.path.join(protein_data_dir, basename + ".npz")
        obtained_path = os.path.join(location, basename + ".npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            protein_data_dir, basename_pheno + "_regressions.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_regressions.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            protein_data_dir, basename_pheno + "_covs_with_F.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_covs_with_F.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = np.load(
            os.path.join(protein_data_dir, basename_pheno + "_Fm.npy")
        )
        obtained_path = np.load(os.path.join(location, basename_pheno + "_Fm.npy"))
        np.testing.assert_array_equal(expected_path, obtained_path)


def test_protein_padded_first_order(
    protein_data_dir, protein_params_first_order_padded
):

    with utils.TempDirectory() as location:
        protein_params_first_order_padded = protein_params_first_order_padded._replace(
            out_dir=location
        )
        location += "0"
        orthogonal_polynomial(*protein_params_first_order_padded)

        basefile = os.path.abspath(protein_params_first_order_padded.seqs_filename)
        assert get_seq_info(basefile, None, None, False)[:-4] == [21, 6, 10]

        basename = os.path.basename(protein_params_first_order_padded.seqs_filename)
        basename_pheno = os.path.basename(
            protein_params_first_order_padded.pheno_filename
        )
        expected_path = os.path.join(protein_data_dir, basename + ".npz")
        obtained_path = os.path.join(location, basename + ".npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            protein_data_dir, basename_pheno + "_regressions.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_regressions.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            protein_data_dir, basename_pheno + "_covs_with_F.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_covs_with_F.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = np.load(
            os.path.join(protein_data_dir, basename_pheno + "_Fm.npy")
        )
        obtained_path = np.load(os.path.join(location, basename_pheno + "_Fm.npy"))
        np.testing.assert_array_equal(expected_path, obtained_path)


def test_protein_paddded_custom_aa(protein_data_dir, protein_params_custom_aa):

    with utils.TempDirectory() as location:
        protein_params_custom_aa = protein_params_custom_aa._replace(out_dir=location)
        location += "0"
        orthogonal_polynomial(*protein_params_custom_aa)

        basefile = os.path.abspath(protein_params_custom_aa.seqs_filename)

        indices = [0, 1, 2, 4, 5]
        assert [
            get_seq_info(basefile, "ARSY", "protein", False)[x] for x in indices
        ] == [
            6,
            6,
            10,
            ["A", "R", "S", "Y", "z", "n"],
            ["A", "R", "S", "Y", "z", "n"],
        ]

        basename = os.path.basename(protein_params_custom_aa.seqs_filename)
        basename_pheno = os.path.basename(protein_params_custom_aa.pheno_filename)
        expected_path = os.path.join(protein_data_dir, basename + ".npz")
        obtained_path = os.path.join(location, basename + ".npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            protein_data_dir, basename_pheno + "_regressions.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_regressions.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            protein_data_dir, basename_pheno + "_covs_with_F.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_covs_with_F.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = np.load(
            os.path.join(protein_data_dir, basename_pheno + "_Fm.npy")
        )
        obtained_path = np.load(os.path.join(location, basename_pheno + "_Fm.npy"))
        np.testing.assert_array_equal(expected_path, obtained_path)


def test_protein_padded_custom_aa_2(protein_data_dir, protein_params_custom_aa_2):

    with utils.TempDirectory() as location:
        protein_params_custom_aa_2 = protein_params_custom_aa_2._replace(
            out_dir=location
        )
        location += "0"
        orthogonal_polynomial(*protein_params_custom_aa_2)

        basefile = os.path.abspath(protein_params_custom_aa_2.seqs_filename)

        indices = [0, 1, 2, 4, 5]
        assert [
            get_seq_info(basefile, "AR,SY", "protein", False)[x] for x in indices
        ] == [
            4,
            6,
            10,
            ["0", "1", "2", "3"],
            ["AR", "SY", "CDEFGHIKLMNPQTVW", "n"],
        ]

        basename = os.path.basename(protein_params_custom_aa_2.seqs_filename)
        basename_pheno = os.path.basename(protein_params_custom_aa_2.pheno_filename)
        expected_path = os.path.join(protein_data_dir, basename + ".npz")
        obtained_path = os.path.join(location, basename + ".npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            protein_data_dir, basename_pheno + "_regressions.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_regressions.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = os.path.join(
            protein_data_dir, basename_pheno + "_covs_with_F.npz"
        )
        obtained_path = os.path.join(location, basename_pheno + "_covs_with_F.npz")
        assert_equality(expected_path, obtained_path)
        expected_path = np.load(
            os.path.join(protein_data_dir, basename_pheno + "_Fm.npy")
        )
        obtained_path = np.load(os.path.join(location, basename_pheno + "_Fm.npy"))
        np.testing.assert_array_equal(expected_path, obtained_path)


@pytest.mark.parametrize(
    "text, alphabet, rows, alphabets",
    [
        # Sequences of different lengths, letters given without commas
        ("AAS\nSY\nYAA\n", "AS", ["AAS", "Szn", "zAA"], ["A", "S", "z", "n"]),
        # Every letter that occurs is named
        ("AAS\nSSA\n", "AS", ["AAS", "SSA"], ["A", "S"]),
        # An empty alphabet is the same as none
        ("AAS\nSYA\n", "", ["AAS", "SYA"], ["A", "S", "Y"]),
    ],
)
def test_alphabet_input_keeps_sequences_aligned(
    tmp_path, text, alphabet, rows, alphabets
):
    path = tmp_path / "seqs.txt"
    path.write_text(text)
    dm, sites, pop_size, seq, found, _, _ = get_seq_info(
        str(path), alphabet, "protein", False
    )
    assert (dm, sites, pop_size) == (len(alphabets), len(rows[0]), len(rows))
    assert ["".join(s).strip() for s in seq] == rows
    assert found == alphabets


def test_more_than_ten_groups_stay_aligned(tmp_path):
    path = tmp_path / "seqs.txt"
    path.write_text("ACDEFGHIKL\nMNPQRSTVWY\n")
    _, sites, pop_size, seq, alphabets, groups, _ = get_seq_info(
        str(path), "frequency_11aa", "protein", False
    )
    assert len(alphabets) == 11
    assert [len(s) for s in seq] == [sites] * pop_size
    for letters, row in zip(["ACDEFGHIKL", "MNPQRSTVWY"], seq):
        for letter, group in zip(letters, row):
            assert letter in groups[alphabets.index(group)]


def test_rna_groups_include_u(tmp_path):
    path = tmp_path / "seqs.txt"
    path.write_text("AUG\nGCU\n")
    _, _, _, seq, alphabets, groups, _ = get_seq_info(str(path), "A,G", "RNA", False)
    assert alphabets == ["0", "1", "2"]
    assert groups == ["A", "G", "CU"]
    assert ["".join(s) for s in seq] == ["021", "122"]


def test_dayhoff_groups(tmp_path):
    path = tmp_path / "seqs.txt"
    path.write_text("ACDEFGHIKL\nMNPQRSTVWY\n")
    dm, sites, pop_size, seq, alphabets, groups, _ = get_seq_info(
        str(path), "dayhoff", "protein", False
    )
    assert (dm, sites, pop_size) == (6, 10, 2)
    assert groups == ["AGPST", "C", "DENQ", "HKR", "ILMV", "FWY"]
    assert alphabets == ["0", "1", "2", "3", "4", "5"]
    assert ["".join(s) for s in seq] == ["0122503434", "4202300455"]
