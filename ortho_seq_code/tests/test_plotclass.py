import os

import matplotlib
import numpy as np
import pytest
from click.testing import CliRunner

matplotlib.use("Agg")

from ortho_seq_code.plotclass import rf1d, rf1d_run

# Three sites, two letters
VALUES = np.array([[0.1, -0.2], [0.3, -0.4], [0.5, -0.6]])


@pytest.fixture
def regressions(tmp_path):
    path = tmp_path / "regressions.npz"
    np.savez(path, first=np.zeros(1), rFon1D=VALUES)
    return str(path)


@pytest.mark.parametrize(
    "action", ["barplot", "density", "summary", "heatmap", "boxplot", "sort", "ALL"]
)
@pytest.mark.parametrize("phenotype", [None, "ELISA"])
@pytest.mark.parametrize("save", [False, True])
def test_every_action_runs_without_the_optional_flags(
    regressions, tmp_path, action, phenotype, save
):
    args = [regressions, "--alphbt_input", "A,S", "--action", action]
    if phenotype:
        args += ["--phenotype", phenotype]
    if save:
        args += ["--out_dir", str(tmp_path / "out")]
    result = CliRunner().invoke(rf1d_run, args)
    assert result.exit_code == 0, result.output
    # The file that is announced is the file that exists
    for line in result.output.splitlines():
        if line.startswith("saved regression graph as"):
            assert os.path.isfile(line.split(" as ", 1)[1])


def test_density_of_one_letter_uses_that_letter(monkeypatch):
    seen = []
    monkeypatch.setattr(
        "ortho_seq_code.plotclass.sns.displot", lambda x, **_: seen.append(list(x))
    )
    rf1d(VALUES.copy(), "A,S").density(alphabet_item="S")
    assert seen == [[-0.2, -0.4, -0.6]]
