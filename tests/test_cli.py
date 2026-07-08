import json
from pathlib import Path

from click.testing import CliRunner

from histo_shape_complimentarity.cli import main

FIXTURES = Path(__file__).parent / "fixtures"
PDB = FIXTURES / "8gvi_1_aligned_renumbered.pdb"
ANNOTATIONS = FIXTURES / "8gvi_1_aligned_annotations.json"


def test_cli_writes_json(tmp_path):
    out = tmp_path / "sc.json"
    runner = CliRunner()
    result = runner.invoke(
        main, [str(PDB), "--query", "A", "--target", "H", "--output", str(out)]
    )
    assert result.exit_code == 0, result.output
    assert out.exists()
    data = json.loads(out.read_text())
    assert data["query"] == "A"
    assert data["target"] == "H"
    assert "sc" in data


def test_cli_missing_required_option():
    runner = CliRunner()
    result = runner.invoke(main, [str(PDB), "--query", "A"])
    assert result.exit_code != 0


def test_cli_annotations_driven(tmp_path):
    out = tmp_path / "sc.json"
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            str(PDB),
            "--query",
            "cdr:VA:cdr3",
            "--target",
            "P",
            "--annotations",
            str(ANNOTATIONS),
            "--tcr-index",
            "0",
            "--output",
            str(out),
        ],
    )
    assert result.exit_code == 0, result.output
    data = json.loads(out.read_text())
    assert data["query"] == "cdr:VA:cdr3"


def test_cli_cdr_without_annotations_errors():
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            str(PDB),
            "--query",
            "cdr:VA:cdr3",
            "--target",
            "P",
            "--output",
            "/tmp/wontbewritten.json",
        ],
    )
    assert result.exit_code != 0
