from pathlib import Path

import pytest

from histo_shape_complimentarity import HistoShapeComplimentarity, StructureError
from histo_shape_complimentarity.selectors import SelectorError

FIXTURES = Path(__file__).parent / "fixtures"
PDB = FIXTURES / "8gvi_1_aligned_renumbered.pdb"
ANNOTATIONS = FIXTURES / "8gvi_1_aligned_annotations.json"


@pytest.fixture(scope="module")
def h():
    return HistoShapeComplimentarity(PDB)


def test_whole_chain_vs_whole_chain(h):
    result = h.compute(query="A", target="H")
    assert -1.0 <= result["sc"] <= 1.0
    assert result["atoms_a"] > 0
    assert result["atoms_b"] > 0
    assert result["median_distance"] > 0
    assert result["trimmed_area"] > 0


def test_manual_patch_vs_annotation_patch_match(h):
    manual = h.compute(query="A:105-117", target="P")
    annotated = h.compute(
        query="cdr:VA:cdr3", target="P", annotations=ANNOTATIONS, tcr_index=0
    )
    for key in ("sc", "median_distance", "trimmed_area", "atoms_a", "atoms_b"):
        assert manual[key] == annotated[key]
    assert manual["query"] == "A:105-117"
    assert annotated["query"] == "cdr:VA:cdr3"


def test_manual_patch_contacts_peptide(h):
    result = h.compute(query="A:105-117", target="P")
    assert result["atoms_a"] > 0
    assert result["atoms_b"] > 0


def test_cdr_token_without_annotations_raises(h):
    with pytest.raises(SelectorError):
        h.compute(query="cdr:VA:cdr3", target="P")


def test_unknown_chain_lists_available(h):
    with pytest.raises(StructureError, match="available chains"):
        h.compute(query="Z", target="P")


def test_tcr_index_out_of_range(h):
    with pytest.raises(SelectorError, match="tcr_index"):
        h.compute(
            query="cdr:VA:cdr3", target="P", annotations=ANNOTATIONS, tcr_index=5
        )


def test_write_json(h, tmp_path):
    result = h.compute(query="A", target="H")
    out = tmp_path / "sc.json"
    h.write_json(result, out)
    assert out.exists()
    import json

    assert json.loads(out.read_text()) == result
