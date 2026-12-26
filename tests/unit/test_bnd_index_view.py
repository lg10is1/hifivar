"""BND index QC differentiates original links from prefix-only candidates."""
from pathlib import Path

import pytest

from hifivar.bnd_index_view import classify, run
from hifivar.exceptions import InputValidationError


def bnd(i, key, pos, other, partner):
    return dict(record_ordinal=i, record_id=key, mate_ids=partner,
                junction=dict(position=pos, mate_position=other, contig="chr1", mate_contig="chr1",
                              mate_side="right", local_side="right"))


@pytest.mark.parametrize("pre,expected", [("", "EXACT_RECIPROCAL"), ("0_", "PREFIX_CANDIDATE")])
def test_links_must_be_reciprocal(pre, expected):
    a, b = bnd(1, pre+"A", 12, 34, ["B"]), bnd(2, pre+"B", 34, 12, ["A"])
    assert [r["status"] for r in classify([a, b])] == [expected, expected]
    b["junction"]["mate_position"] = 13
    assert all(r["status"] == "DISCORDANT" for r in classify([a, b]))
    assert a["mate_ids"] == ["B"]


def test_missing_duplicate_and_ambiguous_links():
    a, b = bnd(1, "A", 12, 34, ["B"]), bnd(2, "B", 34, 12, [])
    assert [r["status"] for r in classify([a, b])] == ["DISCORDANT", "NO_MATEID"]
    assert classify([a])[0]["status"] == "UNRESOLVED"
    assert classify([a, b, b])[0]["status"] == "AMBIGUOUS"
    a["mate_ids"] = ["B", "C"]
    assert classify([a, b])[0]["status"] == "AMBIGUOUS"


def test_prefix_never_overrules_literal_or_crosses_callers():
    a = bnd(1, "0_A", 12, 34, ["B"])
    b = bnd(2, "1_B", 34, 12, ["A"])
    assert classify([a, b])[0]["status"] == "UNRESOLVED"
    b["record_id"] = "0_B"
    assert classify([a, b, bnd(3, "B", 35, 12, ["A"])])[0]["status"] == "DISCORDANT"


def test_index_view_checks_input_before_writing(tmp_path: Path):
    pytest.importorskip("pysam")
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nACGT\n")
    Path(str(ref)+".fai").write_text("chr1\t4\t6\t4\t5\n")
    source = tmp_path / "a.vcf"
    source.write_text("##fileformat=VCFv4.4\n")
    with pytest.raises(InputValidationError, match="SHA256"):
        run(source, ref, "S", "0"*64, tmp_path/"view")
    assert not (tmp_path/"view").exists()
