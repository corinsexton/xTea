"""Unit tests for xtea/td_decoy_library.py (decoy block construction and lookup).

Expected values are derived by hand from the module's documented contract: records are
looked up by the header's first whitespace token, the first record of a name wins, headers
keep their comment fields, the ALU.fa records get an "ALU_" header prefix, and line wrapping
is preserved verbatim. tests/test_td_decoy_library.py covers the 45-record order, reordered
input, a missing record and the by-name append; this file adds parser edge cases, the
round-trip of the text form, duplicate handling and the all/none/partial append cases.
"""
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "xtea"))

import td_decoy_library as tdl  # noqa: E402

ALU_NAMES = tdl.DECOY_SOURCES[3][1]
SVA_NAMES = ("SVA_A", "SVA_B", "SVA_C", "SVA_D", "SVA_E", "SVA_F")


def _consensus(tmp_path, alu_extra="", sva_extra="", line_text=None):
    """A complete tiny consensus directory: every name in DECOY_SOURCES, one record each."""
    d = tmp_path / "consensus"
    d.mkdir()
    (d / "transduction_decoy.fa").write_text(
        line_text if line_text is not None else ">LINE1 x\nAAAA\nAA\n>SVA\nCCCC\n>ALU\nGGGG\n")
    (d / "HERV.fa").write_text(">HERV-K\tLTR\nTTTTTT\n")
    (d / "SVA.fa").write_text(
        sva_extra + "".join(">{0}  SINE    Homo sapiens\nAC{0}\n".format(n) for n in SVA_NAMES))
    (d / "ALU.fa").write_text(
        alu_extra + "".join(">{0}\tSINE1/7SL\nGT{1}\n".format(n, i)
                            for i, n in enumerate(ALU_NAMES)))
    return str(d)


# --- constants ------------------------------------------------------------------------------

def test_n_decoy_records_is_45():
    """3 + 1 + 6 + 35 records from the four sources, counted by hand from DECOY_SOURCES."""
    assert tdl.N_DECOY_RECORDS == 45
    assert [len(n) for _, n, _ in tdl.DECOY_SOURCES] == [3, 1, 6, 35]


def test_only_the_alu_source_carries_a_prefix():
    """Only ALU.fa gets "ALU_" (the packaged block names Alu subfamilies ALU_AluY etc.)."""
    assert [(b, p) for b, _, p in tdl.DECOY_SOURCES] == [
        ("transduction_decoy.fa", ""), ("HERV.fa", ""), ("SVA.fa", ""), ("ALU.fa", "ALU_")]


# --- record_name ------------------------------------------------------------------------------

@pytest.mark.parametrize("header,expected", [
    ("SVA_A  SINE    Homo sapiens", "SVA_A"),
    ("AluY\tSINE1/7SL", "AluY"),
    ("  leading", "leading"),
    ("", ""),
    ("   ", ""),
    ("chr1~10~20~L1HS~0L", "chr1~10~20~L1HS~0L"),
])
def test_record_name_is_first_whitespace_token(header, expected):
    """The first str.split() token, or "" when there is none (hand-derived)."""
    assert tdl.record_name(header) == expected


# --- read_fasta_raw ---------------------------------------------------------------------------

def test_read_fasta_raw_keeps_wrapping_and_comments(tmp_path):
    """Each record keeps its own line list and the full header without '>'."""
    p = tmp_path / "a.fa"
    p.write_text(">r1 desc here\nACGT\nAC\n>r2\nGGG\n")
    assert tdl.read_fasta_raw(str(p)) == [("r1 desc here", ["ACGT", "AC"]), ("r2", ["GGG"])]


def test_read_fasta_raw_keeps_blank_lines_and_drops_preamble(tmp_path):
    """A blank sequence line is kept as ""; text before the first header is discarded."""
    p = tmp_path / "a.fa"
    p.write_text("junk\n>r1\nAC\n\nGT\n>r2\n")
    assert tdl.read_fasta_raw(str(p)) == [("r1", ["AC", "", "GT"]), ("r2", [])]


def test_read_fasta_raw_without_trailing_newline(tmp_path):
    """The final line is read even with no terminating newline."""
    p = tmp_path / "a.fa"
    p.write_text(">r1\nACGT")
    assert tdl.read_fasta_raw(str(p)) == [("r1", ["ACGT"])]


def test_read_fasta_raw_empty_file(tmp_path):
    """An empty file has no records."""
    p = tmp_path / "a.fa"
    p.write_text("")
    assert tdl.read_fasta_raw(str(p)) == []


# --- decoy_block_text -------------------------------------------------------------------------

def test_decoy_block_text_format():
    """'>' + header, then each line, every line newline-terminated (hand-written)."""
    block = [("A x", ["AC", "G"]), ("B", [])]
    assert tdl.decoy_block_text(block) == ">A x\nAC\nG\n>B\n"


def test_decoy_block_text_empty():
    """An empty block is the empty string."""
    assert tdl.decoy_block_text([]) == ""


def test_text_round_trips_through_read_fasta_raw(tmp_path):
    """decoy_block_text then read_fasta_raw reproduces the block exactly."""
    block = [("LINE1 c", ["AAAA", "AA"]), ("ALU_AluY\tSINE", ["GT", "", "C"])]
    p = tmp_path / "rt.fa"
    p.write_text(tdl.decoy_block_text(block))
    assert tdl.read_fasta_raw(str(p)) == block


# --- fasta_record_names -----------------------------------------------------------------------

def test_fasta_record_names(tmp_path):
    """The set of first header tokens; sequence lines are ignored."""
    p = tmp_path / "a.fa"
    p.write_text(">x one\nAC\n>y\tz\nGG\n>x\nTT\nNOT>header\n")
    assert tdl.fasta_record_names(str(p)) == {"x", "y"}


def test_fasta_record_names_empty_header(tmp_path):
    """A bare '>' line contributes the empty name."""
    p = tmp_path / "a.fa"
    p.write_text(">\nAC\n")
    assert tdl.fasta_record_names(str(p)) == {""}


# --- build_decoy_block ------------------------------------------------------------------------

def test_build_decoy_block_headers_and_order(tmp_path):
    """45 records: headers carry comments verbatim, ALU ones are prefixed with ALU_."""
    block = tdl.build_decoy_block(_consensus(tmp_path))
    headers = [h for h, _ in block]
    assert len(block) == 45
    assert headers[:4] == ["LINE1 x", "SVA", "ALU", "HERV-K\tLTR"]
    assert headers[4] == "SVA_A  SINE    Homo sapiens"
    assert headers[10] == "ALU_AluJo\tSINE1/7SL"
    assert headers[-1] == "ALU_AluYb8a1\tSINE1/7SL"
    assert [tdl.record_name(h) for h in headers[10:]] == ["ALU_" + n for n in ALU_NAMES]


def test_build_decoy_block_keeps_line_wrapping(tmp_path):
    """LINE1's two-line body ["AAAA","AA"] is kept as two lines, not joined."""
    block = tdl.build_decoy_block(_consensus(tmp_path))
    assert block[0][1] == ["AAAA", "AA"]
    assert block[10][1] == ["GT0"]


def test_first_duplicate_name_wins(tmp_path):
    """With two AluY records, the first one in the file is taken (setdefault)."""
    d = _consensus(tmp_path, alu_extra=">AluY first\nFIRST\n")
    block = tdl.build_decoy_block(d)
    i = 10 + ALU_NAMES.index("AluY")
    assert block[i] == ("ALU_AluY first", ["FIRST"])


def test_extra_records_are_ignored(tmp_path):
    """Records whose names are not listed (SVA_S1) never enter the block."""
    d = _consensus(tmp_path, sva_extra=">SVA_S1\nNNNN\n")
    names = [tdl.record_name(h) for h, _ in tdl.build_decoy_block(d)]
    assert "SVA_S1" not in names and len(names) == 45


def test_name_match_is_on_token_not_prefix(tmp_path):
    """A record named "LINE1x" does not satisfy "LINE1", so the block build raises."""
    d = _consensus(tmp_path, line_text=">LINE1x\nAA\n>SVA\nCC\n>ALU\nGG\n")
    with pytest.raises(ValueError) as e:
        tdl.build_decoy_block(d)
    assert "LINE1" in str(e.value) and "transduction_decoy.fa" in str(e.value)


def test_missing_file_raises_naming_it(tmp_path):
    """Removing ALU.fa raises ValueError naming that file."""
    d = _consensus(tmp_path)
    os.remove(os.path.join(d, "ALU.fa"))
    with pytest.raises(ValueError) as e:
        tdl.build_decoy_block(d)
    assert "ALU.fa" in str(e.value)


# --- write_missing_decoys ---------------------------------------------------------------------

def test_write_missing_decoys_none_present(tmp_path):
    """A flank library with no decoy names gets all 45 appended, in block order."""
    d = _consensus(tmp_path)
    flank = tmp_path / "flank.fa"
    flank.write_text(">chr1~1~2~L1HS~0L\nACGT\n")
    out = tmp_path / "out.fa"
    names = tdl.write_missing_decoys(str(flank), d, str(out))
    block = tdl.build_decoy_block(d)
    assert names == [tdl.record_name(h) for h, _ in block]
    assert out.read_text() == tdl.decoy_block_text(block)


def test_write_missing_decoys_all_present(tmp_path):
    """A library that already has every name gets nothing, and an empty file is written."""
    d = _consensus(tmp_path)
    flank = tmp_path / "flank.fa"
    flank.write_text(tdl.decoy_block_text(tdl.build_decoy_block(d)))
    out = tmp_path / "out.fa"
    assert tdl.write_missing_decoys(str(flank), d, str(out)) == []
    assert out.read_text() == ""


def test_write_missing_decoys_partial(tmp_path):
    """Names present by token (with different comments/sequence) are skipped; the rest written."""
    d = _consensus(tmp_path)
    flank = tmp_path / "flank.fa"
    flank.write_text(">LINE1 other comment\nTTTT\n>ALU_AluY\nNN\n>HERV-K\nA\n")
    out = tmp_path / "out.fa"
    names = tdl.write_missing_decoys(str(flank), d, str(out))
    assert len(names) == 42
    assert names[:2] == ["SVA", "ALU"]
    assert "LINE1" not in names and "HERV-K" not in names and "ALU_AluY" not in names
    assert tdl.fasta_record_names(str(out)) == set(names)


def test_unprefixed_alu_name_does_not_count_as_present(tmp_path):
    """The flank's "AluY" is not the block's "ALU_AluY", so ALU_AluY is still appended."""
    d = _consensus(tmp_path)
    flank = tmp_path / "flank.fa"
    flank.write_text(">AluY\nNN\n")
    out = tmp_path / "out.fa"
    assert "ALU_AluY" in tdl.write_missing_decoys(str(flank), d, str(out))
