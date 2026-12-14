"""B21: _is_sibling_within_candidates must compare chromosome names by value, not identity.

`ins_chrm is not src_chrm` skipped a chromosome whose name was an equal but distinct string
(one built at run time, e.g. read from a file), so a sibling transduction was not matched.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "xtea"))

import x_orphan_transduction as xot  # noqa: E402


def test_is_sibling_within_candidates_equal_not_identical_name():
    """An equal chromosome string built at run time ("chr" + "1") must still match "chr1"."""
    xo = object.__new__(xot.XOrphanTransduction)  # the method reads no instance state
    src = "".join(["chr", "1"])
    assert src is not "chr1"  # noqa: F632 - the point of the test
    m = {"chr1": {1000: 0.5}}
    assert xo._is_sibling_within_candidates(m, src, 1500, 2000) == ("chr1", 1000, 0.5)
