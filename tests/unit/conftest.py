"""Isolation for the unit tests: every test sees the same module-level settings.

`global_values` holds process-wide settings (read length, insert size, coverage, cutoffs) that
pipeline code changes in place through its `set_*` functions; for example
`x_vaf_background.control_counts` calls `set_read_length` and `set_insert_size` in the calling
process. A test that reaches such code, here or in the older tests under tests/, would otherwise
change the expected values of every test that runs after it. This fixture snapshots the
module's upper-case globals before each unit test and restores them afterwards, and resets them
to the import-time values at the start of the first one, so results do not depend on test order.
"""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "xtea"))
import global_values  # noqa: E402

_PRISTINE = {k: v for k, v in vars(global_values).items() if k.isupper()}


def _restore(snapshot):
    for k in [k for k in vars(global_values) if k.isupper() and k not in snapshot]:
        delattr(global_values, k)
    for k, v in snapshot.items():
        setattr(global_values, k, v)


@pytest.fixture(autouse=True)
def _pristine_global_values():
    _restore(_PRISTINE)
    yield
    _restore(_PRISTINE)
