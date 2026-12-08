"""
# test_memory_limit.py

The default data size limit is derived from the available memory.
"""
from types import SimpleNamespace
from unittest import mock

import blimpy as bl
from blimpy.io.base_reader import GIGA, Reader
from tests.data import voyager_h5

MEGA = 1024 ** 2


def available_memory(n_bytes):
    """Pretend that psutil reports n_bytes of available memory."""
    return mock.patch("psutil.virtual_memory",
                      return_value=SimpleNamespace(available=n_bytes))


def default_limit(n_bytes):
    with available_memory(n_bytes):
        return Reader().max_data_array_size


def test_default_limit():
    assert default_limit(512 * MEGA) == 512 * MEGA
    assert default_limit(GIGA) == GIGA
    assert default_limit(GIGA + MEGA) == GIGA
    assert default_limit(2 * GIGA) == GIGA
    assert default_limit(8 * GIGA) == 7 * GIGA


def test_load_with_just_over_one_gigabyte_available():
    """A 64 MB selection must still be loaded, not replaced by array([0])."""
    with available_memory(GIGA + MEGA):
        wf = bl.Waterfall(voyager_h5)
    assert wf.data.shape == (16, 1, 1048576)
