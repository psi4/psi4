import numpy as np
import pytest

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]


@pytest.mark.parametrize("values,expected", [
    ([1.0], 0),
    ([1.0, -3.0, 2.0], 1),
    ([-5.0, 1.0, 2.0], 0),
    ([1.0, 2.0, -7.5], 2),
    ([0.5, 0.5, 0.5, 0.5], 0),
])
def test_idamax(values, expected):
    """IDAMAX returns the zero-based position of the largest absolute value."""
    vec = psi4.core.Vector.from_array(np.array(values))
    assert psi4.core.IDAMAX(0, len(values), vec, 1) == expected


def test_idamax_random():
    rng = np.random.default_rng(20260910)
    for _ in range(50):
        arr = rng.uniform(-10.0, 10.0, size=rng.integers(1, 200))
        vec = psi4.core.Vector.from_array(arr)
        assert psi4.core.IDAMAX(0, arr.size, vec, 1) == int(np.argmax(np.abs(arr)))


@pytest.mark.parametrize("values,length,inc,expected", [
    ([1.0, 50.0, -4.0, 50.0, 2.0, 50.0, -6.0], 4, 2, 3),
    ([1.0, 50.0, 50.0, -7.0, 50.0, 50.0, 3.0], 3, 3, 1),
])
def test_idamax_stride(values, length, inc, expected):
    """With inc > 1 the position counts strided elements; skipped entries are never chosen."""
    vec = psi4.core.Vector.from_array(np.array(values))
    assert psi4.core.IDAMAX(0, length, vec, inc) == expected


def test_idamax_stride_random():
    rng = np.random.default_rng(20261207)
    for inc in range(2, 6):
        for _ in range(20):
            length = int(rng.integers(1, 100))
            arr = rng.uniform(-10.0, 10.0, size=1 + (length - 1) * inc)
            vec = psi4.core.Vector.from_array(arr)
            assert psi4.core.IDAMAX(0, length, vec, inc) == int(np.argmax(np.abs(arr[::inc])))


@pytest.mark.parametrize("inc", [0, -1])
def test_idamax_nonpositive_stride(inc):
    """A non-positive stride selects no element, as in reference BLAS; the position is 0."""
    vec = psi4.core.Vector.from_array(np.array([1.0, -3.0, 2.0]))
    assert psi4.core.IDAMAX(0, 3, vec, inc) == 0
