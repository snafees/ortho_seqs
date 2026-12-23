import numpy as np
import pytest

import ortho_seq_code.sr as sr


@pytest.fixture
def rng():
    return np.random.RandomState(0)


@pytest.mark.parametrize("a_axes, b_axes", [(1, 1), (1, 2), (2, 1), (2, 2)])
def test_outer_general(rng, a_axes, b_axes):
    a, b = rng.normal(size=(3,) * a_axes), rng.normal(size=(3,) * b_axes)
    result = sr.outer_general(a, b)
    assert result.shape == a.shape + b.shape
    for i in np.ndindex(a.shape):
        for j in np.ndindex(b.shape):
            assert result[i + j] == a[i] * b[j]


@pytest.mark.parametrize("a_axes, b_axes", [(1, 1), (2, 1), (2, 2), (3, 1), (4, 2)])
def test_inner_general(rng, a_axes, b_axes):
    a, b = rng.normal(size=(3,) * a_axes), rng.normal(size=(3,) * b_axes)
    result = np.array(sr.inner_general(a, b))
    assert result.shape == a.shape[: a_axes - b_axes]
    for i in np.ndindex(result.shape):
        expected = sum(a[i + j] * b[j] for j in np.ndindex(b.shape))
        np.testing.assert_allclose(result[i], expected)
