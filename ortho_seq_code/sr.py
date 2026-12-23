import numpy as np


def inner_general(a, b):
    """Multiply ``b`` with the last axes of ``a`` and add up the products.

    ``a`` has at least as many axes as ``b``. If both have the same shape the
    result is a single number, otherwise it is a nested list with the axes of
    ``a`` that are left over.
    """
    return np.tensordot(a, b, axes=np.ndim(b)).tolist()


def outer_general(A, B):
    """Multiply every element of ``A`` with every element of ``B``."""
    return np.multiply.outer(A, B)
