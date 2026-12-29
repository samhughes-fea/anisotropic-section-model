"""The sign of a mode shape, chosen so that round-off cannot turn it round."""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

#: entries this close to the largest one, relative to it, count as equal to it
SIGN_TIE = 1e-6


def leading_entry(size: npt.ArrayLike) -> int:
    """Index of the largest of ``size`` (not negative), the first of those that tie for it.

    On a symmetric section a mode holds its largest value at two or more places, often with opposite
    signs. Round-off would choose between them, and the mode's sign would change from one solve to the next.
    Without a tie this is ``argmax``.
    """
    size = np.asarray(size)
    return int(np.argmax(size >= (1.0 - SIGN_TIE) * size.max()))


def mode_signs(X: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Signs (+1 or -1) that make each column's leading entry positive."""
    return np.array([-1.0 if x[leading_entry(np.abs(x))] < 0.0 else 1.0 for x in X.T])
