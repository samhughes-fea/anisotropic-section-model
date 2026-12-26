# anisotropic_section_model/solid/wall_line.py
"""Reference lines of shear-deformable walls, straight or curved.

A curved wall is given by points on it between its two section points. The line through them is
the cubic spline with their chord lengths as parameter (one point: a parabola), then measured by
its own length, so that a fraction of a wall is a fraction of its length.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import numpy.typing as npt
from scipy.interpolate import CubicSpline

__all__ = ["WallLine"]

Array = npt.NDArray[np.float64]


class WallLine:
    """The reference line of a wall from ``start`` to ``end``, through ``between`` (m, 2) if curved."""

    def __init__(self, start: npt.ArrayLike, end: npt.ArrayLike, between: Optional[npt.ArrayLike] = None) -> None:
        self.start, self.end = (np.asarray(p, dtype=np.float64) for p in (start, end))
        self.curve: Optional[CubicSpline] = None
        self.length = float(np.linalg.norm(self.end - self.start))
        if between is None:
            return
        inner = np.atleast_2d(np.asarray(between, dtype=np.float64))
        if inner.shape[1:] != (2,) or not np.isfinite(inner).all():
            raise ValueError("a curved wall needs points (y, z) between its ends")
        points = np.vstack([self.start, inner, self.end])
        steps = np.linalg.norm(np.diff(points, axis=0), axis=1)
        if steps.min() <= 1e-9 * steps.sum():
            raise ValueError("two points of a curved wall coincide")
        self.curve = CubicSpline(np.concatenate([[0.0], np.cumsum(steps)]), points)
        # the length up to each knot, by Gauss's rule on short panels
        self._knots = np.unique(np.concatenate([np.linspace(a, b, 9) for a, b in zip(self.curve.x, self.curve.x[1:])]))
        self._lengths = np.concatenate([[0.0], np.cumsum([self._panel(a, b) for a, b in zip(self._knots, self._knots[1:])])])
        self.length = float(self._lengths[-1])

    def _panel(self, a: float, b: float) -> float:
        assert self.curve is not None
        x, w = np.polynomial.legendre.leggauss(8)
        at = 0.5 * (a + b) + 0.5 * (b - a) * x
        return float(0.5 * (b - a) * w @ np.linalg.norm(self.curve(at, 1), axis=1))

    def _parameter(self, fraction: float) -> float:
        """The curve's parameter at a fraction of its length."""
        assert self.curve is not None
        s = fraction * self.length
        k = int(np.clip(np.searchsorted(self._lengths, s, side="right") - 1, 0, len(self._knots) - 2))
        u = float(np.interp(s, self._lengths, self._knots))
        for _ in range(8):
            step = (self._lengths[k] + self._panel(self._knots[k], u) - s) / float(np.linalg.norm(self.curve(u, 1)))
            u -= step
            if abs(step) < 1e-14 * self._knots[-1]:
                break
        return u

    def at(self, fraction: float) -> Array:
        """The point at a fraction of the wall's length."""
        if self.curve is None or fraction in (0.0, 1.0):
            return self.start + fraction * (self.end - self.start) if fraction != 1.0 else self.end
        return np.asarray(self.curve(self._parameter(fraction)))

    def tangent(self, fraction: float) -> Array:
        """The unit vector along the wall there."""
        d = self.end - self.start if self.curve is None else self.curve(self._parameter(fraction), 1)
        return np.asarray(d / np.linalg.norm(d))

    def normal(self, fraction: float) -> Array:
        """The unit normal ``x cross s`` there."""
        t = self.tangent(fraction)
        return np.array([-t[1], t[0]])
