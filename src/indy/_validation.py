"""Shared numerical input validation."""

import numpy as np
from numpy.typing import ArrayLike, NDArray


def finite_array(value: ArrayLike, name: str) -> NDArray[np.float64]:
    result = np.asarray(value, dtype=float)
    if not np.all(np.isfinite(result)):
        raise ValueError(f"{name} must contain only finite numbers")
    return result


def positive_scalar(value: float, name: str) -> float:
    result = float(value)
    if not np.isfinite(result) or result <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return result


def poisson_ratio(value: float, name: str) -> float:
    result = float(value)
    if not np.isfinite(result) or not -1 < result < 0.5:
        raise ValueError(f"{name} must be between -1 and 0.5")
    return result
