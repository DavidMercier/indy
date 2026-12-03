"""Load-displacement measurements."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._validation import finite_array


@dataclass(frozen=True)
class IndentationCurve:
    """A sampled curve; depth and load are in metres and newtons."""

    depth: NDArray[np.float64]
    load: NDArray[np.float64]
    stiffness: NDArray[np.float64] | None = None

    def __post_init__(self) -> None:
        depth = finite_array(self.depth, "depth")
        load = finite_array(self.load, "load")
        if depth.ndim != 1 or depth.size < 2 or load.shape != depth.shape:
            raise ValueError("depth and load must be equal-length 1D arrays of at least two samples")
        stiffness = None
        if self.stiffness is not None:
            stiffness = finite_array(self.stiffness, "stiffness")
            if stiffness.shape != depth.shape:
                raise ValueError("stiffness must have the same shape as depth")
            stiffness = stiffness.copy()
            stiffness.setflags(write=False)
        depth, load = depth.copy(), load.copy()
        depth.setflags(write=False)
        load.setflags(write=False)
        object.__setattr__(self, "depth", depth)
        object.__setattr__(self, "load", load)
        object.__setattr__(self, "stiffness", stiffness)

    @classmethod
    def from_csv(
        cls, path: str | Path, *, depth_column: int = 0, load_column: int = 1,
        stiffness_column: int | None = None, delimiter: str = ",", skiprows: int = 0,
        depth_scale: float = 1.0, load_scale: float = 1.0, stiffness_scale: float = 1.0,
    ) -> "IndentationCurve":
        """Read numeric columns, applying explicit conversion factors to SI units."""
        for value, name in ((depth_scale, "depth_scale"), (load_scale, "load_scale"),
                            (stiffness_scale, "stiffness_scale")):
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive")
        data = np.loadtxt(path, delimiter=delimiter, skiprows=skiprows, ndmin=2)
        stiffness: ArrayLike | None = None
        if stiffness_column is not None:
            stiffness = data[:, stiffness_column] * stiffness_scale
        return cls(data[:, depth_column] * depth_scale, data[:, load_column] * load_scale, stiffness)

    def loading_work(self) -> float:
        """Integrate load against depth in joules, for a monotonic loading segment."""
        if np.any(np.diff(self.depth) < 0):
            raise ValueError("loading work requires nondecreasing depth")
        return float(np.sum((self.load[:-1] + self.load[1:]) * np.diff(self.depth) / 2))
