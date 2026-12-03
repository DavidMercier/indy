"""Slip-system geometry and Luster-Morris compatibility."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.spatial.transform import Rotation

from ._validation import finite_array, positive_scalar


@dataclass(frozen=True)
class SlipSystems:
    """Slip-plane normals and directions expressed in one Cartesian frame."""

    normals: NDArray[np.float64]
    directions: NDArray[np.float64]

    def __post_init__(self) -> None:
        n = finite_array(self.normals, "normals")
        d = finite_array(self.directions, "directions")
        if n.ndim != 2 or n.shape[1:] != (3,) or n.shape[0] == 0 or d.shape != n.shape:
            raise ValueError("normals and directions must have matching shape (n, 3), n > 0")
        nn, dn = np.linalg.norm(n, axis=1), np.linalg.norm(d, axis=1)
        if np.any(nn == 0) or np.any(dn == 0):
            raise ValueError("slip vectors must be nonzero")
        n, d = n / nn[:, None], d / dn[:, None]
        if np.any(np.abs(np.sum(n * d, axis=1)) > 1e-8):
            raise ValueError("each slip direction must lie in its slip plane")
        n.setflags(write=False)
        d.setflags(write=False)
        object.__setattr__(self, "normals", n)
        object.__setattr__(self, "directions", d)

    def rotated(self, rotation: ArrayLike) -> "SlipSystems":
        """Rotate crystal vectors into the sample frame using a proper 3x3 matrix."""
        r = finite_array(rotation, "rotation")
        if (r.shape != (3, 3) or not np.allclose(r.T @ r, np.eye(3), atol=1e-8, rtol=0)
                or not np.isclose(np.linalg.det(r), 1.0, atol=1e-8, rtol=0)):
            raise ValueError("rotation must be a proper orthogonal 3x3 matrix")
        return SlipSystems(self.normals @ r.T, self.directions @ r.T)


def bunge_rotation(angles: ArrayLike, *, degrees: bool = True) -> NDArray[np.float64]:
    """Crystal-to-sample rotation from Bunge ZXZ angles (phi1, Phi, phi2)."""
    angles_array = finite_array(angles, "angles")
    if angles_array.shape != (3,):
        raise ValueError("angles must be a three-element Euler angle vector")
    return Rotation.from_euler("ZXZ", angles_array, degrees=degrees).as_matrix()


def cubic_slip_systems(structure: str) -> SlipSystems:
    """Generate FCC {111}<110> or BCC {110}<111> systems, without sign duplicates."""
    if structure == "fcc":
        normal, direction = np.array([1, 1, 1]), np.array([1, -1, 0])
    elif structure == "bcc":
        normal, direction = np.array([1, 1, 0]), np.array([1, -1, 1])
    else:
        raise ValueError("structure must be 'fcc' or 'bcc'")

    def canonical(vector: NDArray[np.float64]) -> tuple[int, ...]:
        v = np.rint(vector).astype(int)
        if v[np.flatnonzero(v)[0]] < 0:
            v = -v
        return tuple(v.tolist())

    pairs = sorted({(canonical(r @ normal), canonical(r @ direction))
                    for r in Rotation.create_group("O").as_matrix()})
    return SlipSystems([pair[0] for pair in pairs], [pair[1] for pair in pairs])


def mprime(first: SlipSystems, second: SlipSystems) -> NDArray[np.float64]:
    """Absolute cos(plane angle) * cos(direction angle), for all slip pairs."""
    return np.abs((first.normals @ second.normals.T) * (first.directions @ second.directions.T))


def schmid_factors(systems: SlipSystems, loading_direction: ArrayLike) -> NDArray[np.float64]:
    """Absolute uniaxial Schmid factors for sample-frame loading and systems."""
    axis = finite_array(loading_direction, "loading_direction")
    if axis.shape != (3,) or np.linalg.norm(axis) == 0:
        raise ValueError("loading_direction must be a nonzero 3-vector")
    axis = axis / np.linalg.norm(axis)
    return np.abs((systems.normals @ axis) * (systems.directions @ axis))


def n_factor(first: SlipSystems, second: SlipSystems) -> NDArray[np.float64]:
    """Signed Livingston-Chalmers N factor for all pairs of slip systems."""
    return ((first.normals @ second.normals.T) * (first.directions @ second.directions.T)
            + (first.normals @ second.directions.T) * (first.directions @ second.normals.T))


def residual_burgers(
    first: SlipSystems, second: SlipSystems, first_magnitude: float, second_magnitude: float,
) -> NDArray[np.float64]:
    """Minimum residual magnitude for either sign of each slip direction.

    Both systems must already be in the same Cartesian frame. Magnitudes
    and the returned matrix use the same length units.
    """
    b1 = positive_scalar(first_magnitude, "first_magnitude")
    b2 = positive_scalar(second_magnitude, "second_magnitude")
    cosine = np.clip(np.abs(first.directions @ second.directions.T), 0, 1)
    return np.sqrt(np.maximum(0, b1**2 + b2**2 - 2 * b1 * b2 * cosine))
