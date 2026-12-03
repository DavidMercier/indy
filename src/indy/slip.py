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
    return SlipSystems(np.asarray([pair[0] for pair in pairs], dtype=float),
                       np.asarray([pair[1] for pair in pairs], dtype=float))


def mprime(first: SlipSystems, second: SlipSystems) -> NDArray[np.float64]:
    """Absolute cos(plane angle) * cos(direction angle), for all slip pairs."""
    return np.abs((first.normals @ second.normals.T) * (first.directions @ second.directions.T))


def hexagonal_slip_systems(family: str, *, c_over_a: float = 1.633) -> SlipSystems:
    """HCP basal <a>, prismatic <a>, or first-order pyramidal <c+a> systems.

    Cartesian X follows a1, Z follows c, and a2=(-1/2,sqrt(3)/2,0).
    Opposite plane/direction signs are equivalent; families have 3, 3 and
    12 systems respectively. The lattice ratio must be supplied for the
    material when using pyramidal systems. No CRSS or activity is implied.
    """
    ratio = positive_scalar(c_over_a, "c_over_a")
    seeds = {
        "basal": ([0, 0, 1], [3, 0, 0]),
        "prismatic": ([1, 1 / np.sqrt(3), 0], [1.5, -1.5 * np.sqrt(3), 0]),
        "pyramidal_ca": ([1, 1 / np.sqrt(3), 1 / ratio],
                         [-1.5, -1.5 * np.sqrt(3), 3 * ratio]),
    }
    if family not in seeds:
        raise ValueError("family must be 'basal', 'prismatic' or 'pyramidal_ca'")
    normal, direction = seeds[family]

    def canonical(vector: NDArray[np.float64]) -> tuple[float, ...]:
        vector = np.round(vector / np.linalg.norm(vector), 12)
        if vector[np.flatnonzero(vector)[0]] < 0:
            vector = -vector
        return tuple(vector.tolist())

    pairs = sorted({(canonical(r @ normal), canonical(r @ direction))
                    for r in Rotation.create_group("D6").as_matrix()})
    return SlipSystems(np.asarray([pair[0] for pair in pairs], dtype=float),
                       np.asarray([pair[1] for pair in pairs], dtype=float))


def misorientation_angle(
    first_angles: ArrayLike, second_angles: ArrayLike, *, symmetry: str = "none",
) -> float:
    """Minimum same-phase rotation angle in degrees, from Bunge degree angles.

    Symmetry is 'none', 'cubic' (proper O), or 'hexagonal' (proper D6).
    This does not reconstruct grains or define a cross-phase disorientation.
    """
    groups = {"none": "C1", "cubic": "O", "hexagonal": "D6"}
    if symmetry not in groups:
        raise ValueError("symmetry must be 'none', 'cubic' or 'hexagonal'")
    first = Rotation.from_matrix(bunge_rotation(first_angles))
    second = Rotation.from_matrix(bunge_rotation(second_angles))
    group = Rotation.create_group(groups[symmetry])
    reduced = (first.inv() * second).reduce(left=group, right=group)
    return float(np.degrees(reduced.magnitude()))


def boundary_trace_factor(
    first: SlipSystems, second: SlipSystems, boundary_normal: ArrayLike,
) -> NDArray[np.float64]:
    """Absolute slip-plane intersection alignment times direction alignment.

    This LRB/chi-style geometric factor requires an explicit 3D boundary
    normal in the same frame. A plane parallel to the boundary has no unique
    intersection line and is rejected rather than assigned a false zero.
    """
    boundary = finite_array(boundary_normal, "boundary_normal")
    if boundary.shape != (3,) or np.linalg.norm(boundary) == 0:
        raise ValueError("boundary_normal must be a nonzero 3-vector")
    boundary = boundary / np.linalg.norm(boundary)
    traces = []
    for systems in (first, second):
        trace = np.cross(systems.normals, boundary)
        lengths = np.linalg.norm(trace, axis=1)
        if np.any(lengths < 1e-12):
            raise ValueError("a slip plane is parallel to the boundary; its intersection is undefined")
        traces.append(trace / lengths[:, None])
    return np.abs((traces[0] @ traces[1].T) * (first.directions @ second.directions.T))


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
