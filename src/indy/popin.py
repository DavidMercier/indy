"""Exploratory pop-in detection and event statistics."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from scipy.stats import weibull_min

from ._validation import finite_array, poisson_ratio, positive_scalar
from .data import IndentationCurve


@dataclass(frozen=True)
class PopInEvent:
    start_index: int
    end_index: int
    displacement_jump: float
    load: float
    depth: float


def detect_jumps(curve: IndentationCurve, minimum_increment: float) -> list[PopInEvent]:
    """Group consecutive depth increments >= threshold; report each group's endpoint.

    This simple threshold detector is exploratory, not the PopIn MATLAB peak
    detector; acquisition rate, noise and loading segment selection matter.
    """
    threshold = positive_scalar(minimum_increment, "minimum_increment")
    mask = np.diff(curve.depth) >= threshold
    edges = np.diff(np.r_[False, mask, False].astype(int))
    starts = np.flatnonzero(edges == 1)
    stops = np.flatnonzero(edges == -1)
    return [
        PopInEvent(int(start), int(stop), float(curve.depth[stop] - curve.depth[start]),
                   float(curve.load[stop]), float(curve.depth[stop]))
        for start, stop in zip(starts, stops)
    ]


def empirical_cdf(values: ArrayLike) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Sorted observations and right-continuous empirical cumulative probabilities."""
    x = finite_array(values, "values")
    if x.ndim != 1 or x.size == 0:
        raise ValueError("values must be a nonempty 1D array")
    x, counts = np.unique(x, return_counts=True)
    return x, np.cumsum(counts) / counts.sum()


def detect_peaks(
    curve: IndentationCurve, prominence: float, *, criterion: str = "depth_curvature",
) -> list[PopInEvent]:
    """Find interior positive peaks with a specified prominence.

    Criteria are first depth difference, second depth difference (both m),
    or dh/dP compliance (m/N). These are sample differences, not time
    derivatives. Compliance requires strictly increasing load. Endpoints
    cannot be confirmed peaks. Event indices span the difference stencil,
    not a fitted physical burst duration. This is not MATLAB detector parity.
    """
    prominence = positive_scalar(prominence, "prominence")
    if len(curve.depth) < 4:
        raise ValueError("peak detection requires at least four samples")
    if criterion == "depth_increment":
        signal, width = np.diff(curve.depth), 1
    elif criterion == "depth_curvature":
        signal, width = np.diff(curve.depth, n=2), 2
    elif criterion == "compliance":
        increments = np.diff(curve.load)
        if np.any(increments <= 0):
            raise ValueError("compliance detection requires strictly increasing load")
        signal, width = np.diff(curve.depth) / increments, 1
    else:
        raise ValueError("criterion must be 'depth_increment', 'depth_curvature' or 'compliance'")
    if not np.all(np.isfinite(signal)):
        raise ValueError("detection criterion is nonfinite; check units and increments")
    indices, _ = find_peaks(signal, prominence=prominence, height=0)
    return [
        PopInEvent(int(index), int(index + width),
                   float(curve.depth[index + width] - curve.depth[index]),
                   float(curve.load[index + width]), float(curve.depth[index + width]))
        for index in indices if signal[index] > 0
    ]


@dataclass(frozen=True)
class WeibullFit:
    shape: float
    scale: float

    def cdf(self, values: ArrayLike) -> NDArray[np.float64]:
        return weibull_min.cdf(finite_array(values, "values"), self.shape, scale=self.scale)

    def survival(self, values: ArrayLike) -> NDArray[np.float64]:
        return weibull_min.sf(finite_array(values, "values"), self.shape, scale=self.scale)


def fit_weibull(values: ArrayLike) -> WeibullFit:
    """Maximum-likelihood two-parameter Weibull fit with location fixed at zero."""
    x = finite_array(values, "values")
    if x.ndim != 1 or x.size < 2 or np.any(x <= 0) or np.all(x == x[0]):
        raise ValueError("fit requires at least two distinct positive observations")
    shape, _, scale = weibull_min.fit(x, floc=0)
    return WeibullFit(positive_scalar(shape, "fitted shape"), positive_scalar(scale, "fitted scale"))


def modified_weibull_cdf(values: ArrayLike, shape: float, median: float) -> NDArray[np.float64]:
    """Chechenin modified Weibull CDF: median is the 50% critical value."""
    x = finite_array(values, "values")
    shape = positive_scalar(shape, "shape")
    median = positive_scalar(median, "median")
    return -np.expm1(-np.log(2) * (np.maximum(x, 0) / median)**shape)


def fit_modified_weibull_cdf(values: ArrayLike) -> tuple[float, float]:
    """Least-squares fit to the right-continuous empirical CDF.

    Unlike the MATLAB GUI, tied observations are weighted once per distinct
    value and no GUI-specific parameter bounds are applied.
    """
    x, y = empirical_cdf(values)
    if len(x) < 3 or np.any(x <= 0):
        raise ValueError("fit requires at least three distinct positive observations")
    scale = float(np.median(x))
    result = least_squares(
        lambda p: modified_weibull_cdf(x / scale, p[0], p[1]) - y,
        [1.0, 1.0], bounds=([1e-8, 1e-8], [np.inf, np.inf]),
    )
    if not result.success:
        raise RuntimeError(f"modified Weibull fit failed: {result.message}")
    return float(result.x[0]), float(result.x[1] * scale)


@dataclass(frozen=True)
class EventEnergy:
    work: float
    elastic_change: float | None = None
    dissipation: float | None = None
    fracture_energy: float | None = None
    energy_release_rate: float | None = None
    toughness_estimate: float | None = None


def event_energy(
    curve: IndentationCurve, start: int, end: int, *, elastic_change: float | None = None,
    fracture_fraction: float | None = None, fracture_area: float | None = None,
    young_modulus: float | None = None, poisson: float | None = None, stress_state: str | None = None,
) -> EventEnergy:
    """Event work and optional conditional energy/fracture estimates, in SI units.

    Both zero-based indices are inclusive. Fracture estimates require all
    fracture inputs and a measured/modelled elastic energy change. They are
    conditional LEFM estimates, not measured fracture toughness.
    """
    if (isinstance(start, bool) or isinstance(end, bool)
            or not isinstance(start, (int, np.integer)) or not isinstance(end, (int, np.integer))
            or not 0 <= start < end < len(curve.depth)):
        raise ValueError("indices must satisfy 0 <= start < end < number of samples")
    h, p = curve.depth[start:end + 1], curve.load[start:end + 1]
    if h[-1] <= h[0] or np.any(p < 0):
        raise ValueError("event requires positive net penetration and nonnegative load")
    work = float(np.sum((p[:-1] + p[1:]) * np.diff(h) / 2))
    fracture = (fracture_fraction, fracture_area, young_modulus, poisson, stress_state)
    if any(v is not None for v in fracture) and (elastic_change is None or any(v is None for v in fracture)):
        raise ValueError("fracture estimation requires elastic_change and all fracture inputs")
    if elastic_change is None:
        return EventEnergy(work=work)
    if not np.isfinite(elastic_change):
        raise ValueError("elastic_change must be finite")
    dissipation = work - elastic_change
    if dissipation < 0:
        raise ValueError("elastic energy change exceeds applied work")
    if fracture_fraction is None:
        return EventEnergy(work, float(elastic_change), dissipation)
    if not np.isfinite(fracture_fraction) or not 0 <= fracture_fraction <= 1:
        raise ValueError("fracture_fraction must be between 0 and 1")
    if fracture_area is None or young_modulus is None or poisson is None:
        raise ValueError("fracture estimation requires all fracture inputs")
    area = positive_scalar(fracture_area, "fracture_area")
    modulus = positive_scalar(young_modulus, "young_modulus")
    nu = poisson_ratio(poisson, "poisson")
    if stress_state not in ("plane stress", "plane strain"):
        raise ValueError("stress_state must be 'plane stress' or 'plane strain'")
    energy = dissipation * fracture_fraction
    rate = energy / area
    effective_modulus = modulus if stress_state == "plane stress" else modulus / (1 - nu**2)
    return EventEnergy(work, float(elastic_change), dissipation, energy, rate,
                       float(np.sqrt(effective_modulus * rate)))
