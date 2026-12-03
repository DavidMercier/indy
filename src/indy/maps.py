"""Raster mechanical maps, feature clustering and plotting."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.cluster.vq import kmeans2
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter


@dataclass(frozen=True)
class PhaseClustering:
    labels: NDArray[np.int64]
    centers: NDArray[np.float64]
    fractions: NDArray[np.float64]


def _map_features(
    hardness: ArrayLike, modulus: ArrayLike, feature_set: str, kamm_order: int,
) -> tuple[NDArray[np.bool_], NDArray[np.float64]]:
    h, e = np.asarray(hardness, dtype=float), np.asarray(modulus, dtype=float)
    if h.ndim != 2 or e.shape != h.shape:
        raise ValueError("hardness and modulus must be same-shaped 2D maps")
    valid = np.isfinite(h) & np.isfinite(e) & (h > 0) & (e > 0)
    if feature_set == "h":
        columns = [h]
    elif feature_set == "e":
        columns = [e]
    elif feature_set in ("he", "he_kamm"):
        columns = [h, e]
        if feature_set == "he_kamm":
            columns.append(kamm_descriptors(h, e, order=kamm_order).kamm)
    else:
        raise ValueError("feature_set must be 'h', 'e', 'he' or 'he_kamm'")
    for column in columns:
        valid &= np.isfinite(column)
    return valid, np.column_stack([column[valid] for column in columns])


def rasterize_scan(values: ArrayLike, rows: int, columns: int, *, serpentine: bool = False) -> NDArray[np.float64]:
    """Lay out acquisition-order values row-wise, reversing alternate rows if serpentine.

    The first row is always left-to-right; the result's row/column coordinates
    are array indices, not calibrated spatial coordinates.
    """
    x = np.asarray(values, dtype=float)
    if (isinstance(rows, bool) or isinstance(columns, bool)
            or not isinstance(rows, (int, np.integer)) or not isinstance(columns, (int, np.integer))
            or rows <= 0 or columns <= 0 or x.ndim != 1 or x.size != rows * columns):
        raise ValueError("rows and columns must be positive integers matching the 1D sample count")
    result = x.reshape(rows, columns).copy()
    if serpentine:
        result[1::2] = result[1::2, ::-1]
    return result


def cluster_phases(
    hardness: ArrayLike, modulus: ArrayLike, phases: int, *, seed: int = 0,
    kamm_order: int | None = None,
) -> PhaseClustering:
    """K-means on standardized H/E pairs, optionally with KAMM.

    Nonfinite or nonpositive pairs are unassigned (label 0). Fractions are
    relative to valid pixels only; labels do not imply physical phase identity.
    Centers contain H, E and, when selected, KAMM in the input units.
    """
    if isinstance(phases, bool) or not isinstance(phases, (int, np.integer)) or phases < 1:
        raise ValueError("phases must be a positive integer")
    valid, features = _map_features(
        hardness, modulus, "he" if kamm_order is None else "he_kamm",
        1 if kamm_order is None else kamm_order,
    )
    if len(features) < phases or len(np.unique(features, axis=0)) < phases:
        raise ValueError("at least one distinct valid measurement per phase is required")
    mean, scale = features.mean(axis=0), features.std(axis=0)
    scale[scale == 0] = 1
    standardized = (features - mean) / scale
    centers, labels = kmeans2(standardized, phases, minit="++", iter=100, seed=seed, missing="raise")
    physical_centers = centers * scale + mean
    order = np.argsort(physical_centers[:, 0], kind="stable")
    ordered_labels = np.empty(phases, dtype=np.int64)
    ordered_labels[order] = np.arange(1, phases + 1)
    raster = np.zeros(valid.shape, dtype=np.int64)
    raster[valid] = ordered_labels[labels]
    fractions = np.bincount(raster[valid], minlength=phases + 1)[1:] / len(features)
    return PhaseClustering(raster, physical_centers[order], fractions)


@dataclass(frozen=True)
class GaussianMixturePhases:
    labels: NDArray[np.int64]
    centers: NDArray[np.float64]
    covariances: NDArray[np.float64]
    weights: NDArray[np.float64]
    fractions: NDArray[np.float64]
    posterior: NDArray[np.float64]
    confidence: NDArray[np.float64]
    aic: float
    bic: float


def gaussian_mixture_phases(
    hardness: ArrayLike, modulus: ArrayLike, phases: int, *, feature_set: str = "he",
    kamm_order: int = 1, minimum_posterior: float = 0.0, seed: int = 0,
) -> GaussianMixturePhases:
    """Full-covariance Gaussian components on standardized map features.

    Requires the analysis extra. Features are H, E, H/E, or H/E/KAMM.
    Components and posterior columns follow increasing first-feature mean.
    Invalid pixels have NaN probabilities and label 0; uncertain valid
    pixels retain probabilities but have label 0. Fractions use all valid
    feature pixels, including uncertain ones. AIC/BIC use standardized data
    and are comparable only on identical samples and feature sets.
    """
    from sklearn.mixture import GaussianMixture

    if isinstance(phases, bool) or not isinstance(phases, (int, np.integer)) or phases < 1:
        raise ValueError("phases must be a positive integer")
    if not np.isfinite(minimum_posterior) or not 0 <= minimum_posterior <= 1:
        raise ValueError("minimum_posterior must be between 0 and 1")
    valid, features = _map_features(hardness, modulus, feature_set, kamm_order)
    if len(features) < max(3, phases) or len(np.unique(features, axis=0)) < phases:
        raise ValueError("need at least three valid samples and one distinct sample per component")
    mean, scale = features.mean(axis=0), features.std(axis=0)
    scale[scale == 0] = 1
    standardized = (features - mean) / scale
    model = GaussianMixture(
        n_components=int(phases), covariance_type="full", n_init=5, max_iter=500,
        reg_covar=1e-6, random_state=seed,
    ).fit(standardized)
    if not model.converged_:
        raise RuntimeError("Gaussian mixture did not converge; review the data or component count")
    centers = model.means_ * scale + mean
    order = np.argsort(centers[:, 0], kind="stable")
    probabilities = model.predict_proba(standardized)[:, order]
    maximum = probabilities.max(axis=1)
    labels = probabilities.argmax(axis=1) + 1
    labels[maximum < minimum_posterior] = 0
    raster = np.zeros(valid.shape, dtype=np.int64)
    raster[valid] = labels
    posterior = np.full((*valid.shape, phases), np.nan)
    posterior[valid] = probabilities
    confidence = np.full(valid.shape, np.nan)
    confidence[valid] = maximum
    fractions = np.bincount(labels, minlength=phases + 1)[1:] / len(features)
    covariance = model.covariances_[order] * scale[None, :, None] * scale[None, None, :]
    return GaussianMixturePhases(
        raster, centers[order], covariance, model.weights_[order], fractions,
        posterior, confidence, float(model.aic(standardized)), float(model.bic(standardized)),
    )


@dataclass(frozen=True)
class ProcessedMap:
    interpolated: NDArray[np.float64]
    smoothed: NDArray[np.float64]
    x: NDArray[np.float64]
    y: NDArray[np.float64]


def process_map(
    values: ArrayLike, *, refinement: int = 1, sigma: float = 0.0,
    fill_missing: bool = False,
) -> ProcessedMap:
    """Return separate normalized-interpolation and Gaussian-smoothed maps.

    X/Y coordinates are original grid indices; sigma uses refined pixels.
    Missing nearest-neighbour footprints remain missing unless fill_missing
    is explicitly enabled. Filling is not extrapolation and is not guaranteed
    without support. Input data are never modified. Processed pixels are
    correlated estimates, not additional independent measurements.
    """
    data = np.asarray(values, dtype=float)
    if data.ndim != 2 or min(data.shape) < 2:
        raise ValueError("map processing requires at least two rows and columns")
    if (isinstance(refinement, bool) or not isinstance(refinement, (int, np.integer))
            or refinement < 1):
        raise ValueError("refinement must be a positive integer")
    if not np.isfinite(sigma) or sigma < 0:
        raise ValueError("sigma must be finite and nonnegative")
    shape = tuple((length - 1) * refinement + 1 for length in data.shape)
    if shape[0] * shape[1] > 100_000:
        raise ValueError("processed maps are limited to 100,000 pixels")
    valid = np.isfinite(data)
    if not valid.any():
        raise ValueError("map processing requires finite measurements")
    axes = tuple(np.arange(length) for length in data.shape)
    y, x = (np.linspace(0, length - 1, size) for length, size in zip(data.shape, shape))
    yy, xx = np.meshgrid(y, x, indexing="ij")
    points = np.column_stack([yy.ravel(), xx.ravel()])
    support = RegularGridInterpolator(axes, valid.astype(float))(points).reshape(shape)
    numerator = RegularGridInterpolator(axes, np.where(valid, data, 0.0))(points).reshape(shape)
    interpolated = np.full(shape, np.nan)
    np.divide(numerator, support, out=interpolated, where=support > 0)
    footprint = RegularGridInterpolator(
        axes, valid.astype(float), method="nearest",
    )(points).reshape(shape) > 0.5
    if not fill_missing:
        interpolated[~footprint] = np.nan
    available = np.isfinite(interpolated)
    numerator = gaussian_filter(np.where(available, interpolated, 0.0), sigma, mode="nearest")
    support = gaussian_filter(available.astype(float), sigma, mode="nearest")
    smoothed = np.full(shape, np.nan)
    np.divide(numerator, support, out=smoothed, where=support > 0)
    if not fill_missing:
        smoothed[~footprint] = np.nan
    return ProcessedMap(interpolated, smoothed, x, y)


@dataclass(frozen=True)
class KammDescriptors:
    kamm: NDArray[np.float64]
    kaem: NDArray[np.float64]
    kapm: NDArray[np.float64]
    ratio: NDArray[np.float64]
    normalized_product: NDArray[np.float64]


def kamm_descriptors(hardness: ArrayLike, modulus: ArrayLike, *, order: int = 1) -> KammDescriptors:
    """TriDiMap Manhattan-shell KAMM descriptors for H/E rasters in Pa.

    The centre participates in the mean; order 2 excludes the first shell.
    Invalid pairs remain NaN. Ratio regularization is 1000 Pa (1e-6 GPa)
    and the global population-standard-deviation floor is 0.001 Pa.
    """
    h, e = np.asarray(hardness, dtype=float), np.asarray(modulus, dtype=float)
    if h.ndim != 2 or e.shape != h.shape or not h.size:
        raise ValueError("hardness and modulus must be same-shaped nonempty 2D maps")
    if isinstance(order, bool) or not isinstance(order, (int, np.integer)) or order not in (1, 2):
        raise ValueError("order must be 1 or 2")
    valid = np.isfinite(h) & np.isfinite(e) & (h > 0) & (e > 0)
    if not valid.any():
        raise ValueError("at least one positive finite H/E pair is required")
    with np.errstate(over="ignore", invalid="ignore"):
        product = h[valid] * e[valid]
    if not np.all(np.isfinite(product)):
        raise ValueError("E*H overflows; check map units and values")
    sigma_h, sigma_e = max(float(h[valid].std()), 0.001), max(float(e[valid].std()), 0.001)
    if not np.isfinite(sigma_h) or not np.isfinite(sigma_e):
        raise ValueError("map standard deviations overflow; check units and values")
    totals = np.zeros((5, *h.shape), dtype=float)
    counts = valid.astype(int)
    rows, cols = h.shape
    for dr in range(-order, order + 1):
        for dc in range(-order, order + 1):
            if abs(dr) + abs(dc) != order or abs(dr) >= rows or abs(dc) >= cols:
                continue
            src = (slice(max(0, -dr), min(rows, rows - dr)),
                   slice(max(0, -dc), min(cols, cols - dc)))
            dst = (slice(max(0, dr), min(rows, rows + dr)),
                   slice(max(0, dc), min(cols, cols + dc)))
            pairs = valid[src] & valid[dst]
            dh = h[src][pairs] - h[dst][pairs]
            de = e[src][pairs] - e[dst][pairs]
            product = e[src][pairs] * h[src][pairs] - e[dst][pairs] * h[dst][pairs]
            with np.errstate(divide="ignore", invalid="ignore"):
                increments = (np.abs(product), np.abs(de), np.abs(dh),
                              np.abs(de / (dh + 1000.0)), (de / sigma_e) * (dh / sigma_h))
            for index, increment in enumerate(increments):
                view = totals[index][src]
                view[pairs] += increment
            count_view = counts[src]
            count_view[pairs] += 1
    with np.errstate(divide="ignore", invalid="ignore"):
        descriptors = totals / counts
    return KammDescriptors(*descriptors)


@dataclass(frozen=True)
class PhaseStatistics:
    label: int
    count: int
    fraction: float
    mean: float
    minimum: float
    maximum: float
    standard_deviation: float


def phase_statistics(values: ArrayLike, labels: ArrayLike) -> list[PhaseStatistics]:
    """Summarize finite values by positive phase ID; exclude unassigned ID 0."""
    data = np.asarray(values, dtype=float)
    ids = np.asarray(labels)
    if (data.ndim != 2 or ids.shape != data.shape or not np.issubdtype(ids.dtype, np.integer)
            or np.any(ids < 0)):
        raise ValueError("labels must be a same-shaped 2D array of nonnegative integers")
    valid = np.isfinite(data) & (ids > 0)
    if not valid.any():
        raise ValueError("no finite assigned values")
    return [
        PhaseStatistics(int(label), int(group.size), float(group.size / valid.sum()),
                        float(group.mean()), float(group.min()), float(group.max()), float(group.std()))
        for label in np.unique(ids[valid]) for group in [data[valid & (ids == label)]]
    ]


def plot_map(values: ArrayLike, *, ax=None, title: str = "", units: str = ""):
    """Display a 2D raster without interpolation; return the axes and image."""
    import matplotlib.pyplot as plt

    data = np.asarray(values, dtype=float)
    if data.ndim != 2 or not data.size:
        raise ValueError("values must be a nonempty 2D raster")
    if ax is None:
        _, ax = plt.subplots()
    image = ax.imshow(data, interpolation="nearest", origin="upper")
    ax.set(title=title, xlabel="Column", ylabel="Row")
    ax.figure.colorbar(image, ax=ax, label=units)
    return ax, image


def plot_curve(curve, *, ax=None):
    """Plot an IndentationCurve in SI units; return the axes."""
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots()
    ax.plot(curve.depth, curve.load)
    ax.set(xlabel="Depth (m)", ylabel="Load (N)")
    return ax
