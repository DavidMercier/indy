"""Elastic and instrumented-indentation contact models, in SI units."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.optimize import least_squares

from ._validation import finite_array, poisson_ratio, positive_scalar


def reduced_modulus(
    sample_modulus: float, sample_poisson: float, indenter_modulus: float,
    indenter_poisson: float,
) -> float:
    """Combined indentation modulus E_r, in Pa, for two isotropic elastic bodies."""
    es = positive_scalar(sample_modulus, "sample_modulus")
    ei = positive_scalar(indenter_modulus, "indenter_modulus")
    ns = poisson_ratio(sample_poisson, "sample_poisson")
    ni = poisson_ratio(indenter_poisson, "indenter_poisson")
    return 1 / ((1 - ns**2) / es + (1 - ni**2) / ei)


def sample_modulus(
    indentation_modulus: ArrayLike, sample_poisson: float, indenter_modulus: float,
    indenter_poisson: float,
) -> NDArray[np.float64]:
    """Recover sample Young's modulus from combined indentation modulus, in Pa."""
    ns = poisson_ratio(sample_poisson, "sample_poisson")
    return (1 - ns**2) * sample_reduced_modulus(
        indentation_modulus, indenter_modulus, indenter_poisson,
    )


def sample_reduced_modulus(
    indentation_modulus: ArrayLike, indenter_modulus: float, indenter_poisson: float,
) -> NDArray[np.float64]:
    """Remove indenter compliance to obtain sample E/(1-nu²), in Pa."""
    er = finite_array(indentation_modulus, "indentation_modulus")
    ei = positive_scalar(indenter_modulus, "indenter_modulus")
    ni = poisson_ratio(indenter_poisson, "indenter_poisson")
    compliance = 1 / er - (1 - ni**2) / ei if np.all(er > 0) else None
    if compliance is None or np.any(compliance <= 0):
        raise ValueError("indentation modulus implies a nonpositive sample compliance")
    return 1 / compliance


def hertz_load(depth: ArrayLike, radius: float, indentation_modulus: float) -> NDArray[np.float64]:
    """Load in N for an elastic sphere on a flat half-space; depth and radius in m."""
    h = finite_array(depth, "depth")
    r = positive_scalar(radius, "radius")
    er = positive_scalar(indentation_modulus, "indentation_modulus")
    if np.any(h < 0):
        raise ValueError("depth must be nonnegative")
    return (4 / 3) * er * np.sqrt(r) * h**1.5


def fit_hertz_modulus(depth: ArrayLike, load: ArrayLike, radius: float) -> float:
    """Fit the combined modulus with fixed radius and zero load/depth offsets."""
    h, p = finite_array(depth, "depth"), finite_array(load, "load")
    r = positive_scalar(radius, "radius")
    if h.ndim != 1 or h.shape != p.shape or len(h) < 2 or np.any(h < 0) or np.any(p < 0):
        raise ValueError("depth and load must be equal-length nonnegative 1D arrays")
    maximum = float(h.max())
    if maximum <= 0:
        raise ValueError("at least one depth must be positive")
    x = (h / maximum)**1.5
    er = float(np.dot(x, p) / np.dot(x, x) / ((4 / 3) * np.sqrt(r) * maximum**1.5))
    return positive_scalar(er, "fitted modulus")


@dataclass(frozen=True)
class ContactProperties:
    contact_depth: NDArray[np.float64]
    area: NDArray[np.float64]
    hardness: NDArray[np.float64]
    indentation_modulus: NDArray[np.float64]


def oliver_pharr(
    depth: ArrayLike, load: ArrayLike, stiffness: ArrayLike, *,
    epsilon: float = 0.75, area_coefficient: float = 24.5, beta: float = 1.0,
) -> ContactProperties:
    """Ideal pyramidal tip: h_c=h-epsilon*P/S, A=C*h_c², E_r=S*sqrt(pi)/(2*beta*sqrt(A)).

    Inputs are m, N, and N/m; outputs are m, m², and Pa. This does not
    correct for frame compliance, tip rounding, pile-up or sink-in.
    """
    h = finite_array(depth, "depth")
    p = finite_array(load, "load")
    s = finite_array(stiffness, "stiffness")
    epsilon = positive_scalar(epsilon, "epsilon")
    coefficient = positive_scalar(area_coefficient, "area_coefficient")
    beta = positive_scalar(beta, "beta")
    if np.any(h <= 0) or np.any(p <= 0) or np.any(s <= 0):
        raise ValueError("depth, load and stiffness must be positive")
    h, p, s = np.broadcast_arrays(h, p, s)
    hc = h - epsilon * p / s
    if np.any(hc <= 0):
        raise ValueError("calculated contact depth must be positive")
    area = coefficient * hc**2
    return ContactProperties(hc, area, p / area, s * np.sqrt(np.pi) / (2 * beta * np.sqrt(area)))


def area_function(contact_depth: ArrayLike, coefficients: ArrayLike) -> NDArray[np.float64]:
    """Evaluate C0*h² + C1*h + C2*h^(1/2) + ... in SI units.

    Coefficients must be calibrated for depth in metres and area in square
    metres; coefficients calibrated in nm cannot be reused without conversion.
    """
    h = finite_array(contact_depth, "contact_depth")
    coeff = finite_array(coefficients, "coefficients")
    if np.any(h <= 0) or coeff.ndim != 1 or not 1 <= len(coeff) <= 9:
        raise ValueError("contact depth must be positive and 1 to 9 coefficients are required")
    powers = np.r_[2.0, 0.5 ** np.arange(len(coeff) - 1)]
    area = np.sum(coeff * np.power(h[..., None], powers), axis=-1)
    if not np.all(np.isfinite(area)) or np.any(area <= 0):
        raise ValueError("calibrated area must be finite and positive")
    return area


def calibrated_contact(
    depth: ArrayLike, load: ArrayLike, stiffness: ArrayLike, coefficients: ArrayLike, *,
    method: str = "oliver_pharr", epsilon: float = 0.75, loubet_factor: float = 1.2,
    tip_offset: float = 0.0, beta: float = 1.0,
) -> ContactProperties:
    """Calculate properties using a calibrated area function and contact-depth model."""
    h, p, s = np.broadcast_arrays(finite_array(depth, "depth"), finite_array(load, "load"),
                                   finite_array(stiffness, "stiffness"))
    if np.any(h <= 0) or np.any(p <= 0) or np.any(s <= 0):
        raise ValueError("depth, load and stiffness must be positive")
    if not np.isfinite(tip_offset) or tip_offset < 0:
        raise ValueError("tip_offset must be finite and nonnegative")
    beta = positive_scalar(beta, "beta")
    if method == "oliver_pharr":
        hc = h + tip_offset - positive_scalar(epsilon, "epsilon") * p / s
    elif method == "loubet":
        hc = positive_scalar(loubet_factor, "loubet_factor") * (h + tip_offset - p / s)
    else:
        raise ValueError("method must be 'oliver_pharr' or 'loubet'")
    area = area_function(hc, coefficients)
    return ContactProperties(hc, area, p / area, s * np.sqrt(np.pi) / (2 * beta * np.sqrt(area)))


def doerner_nix(
    contact_depth: ArrayLike, film_thickness: float, film_reduced_modulus: float,
    substrate_reduced_modulus: float, *, alpha: float,
) -> NDArray[np.float64]:
    """Doerner-Nix bilayer sample reduced modulus, in Pa.

    The film and substrate inputs are E/(1-nu²), not the combined
    sample-plus-indenter modulus. All lengths use the same units.
    """
    hc = finite_array(contact_depth, "contact_depth")
    t = positive_scalar(film_thickness, "film_thickness")
    ef = positive_scalar(film_reduced_modulus, "film_reduced_modulus")
    es = positive_scalar(substrate_reduced_modulus, "substrate_reduced_modulus")
    alpha = positive_scalar(alpha, "alpha")
    if np.any(hc <= 0):
        raise ValueError("contact_depth must be positive")
    substrate_weight = np.exp(-alpha * t / hc)
    return 1 / ((1 - substrate_weight) / ef + substrate_weight / es)


def mencik(
    contact_radius: ArrayLike, film_thickness: float, film_reduced_modulus: float,
    substrate_reduced_modulus: float, *, model: str, alpha: float = 1.0,
) -> NDArray[np.float64]:
    """Mencik bilayer approximations using contact radius / film thickness.

    Moduli are sample plane-strain moduli, not combined indenter moduli.
    The linear approximation is not bounded and can extrapolate beyond the
    substrate modulus; use it only in its appropriate measurement range.
    """
    radius = finite_array(contact_radius, "contact_radius")
    t = positive_scalar(film_thickness, "film_thickness")
    ef = positive_scalar(film_reduced_modulus, "film_reduced_modulus")
    es = positive_scalar(substrate_reduced_modulus, "substrate_reduced_modulus")
    if np.any(radius < 0):
        raise ValueError("contact_radius must be nonnegative")
    ratio = radius / t
    if model == "linear":
        return ef + (es - ef) * ratio
    if model not in ("exponential", "reciprocal_exponential"):
        raise ValueError("unknown Mencik model")
    weight = np.exp(-positive_scalar(alpha, "alpha") * ratio)
    if model == "exponential":
        return es + (ef - es) * weight
    return 1 / (1 / es + (1 / ef - 1 / es) * weight)


def doerner_nix_saha(
    contact_depth: ArrayLike, contact_radius: ArrayLike, film_thickness: float,
    film_reduced_modulus: float, substrate_reduced_modulus: float, *, alpha: float,
) -> NDArray[np.float64]:
    """Saha variant using (film thickness - contact depth) / contact radius."""
    h, radius = np.broadcast_arrays(finite_array(contact_depth, "contact_depth"),
                                     finite_array(contact_radius, "contact_radius"))
    t = positive_scalar(film_thickness, "film_thickness")
    ef = positive_scalar(film_reduced_modulus, "film_reduced_modulus")
    es = positive_scalar(substrate_reduced_modulus, "substrate_reduced_modulus")
    alpha = positive_scalar(alpha, "alpha")
    if np.any(h < 0) or np.any(h > t) or np.any(radius <= 0):
        raise ValueError("contact depth must be between zero and film thickness, and radius positive")
    substrate_weight = np.exp(-alpha * (t - h) / radius)
    return 1 / ((1 - substrate_weight) / ef + substrate_weight / es)


def bhattacharya_nix(
    contact_depth: ArrayLike, film_thickness: float, film_hardness: float,
    substrate_hardness: float, *, alpha: float, exponent: float,
) -> NDArray[np.float64]:
    """Exponential film/substrate composite hardness model; hardness in Pa."""
    h = finite_array(contact_depth, "contact_depth")
    t = positive_scalar(film_thickness, "film_thickness")
    hf = positive_scalar(film_hardness, "film_hardness")
    hs = positive_scalar(substrate_hardness, "substrate_hardness")
    alpha = positive_scalar(alpha, "alpha")
    exponent = positive_scalar(exponent, "exponent")
    if np.any(h < 0):
        raise ValueError("contact depth must be nonnegative")
    return hs + (hf - hs) * np.exp(-alpha * (h / t)**exponent)


@dataclass(frozen=True)
class BilayerFit:
    film_reduced_modulus: float
    alpha: float
    predicted: NDArray[np.float64]
    residuals: NDArray[np.float64]


def fit_doerner_nix(
    contact_depth: ArrayLike, measured_modulus: ArrayLike, film_thickness: float,
    substrate_reduced_modulus: float, *, initial_film_modulus: float, initial_alpha: float = 1.0,
) -> BilayerFit:
    """Least-squares fit of film modulus and alpha with known substrate and thickness."""
    h = finite_array(contact_depth, "contact_depth")
    y = finite_array(measured_modulus, "measured_modulus")
    t = positive_scalar(film_thickness, "film_thickness")
    es = positive_scalar(substrate_reduced_modulus, "substrate_reduced_modulus")
    ef0 = positive_scalar(initial_film_modulus, "initial_film_modulus")
    alpha0 = positive_scalar(initial_alpha, "initial_alpha")
    if (h.ndim != 1 or h.shape != y.shape or len(h) < 3 or np.any(h <= 0)
            or np.any(y <= 0) or np.unique(h).size < 2):
        raise ValueError("fit requires at least three positive pairs and two distinct depths")
    if np.all(y == es):
        raise ValueError("film modulus and alpha are indeterminate without modulus contrast")
    scale = float(np.mean(y))
    result = least_squares(
        lambda x: (doerner_nix(h, t, x[0] * scale, es, alpha=x[1]) - y) / scale,
        [ef0 / scale, alpha0], bounds=([1e-12, 1e-12], [np.inf, np.inf]),
    )
    if not result.success:
        raise RuntimeError(f"bilayer fit failed: {result.message}")
    if np.linalg.matrix_rank(result.jac) < 2:
        raise ValueError("bilayer fit parameters are not identifiable for these measurements")
    fitted_film, fitted_alpha = float(result.x[0] * scale), float(result.x[1])
    predicted = doerner_nix(h, t, fitted_film, es, alpha=fitted_alpha)
    return BilayerFit(fitted_film, fitted_alpha, predicted, predicted - y)


def multilayer_modulus(
    contact_radius: ArrayLike, film_thicknesses: ArrayLike,
    film_reduced_moduli: ArrayLike, substrate_reduced_modulus: float,
) -> NDArray[np.float64]:
    """Layered axisymmetric compliance approximation, returning sample modulus in Pa.

    Films are ordered from surface to substrate. Lengths use consistent units;
    all moduli are E/(1-nu²), without indenter compliance. Each layer advances
    the effective radius by 2*t/pi. No thickness or CSM correction is inferred.
    """
    radius = finite_array(contact_radius, "contact_radius")
    thickness = finite_array(film_thicknesses, "film_thicknesses")
    moduli = finite_array(film_reduced_moduli, "film_reduced_moduli")
    substrate = positive_scalar(substrate_reduced_modulus, "substrate_reduced_modulus")
    if (np.any(radius <= 0) or not radius.size or thickness.ndim != 1
            or not thickness.size or moduli.shape != thickness.shape
            or np.any(thickness <= 0) or np.any(moduli <= 0)):
        raise ValueError("positive radii and matching nonempty positive film thicknesses/moduli are required")
    effective_radius = radius.copy()
    compliance = np.zeros_like(radius)
    for t, modulus in zip(thickness, moduli):
        compliance += t / (effective_radius * (np.pi * effective_radius + 2 * t) * modulus)
        effective_radius = effective_radius + 2 * t / np.pi
    compliance += 1 / (2 * effective_radius * substrate)
    return 1 / (2 * radius * compliance)


@dataclass(frozen=True)
class MultilayerFit:
    top_reduced_modulus: float
    predicted: NDArray[np.float64]
    residuals: NDArray[np.float64]


def fit_multilayer_top_modulus(
    contact_radius: ArrayLike, measured_modulus: ArrayLike, film_thicknesses: ArrayLike,
    lower_film_moduli: ArrayLike, substrate_reduced_modulus: float, *,
    initial_top_modulus: float = 100e9,
) -> MultilayerFit:
    """Fit only the surface film; all thicknesses and deeper moduli are fixed."""
    radius = finite_array(contact_radius, "contact_radius")
    measured = finite_array(measured_modulus, "measured_modulus")
    thickness = finite_array(film_thicknesses, "film_thicknesses")
    lower = finite_array(lower_film_moduli, "lower_film_moduli")
    initial = positive_scalar(initial_top_modulus, "initial_top_modulus")
    if (radius.ndim != 1 or radius.shape != measured.shape or radius.size < 3
            or np.any(measured <= 0) or thickness.ndim != 1
            or lower.ndim != 1 or len(lower) + 1 != len(thickness)):
        raise ValueError("need three positive measurement pairs and one fewer lower modulus than films")
    scale = float(measured.mean())

    def predict(top: float) -> NDArray[np.float64]:
        return multilayer_modulus(radius, thickness, np.r_[top, lower], substrate_reduced_modulus)

    predict(initial)
    fit = least_squares(
        lambda x: (predict(float(x[0] * scale)) - measured) / scale,
        [initial / scale], bounds=([1e-12], [np.inf]),
    )
    if not fit.success:
        raise RuntimeError(f"multilayer fit failed: {fit.message}")
    if np.linalg.matrix_rank(fit.jac) < 1:
        raise ValueError("top-film modulus is not identifiable for these measurements")
    top = float(fit.x[0] * scale)
    prediction = predict(top)
    return MultilayerFit(top, prediction, prediction - measured)
