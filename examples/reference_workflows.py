"""Self-contained synthetic examples; no sibling repositories required."""

import argparse
import json

import numpy as np

from indy import contact, datasets, maps, popin, slip
from indy.workflow_io import curve_from_table, load_stabix_pair, read_numeric_table


def nims():
    data = read_numeric_table(datasets.files("nims")[0].read_bytes(), delimiter=None)
    curve = curve_from_table(data, depth_column=0, load_column=2, stiffness_column=4)
    assert curve.stiffness is not None
    properties = contact.oliver_pharr(curve.depth, curve.load, curve.stiffness)
    sample = contact.sample_reduced_modulus(properties.indentation_modulus, 1140e9, 0.07)
    fitted = contact.fit_multilayer_top_modulus(
        np.sqrt(properties.area / np.pi), sample, [500e-9] * 3, [120e9, 70e9], 180e9,
    )
    return {"samples": len(curve.depth), "median_hardness_GPa": float(np.median(properties.hardness) / 1e9),
            "top_film_plane_strain_modulus_GPa": fitted.top_reduced_modulus / 1e9}


def popin_example():
    first, second = [], []
    for path in datasets.files("popin"):
        data = read_numeric_table(path.read_bytes())
        curve = curve_from_table(data, depth_column=0, load_column=1)
        events = popin.detect_peaks(curve, 5e-9, criterion="depth_curvature")
        first.append(events[0].load)
        second.append(events[1].load)
    fitted = popin.fit_weibull(first)
    return {"curves": len(first), "first_event_loads_mN": (np.array(first) * 1e3).tolist(),
            "second_event_loads_mN": (np.array(second) * 1e3).tolist(),
            "first_event_weibull_shape": fitted.shape}


def tridimap():
    data = read_numeric_table(datasets.files("tridimap")[0].read_bytes())
    hardness = maps.rasterize_scan(data[:, 0] * 1e9, 6, 6)
    modulus = maps.rasterize_scan(data[:, 1] * 1e9, 6, 6)
    mixture = maps.gaussian_mixture_phases(hardness, modulus, 2, feature_set="h", seed=42)
    scores = [maps.gaussian_mixture_phases(hardness, modulus, k, feature_set="h", seed=42).bic
              for k in (1, 2, 3)]
    processed = maps.process_map(hardness, refinement=2, sigma=0.5)
    return {"valid_pairs": int(np.isfinite(mixture.confidence).sum()),
            "assigned_counts": np.bincount(mixture.labels.ravel(), minlength=3)[1:].tolist(),
            "BIC_for_1_2_3_components": scores, "display_shape": list(processed.smoothed.shape)}


def stabix():
    gf2, rb = datasets.files("stabix")
    grains, boundaries = load_stabix_pair(gf2.read_bytes(), rb.read_bytes())
    basal = slip.hexagonal_slip_systems("basal")
    first = basal.rotated(slip.bunge_rotation(grains[0, 1:4]))
    second = basal.rotated(slip.bunge_rotation(grains[1, 1:4]))
    return {"grains": len(grains), "boundary_segments": len(boundaries),
            "grain_1_2_maximum_basal_mprime": float(slip.mprime(first, second).max()),
            "grain_1_2_hexagonal_disorientation_deg": slip.misorientation_angle(
                grains[0, 1:4], grains[1, 1:4], symmetry="hexagonal",
            )}


if __name__ == "__main__":
    functions = {"nims": nims, "popin": popin_example, "tridimap": tridimap, "stabix": stabix}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workflow", choices=[*functions, "all"])
    args = parser.parse_args()
    chosen = functions if args.workflow == "all" else {args.workflow: functions[args.workflow]}
    print(json.dumps({name: function() for name, function in chosen.items()}, indent=2))
