"""Regenerate indy-owned synthetic demonstrations, never upstream measurements."""

import hashlib
import io
import json
from pathlib import Path

import numpy as np

from indy import contact


def generate() -> dict[str, bytes]:
    output = {}

    def table(name, values, header, delimiter=","):
        stream = io.StringIO()
        np.savetxt(stream, values, delimiter=delimiter, header=header, fmt="%.16g")
        output[name] = stream.getvalue().encode("ascii")

    hc = np.linspace(20, 200, 12) * 1e-9
    area = 24.5 * hc**2
    radius = np.sqrt(area / np.pi)
    sample = contact.multilayer_modulus(radius, [500e-9] * 3, [80e9, 120e9, 70e9], 180e9)
    combined = 1 / (1 / sample + (1 - 0.07**2) / 1140e9)
    load = 3e9 * area
    stiffness = 2 * combined * np.sqrt(area) / np.sqrt(np.pi)
    depth = hc + 0.75 * load / stiffness
    zero = np.zeros_like(hc)
    table("nims_curve.txt", np.column_stack([depth * 1e9, zero, load * 1e3, zero, stiffness, zero]),
          "SYNTHETIC: depth_nm depth_sd_nm load_mN load_sd_mN stiffness_N_per_m stiffness_sd", " ")
    for i, load_step in enumerate((0.05, 0.08, 0.11), 1):
        index = np.arange(12)
        depth_nm = index + (8 + 2 * i) * ((index >= 3).astype(int) + (index >= 7).astype(int))
        table(f"popin_curve_{i}.csv", np.column_stack([depth_nm, index * load_step]),
              "SYNTHETIC: depth_nm,load_mN")

    row, column = np.indices((6, 6))
    population = 1 + (column >= 3).astype(int)
    index = row * 6 + column
    hardness = np.where(population == 1, 2.0, 6.0) + 0.1 * np.sin(index)
    modulus = np.where(population == 1, 100.0, 200.0) + 2 * np.cos(index)
    hardness[2, 2] = modulus[2, 2] = np.nan
    population[2, 2] = 0
    table("tridimap_grid.csv", np.column_stack([hardness.ravel(), modulus.ravel(), population.ravel()]),
          "SYNTHETIC: H_GPa,E_GPa,population; 6x6 row-major, not serpentine")
    grains = np.array([
        [1, 0, 0, 0, 0, 0, 100, 1, 0, 1, 0, 5],
        [2, 60, 0, 0, 1, 0, 100, 1, 0, 1, 0, 5],
        [3, 25, 40, 15, 0.5, 1, 100, 1, 0, 2, 0, 5],
    ])
    table("stabix_GF2.txt", grains, "SYNTHETIC GF2: ID Euler_deg[3] XY_um[2] area CI edge phase edge diameter", " ")
    boundaries = []
    for a, b, endpoints in ((0, 1, [0.5, -0.5, 0.5, 0.5]),
                            (1, 2, [0.5, 0.5, 1.5, 1]),
                            (0, 2, [-0.5, 1, 0.5, 0.5])):
        x1, y1, x2, y2 = endpoints
        length = np.hypot(x2 - x1, y2 - y1)
        trace = np.degrees(np.arctan2(y2 - y1, x2 - x1))
        boundaries.append([*np.radians(grains[a, 1:4]), *np.radians(grains[b, 1:4]),
                           length, trace, *endpoints, grains[a, 0], grains[b, 0]])
    table("stabix_RB.txt", boundaries, "SYNTHETIC RB: Euler_rad[6] length_um trace_deg XYXY_um[4] IDs[2]", " ")
    manifest = {
        "dataset_role": "synthetic demonstration, not experimental validation",
        "license": "GPL-2.0-only (same as indy)",
        "provenance": "Generated in indy; no upstream measurements or source code redistributed.",
        "generator": "examples/generate_reference_datasets.py",
        "files": {name: {"sha256": hashlib.sha256(contents).hexdigest()}
                  for name, contents in output.items()},
        "nims": {
            "columns": ["depth_nm", "depth_sd_nm", "load_mN", "load_sd_mN", "stiffness_N_per_m", "stiffness_sd"],
            "samples": 12, "hardness_GPa": 3.0, "area_coefficient": 24.5, "epsilon": 0.75, "beta": 1.0,
            "film_thicknesses_nm_surface_first": [500, 500, 500],
            "film_reduced_moduli_GPa_surface_first": [80, 120, 70],
            "substrate_reduced_modulus_GPa": 180, "indenter_young_modulus_GPa": 1140,
            "indenter_poisson": 0.07,
            "note": "Forward-model round trip, not independent validation of multilayer theory.",
        },
        "popin": {
            "columns": ["depth_nm", "load_mN"], "curves": 3, "minimum_increment_nm": 5,
            "events_per_curve": 2, "event_endpoint_indices": [3, 7],
            "first_event_loads_mN": [0.15, 0.24, 0.33],
            "second_event_loads_mN": [0.35, 0.56, 0.77],
        },
        "tridimap": {
            "columns": ["hardness_GPa", "modulus_GPa", "synthetic_population"],
            "shape": [6, 6], "serpentine": False, "valid_pairs": 35,
            "population_counts": [17, 18], "missing_row_column": [2, 2],
            "note": "Population column is ground truth for this synthetic example only, not a feature.",
        },
        "stabix": {
            "grains": 3, "boundary_segments": 3, "gf2_euler_unit": "degree",
            "rb_euler_unit": "radian", "coordinate_unit": "um",
            "phase_choices": {"1": "HCP basal or prismatic; c/a=1.633", "2": "BCC"},
            "hexagonal_disorientation_grains_1_2_deg": 0.0,
            "note": "No 3D boundary normals, physical grain reconstruction or registration supplied.",
        },
    }
    output["manifest.json"] = (json.dumps(manifest, indent=2) + "\n").encode("ascii")
    return output


if __name__ == "__main__":
    directory = Path(__file__).resolve().parents[1] / "src" / "indy" / "reference_datasets"
    directory.mkdir(exist_ok=True)
    for name, contents in generate().items():
        (directory / name).write_bytes(contents)
    print(f"Generated synthetic reference files in {directory}")
