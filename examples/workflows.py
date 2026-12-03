"""Reproducible examples using files from the four sibling repositories."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from indy import IndentationCurve, contact, maps, popin, slip
from indy.workflow_io import load_popin_xls, load_stabix_pair, load_tridimap_xls


DEFAULT_DATA_ROOT = Path(__file__).resolve().parents[2]


def nims(data_root: Path = DEFAULT_DATA_ROOT):
    """Illustrate ideal-tip contact properties on the bundled CSM multilayer curve."""
    path = data_root / "NIMS" / "data_indentation" / "MTS_3films_Au-Ti-SiO2-Si_CSM-1nm.txt"
    curve = IndentationCurve.from_csv(path, delimiter="\t", depth_column=0, load_column=2,
                                      stiffness_column=4, depth_scale=1e-9, load_scale=1e-3)
    if curve.stiffness is None:
        raise ValueError("the NIMS example requires a stiffness column")
    valid = ((curve.depth > 0) & (curve.load > 0) & (curve.stiffness > 0)
             & (curve.depth - 0.75 * curve.load / curve.stiffness > 0))
    if not valid.any():
        raise ValueError("no valid contact measurements in NIMS example")
    props = contact.oliver_pharr(curve.depth[valid], curve.load[valid], curve.stiffness[valid])
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
    axes[0].plot(curve.depth * 1e9, curve.load * 1e3)
    axes[0].set(xlabel="Depth (nm)", ylabel="Load (mN)", title="NIMS: Au/Ti/SiO2/Si")
    axes[1].plot(curve.depth[valid] * 1e9, props.hardness * 1e-9)
    axes[1].set(xlabel="Depth (nm)", ylabel="Hardness (GPa)", title="Ideal-tip hardness")
    axes[2].plot(curve.depth[valid] * 1e9, props.indentation_modulus * 1e-9)
    axes[2].set(xlabel="Depth (nm)", ylabel="Modulus (GPa)", title="Combined indentation modulus")
    print(f"NIMS: {len(curve.depth)} samples; {int(valid.sum())} valid contact points; "
          f"median H = {np.median(props.hardness) / 1e9:.2f} GPa, "
          f"median Er = {np.median(props.indentation_modulus) / 1e9:.2f} GPa.")
    return fig


def popin_example(data_root: Path = DEFAULT_DATA_ROOT):
    """Detect exploratory displacement jumps in the PopIn MTS workbook."""
    path = data_root / "PopIn" / "indentation_data" / "mts-XP_Indcon5um_Al2O3-40nm.xls"
    curves = load_popin_xls(path.read_bytes())
    threshold = 5e-9
    detected = [(name, curve, popin.detect_jumps(curve, threshold)) for name, curve in curves]
    with_events = [(name, curve, events) for name, curve, events in detected if events]
    if not with_events:
        raise ValueError("no events met the chosen threshold")
    observed_loads = np.array([events[0].load for _, _, events in with_events])
    first_loads = observed_loads[observed_loads > 0]
    if len(first_loads) < 2:
        raise ValueError("at least two positive first-event loads are needed")
    fit = popin.fit_weibull(first_loads)
    x, y = popin.empirical_cdf(first_loads)
    x_fit = np.linspace(0, first_loads.max() * 1.1, 200)
    name, example_curve, events = with_events[0]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    axes[0].plot(example_curve.depth * 1e9, example_curve.load * 1e3)
    axes[0].scatter([event.depth * 1e9 for event in events],
                    [event.load * 1e3 for event in events], color="red", label="Threshold events")
    axes[0].set(xlabel="Depth (nm)", ylabel="Load (mN)", title=f"PopIn: {name}")
    axes[0].legend()
    axes[1].step(x * 1e3, y, where="post", label="Observed CDF")
    axes[1].plot(x_fit * 1e3, fit.cdf(x_fit), label="Weibull MLE")
    axes[1].set(xlabel="First detected load (mN)", ylabel="CDF", title="Detected subset only")
    axes[1].legend()
    print(f"PopIn: {len(curves)} curves, {len(with_events)} with >=5 nm increment; "
          f"{len(curves) - len(with_events)} without events and "
          f"{len(observed_loads) - len(first_loads)} nonpositive first-event loads excluded from CDF; "
          f"Weibull shape = {fit.shape:.2f}, "
          f"scale = {fit.scale * 1e3:.3f} mN.")
    return fig


def stabix(data_root: Path = DEFAULT_DATA_ROOT):
    """Calculate basal-slip compatibility for a measured alpha-alpha boundary."""
    root = data_root / "stabix" / "gui_ebsd_map" / "ebsd_dataExamples"
    grains, boundaries = load_stabix_pair(
        (root / "MPIE_Ti_alloy_GF2_RDdownTDright.txt").read_bytes(),
        (root / "MPIE_Ti_alloy_RB_RDdownTDright.txt").read_bytes(),
    )
    by_id = {int(row[0]): row for row in grains}
    selected = next((row for row in boundaries
                     if int(row[12]) in by_id and int(row[13]) in by_id
                     and by_id[int(row[12])][9] == 1 and by_id[int(row[13])][9] == 1), None)
    if selected is None:
        raise ValueError("no alpha-alpha boundary found")
    id1, id2 = map(int, selected[12:14])
    angles1, angles2 = by_id[id1][1:4], by_id[id2][1:4]
    directions = [[1, 0, 0], [-0.5, np.sqrt(3) / 2, 0], [-0.5, -np.sqrt(3) / 2, 0]]
    basal = slip.SlipSystems([[0, 0, 1]] * 3, directions)
    first = basal.rotated(slip.bunge_rotation(angles1))
    second = basal.rotated(slip.bunge_rotation(angles2))
    compatibility = slip.mprime(first, second)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    from matplotlib.collections import LineCollection

    segments = boundaries[:, 8:12].reshape(-1, 2, 2)
    axes[0].add_collection(LineCollection(segments, colors="lightgray", linewidths=0.4))
    axes[0].plot(selected[[8, 10]], selected[[9, 11]], color="red", linewidth=2)
    axes[0].autoscale()
    axes[0].set_aspect("equal")
    axes[0].set(xlabel="X (µm)", ylabel="Y (µm)", title=f"STABiX: grains {id1} / {id2}")
    image = axes[1].imshow(compatibility, vmin=0, vmax=1, cmap="viridis")
    axes[1].set(xlabel=f"Grain {id2} basal system", ylabel=f"Grain {id1} basal system",
                title="Basal-to-basal m-prime")
    fig.colorbar(image, ax=axes[1], label="m-prime")
    print(f"STABiX: {len(grains)} grain records, {len(boundaries)} boundary segments; "
          f"alpha grains {id1}/{id2}; max basal m-prime = {compatibility.max():.4f}.")
    return fig


def tridimap(data_root: Path = DEFAULT_DATA_ROOT):
    """Calculate raw KAMM and H/E/KAMM clusters from the MTS summary."""
    path = data_root / "TriDiMap" / "data_indentation" / "MTS_example1_25x25_flower.xls"
    data = load_tridimap_xls(path.read_bytes())
    if len(data) != 625:
        raise ValueError("expected 625 ordered, unique test identifiers")
    h, e = data.T
    h_map = maps.rasterize_scan(h, 25, 25, serpentine=True)
    e_map = maps.rasterize_scan(e, 25, 25, serpentine=True)
    kamm = maps.kamm_descriptors(h_map, e_map).kamm
    result = maps.cluster_phases(h_map, e_map, 2, seed=42, kamm_order=1)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
    for ax, data, title, unit in zip(
        axes[:2], (h_map / 1e9, kamm / 1e18), ("Hardness", "KAMM"), ("GPa", "GPa²")
    ):
        image = ax.imshow(data, interpolation="nearest", origin="upper")
        ax.set(title=title, xlabel="Column", ylabel="Row")
        fig.colorbar(image, ax=ax, label=unit)
    image = axes[2].imshow(result.labels, interpolation="nearest", origin="upper",
                           cmap="viridis", vmin=0.5, vmax=2.5)
    axes[2].set(title="H/E/KAMM clusters", xlabel="Column", ylabel="Row")
    fig.colorbar(image, ax=axes[2], ticks=[1, 2], label="cluster ID")
    print(f"TriDiMap: {len(h)} measurements; cluster fractions {result.fractions.round(3)}; "
          f"hardness centers (GPa) {(result.centers[:, 0] / 1e9).round(2)}.")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("example", choices=("nims", "popin", "stabix", "tridimap"))
    parser.add_argument("--data-root", type=Path, default=DEFAULT_DATA_ROOT,
                        help="Folder containing NIMS, PopIn, stabix and TriDiMap")
    parser.add_argument("--output", type=Path, help="Save figure instead of opening a window")
    args = parser.parse_args()
    functions = {"nims": nims, "popin": popin_example, "stabix": stabix, "tridimap": tridimap}
    figure = functions[args.example](args.data_root)
    if args.output:
        figure.savefig(args.output, dpi=120)
    else:
        plt.show()


if __name__ == "__main__":
    main()
