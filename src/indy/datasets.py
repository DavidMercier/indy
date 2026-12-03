"""Paths to small synthetic reference datasets included in every installation."""

from pathlib import Path


_WORKFLOWS = {
    "nims": ("nims_curve.txt",),
    "popin": ("popin_curve_1.csv", "popin_curve_2.csv", "popin_curve_3.csv"),
    "tridimap": ("tridimap_grid.csv",),
    "stabix": ("stabix_GF2.txt", "stabix_RB.txt"),
}


def get_path(name: str) -> Path:
    """Return a bundled reference file; reject unknown names and path traversal."""
    names = {name for group in _WORKFLOWS.values() for name in group}
    if name not in names | {"manifest.json"}:
        raise ValueError(f"Unknown reference file: {name!r}")
    path = Path(__file__).with_name("reference_datasets") / name
    if not path.is_file():
        raise FileNotFoundError(f"Bundled reference dataset is missing: {path}")
    return path


def files(workflow: str) -> tuple[Path, ...]:
    """Reference inputs for nims, popin, tridimap or stabix, in documented order."""
    if workflow not in _WORKFLOWS:
        raise ValueError("workflow must be 'nims', 'popin', 'tridimap' or 'stabix'")
    return tuple(get_path(name) for name in _WORKFLOWS[workflow])
