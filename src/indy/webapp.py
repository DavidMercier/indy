"""Local REST API and browser interface for indentation and EBSD maps."""

import argparse
import base64
from io import BytesIO
from pathlib import Path
from typing import Literal

import numpy as np
from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import HTMLResponse
from fastapi.staticfiles import StaticFiles
from scipy.spatial.transform import Rotation

from . import contact, maps, slip


_MAX_UPLOAD_BYTES = 10 * 1024 * 1024
_MAX_MAP_PIXELS = 100_000
_INDEX_HTML = Path(__file__).with_name("web") / "index.html"

app = FastAPI(title="indy analysis", version="0.2.0")
app.mount("/assets", StaticFiles(directory=_INDEX_HTML.parent / "assets"), name="assets")


@app.get("/", response_class=HTMLResponse, include_in_schema=False)
def home() -> str:
    return _INDEX_HTML.read_text(encoding="utf-8")


@app.get("/api/health")
def health() -> dict[str, str]:
    return {"status": "ok"}


@app.get("/api/analyses")
def available_analyses() -> dict[str, list[dict[str, str]]]:
    return {
        "analyses": [
            {
                "id": "ni",
                "name": "Nanoindentation",
                "description": "Oliver-Pharr hardness and combined indentation-modulus maps.",
            },
            {
                "id": "ebsd",
                "name": "EBSD",
                "description": "Maximum cubic-slip Schmid-factor map from Bunge Euler angles.",
            },
            {
                "id": "both",
                "name": "Both",
                "description": "Run the two analyses independently; no spatial registration is applied.",
            },
        ]
    }


async def _read_csv(upload: UploadFile, skip_rows: int, columns: tuple[int, ...]) -> np.ndarray:
    if skip_rows < 0:
        raise ValueError("skip_rows must be nonnegative")
    if any(column < 0 for column in columns):
        raise ValueError("CSV column indices must be nonnegative")
    contents = await upload.read(_MAX_UPLOAD_BYTES + 1)
    if len(contents) > _MAX_UPLOAD_BYTES:
        raise ValueError("each CSV upload must be 10 MiB or smaller")
    if not contents:
        raise ValueError("uploaded CSV is empty")
    try:
        data = np.loadtxt(BytesIO(contents), delimiter=",", skiprows=skip_rows, ndmin=2)
    except ValueError as exc:
        raise ValueError("CSV must contain numeric comma-separated columns") from exc
    if data.shape[1] <= max(columns):
        raise ValueError("a selected CSV column does not exist")
    if data.shape[0] == 0:
        raise ValueError("CSV contains no data rows after skipped headers")
    return data


def _validate_grid(rows: int, columns: int) -> None:
    if rows <= 0 or columns <= 0:
        raise ValueError("rows and columns must be positive integers")
    if rows * columns > _MAX_MAP_PIXELS:
        raise ValueError(f"maps are limited to {_MAX_MAP_PIXELS} pixels")


def _raster(values: np.ndarray, rows: int, columns: int, serpentine: bool) -> np.ndarray:
    return maps.rasterize_scan(values, rows, columns, serpentine=serpentine)


def _plot_png(values: np.ndarray, title: str, units: str, *, vmin=None, vmax=None) -> str:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(6, 4), constrained_layout=True)
    try:
        axis.imshow(values, interpolation="nearest", origin="upper", vmin=vmin, vmax=vmax)
        axis.set(title=title, xlabel="Column", ylabel="Row")
        image = axis.images[0]
        figure.colorbar(image, ax=axis, label=units)
        buffer = BytesIO()
        figure.savefig(buffer, format="png", dpi=120)
        return "data:image/png;base64," + base64.b64encode(buffer.getvalue()).decode("ascii")
    finally:
        plt.close(figure)


def _map_result(name: str, units: str, values: np.ndarray, *, vmin=None, vmax=None) -> dict:
    serializable = [
        [float(value) if np.isfinite(value) else None for value in row]
        for row in values
    ]
    return {
        "name": name,
        "units": units,
        "values": serializable,
        "plot": _plot_png(values, name, units, vmin=vmin, vmax=vmax),
    }


async def _analyze_ni(
    upload: UploadFile,
    rows: int,
    columns: int,
    depth_column: int,
    load_column: int,
    stiffness_column: int,
    skip_rows: int,
    depth_scale: float,
    load_scale: float,
    stiffness_scale: float,
    epsilon: float,
    area_coefficient: float,
    serpentine: bool,
    include_kamm: bool,
    phases: int,
) -> dict:
    _validate_grid(rows, columns)
    data = await _read_csv(upload, skip_rows, (depth_column, load_column, stiffness_column))
    if len(data) != rows * columns:
        raise ValueError("Nanoindentation CSV row count must equal rows × columns")
    if any(not np.isfinite(scale) or scale <= 0
           for scale in (depth_scale, load_scale, stiffness_scale)):
        raise ValueError("input unit scales must be finite and positive")
    if not np.isfinite(epsilon) or epsilon <= 0:
        raise ValueError("epsilon must be finite and positive")
    if not np.isfinite(area_coefficient) or area_coefficient <= 0:
        raise ValueError("area_coefficient must be finite and positive")
    if phases < 0:
        raise ValueError("phases must be zero (disabled) or a positive integer")

    depth = data[:, depth_column] * depth_scale
    load = data[:, load_column] * load_scale
    stiffness = data[:, stiffness_column] * stiffness_scale
    valid = (np.isfinite(depth) & np.isfinite(load) & np.isfinite(stiffness)
             & (depth > 0) & (load > 0) & (stiffness > 0)
             & (depth - epsilon * load / stiffness > 0))
    if not valid.any():
        raise ValueError("no valid positive contact measurements in Nanoindentation CSV")

    properties = contact.oliver_pharr(
        depth[valid], load[valid], stiffness[valid],
        epsilon=epsilon, area_coefficient=area_coefficient,
    )
    hardness = np.full(len(data), np.nan)
    indentation_modulus = np.full(len(data), np.nan)
    hardness[valid] = properties.hardness
    indentation_modulus[valid] = properties.indentation_modulus
    hardness_map = _raster(hardness, rows, columns, serpentine)
    modulus_map = _raster(indentation_modulus, rows, columns, serpentine)

    output_maps = [
        _map_result("Hardness", "GPa", hardness_map / 1e9),
        _map_result("Combined indentation modulus", "GPa", modulus_map / 1e9),
    ]
    if include_kamm:
        descriptors = maps.kamm_descriptors(hardness_map, modulus_map)
        output_maps.append(_map_result("KAMM", "GPa²", descriptors.kamm / 1e18))
    fractions = None
    if phases:
        clustered = maps.cluster_phases(
            hardness_map, modulus_map, phases, kamm_order=1 if include_kamm else None,
        )
        output_maps.append(_map_result(
            "H/E phase clusters", "Cluster ID", clustered.labels.astype(float), vmin=0, vmax=phases,
        ))
        fractions = clustered.fractions.tolist()

    return {
        "dataset": "Nanoindentation",
        "valid_measurements": int(valid.sum()),
        "total_measurements": int(len(data)),
        "median_hardness_gpa": float(np.median(properties.hardness) / 1e9),
        "median_indentation_modulus_gpa": float(np.median(properties.indentation_modulus) / 1e9),
        "phase_fractions": fractions,
        "maps": output_maps,
    }


async def _analyze_ebsd(
    upload: UploadFile,
    rows: int,
    columns: int,
    phi1_column: int,
    phi_column: int,
    phi2_column: int,
    skip_rows: int,
    structure: str,
    load_x: float,
    load_y: float,
    load_z: float,
    serpentine: bool,
) -> dict:
    _validate_grid(rows, columns)
    if structure not in ("fcc", "bcc"):
        raise ValueError("EBSD Schmid analysis currently supports only 'fcc' or 'bcc'")
    data = await _read_csv(upload, skip_rows, (phi1_column, phi_column, phi2_column))
    if len(data) != rows * columns:
        raise ValueError("EBSD CSV row count must equal rows × columns")
    euler_angles = data[:, [phi1_column, phi_column, phi2_column]]
    if not np.all(np.isfinite(euler_angles)):
        raise ValueError("EBSD Euler angles must all be finite")
    loading_direction = np.asarray([load_x, load_y, load_z], dtype=float)
    if not np.all(np.isfinite(loading_direction)) or np.linalg.norm(loading_direction) == 0:
        raise ValueError("loading direction must be a finite, nonzero 3-vector")
    loading_direction /= np.linalg.norm(loading_direction)

    systems = slip.cubic_slip_systems(structure)
    rotations = Rotation.from_euler("ZXZ", euler_angles, degrees=True).as_matrix()
    max_schmid = np.empty(len(data), dtype=float)
    for start in range(0, len(data), 4096):
        stop = min(start + 4096, len(data))
        normal_sample = np.einsum(
            "nij,kj->nki", rotations[start:stop], systems.normals,
        )
        direction_sample = np.einsum(
            "nij,kj->nki", rotations[start:stop], systems.directions,
        )
        normal_projection = np.einsum("nki,i->nk", normal_sample, loading_direction)
        direction_projection = np.einsum("nki,i->nk", direction_sample, loading_direction)
        max_schmid[start:stop] = np.max(
            np.abs(normal_projection * direction_projection), axis=1,
        )
    schmid_map = _raster(max_schmid, rows, columns, serpentine)
    return {
        "dataset": "EBSD",
        "structure": structure,
        "loading_direction": loading_direction.tolist(),
        "maps": [_map_result(
            "Maximum Schmid factor", "Dimensionless", schmid_map, vmin=0, vmax=0.5,
        )],
    }


@app.post("/api/analyze")
async def analyze(
    dataset_type: Literal["ni", "ebsd", "both"] = Form(...),
    ni_file: UploadFile | None = File(default=None),
    ebsd_file: UploadFile | None = File(default=None),
    rows: int = Form(...),
    columns: int = Form(...),
    serpentine: bool = Form(default=False),
    ni_depth_column: int = Form(default=0),
    ni_load_column: int = Form(default=1),
    ni_stiffness_column: int = Form(default=2),
    ni_skip_rows: int = Form(default=1),
    depth_scale: float = Form(default=1e-9),
    load_scale: float = Form(default=1e-3),
    stiffness_scale: float = Form(default=1.0),
    epsilon: float = Form(default=0.75),
    area_coefficient: float = Form(default=24.5),
    include_kamm: bool = Form(default=False),
    phases: int = Form(default=0),
    ebsd_phi1_column: int = Form(default=0),
    ebsd_phi_column: int = Form(default=1),
    ebsd_phi2_column: int = Form(default=2),
    ebsd_skip_rows: int = Form(default=1),
    structure: str = Form(default="fcc"),
    load_x: float = Form(default=1.0),
    load_y: float = Form(default=0.0),
    load_z: float = Form(default=0.0),
) -> dict:
    """Run selected analyses over CSV measurements in acquisition order."""
    try:
        results = []
        if dataset_type in ("ni", "both"):
            if ni_file is None:
                raise ValueError("upload a Nanoindentation CSV for the selected analysis")
            results.append(await _analyze_ni(
                ni_file, rows, columns, ni_depth_column, ni_load_column,
                ni_stiffness_column, ni_skip_rows, depth_scale, load_scale,
                stiffness_scale, epsilon, area_coefficient, serpentine,
                include_kamm, phases,
            ))
        if dataset_type in ("ebsd", "both"):
            if ebsd_file is None:
                raise ValueError("upload an EBSD CSV for the selected analysis")
            results.append(await _analyze_ebsd(
                ebsd_file, rows, columns, ebsd_phi1_column, ebsd_phi_column,
                ebsd_phi2_column, ebsd_skip_rows, structure, load_x, load_y,
                load_z, serpentine,
            ))
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return {"dataset_type": dataset_type, "results": results}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", default="127.0.0.1", help="Bind address (default: localhost only)")
    parser.add_argument("--port", type=int, default=8000)
    args = parser.parse_args()
    import uvicorn

    uvicorn.run(app, host=args.host, port=args.port)


if __name__ == "__main__":
    main()
