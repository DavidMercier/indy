"""Readers for the measured-data formats used by the interactive workflows."""

import numpy as np
from numpy.typing import NDArray

from ._validation import positive_scalar
from .data import IndentationCurve


MAX_UPLOAD_BYTES = 10 * 1024 * 1024
MAX_WORKBOOK_BYTES = 100 * 1024 * 1024
MAX_RECORDS = 100_000


def _check_upload(contents: bytes, max_bytes: int = MAX_UPLOAD_BYTES) -> None:
    if not contents:
        raise ValueError("The uploaded file is empty.")
    if len(contents) > max_bytes:
        raise ValueError(f"Each uploaded file must be {max_bytes // (1024 * 1024)} MiB or smaller.")


def read_numeric_table(
    contents: bytes, *, delimiter: str | None = ",", skiprows: int = 0,
) -> NDArray[np.float64]:
    """Read comma/tab/whitespace-delimited data, allowing # comment headers."""
    _check_upload(contents)
    if skiprows < 0:
        raise ValueError("Header rows to skip must be nonnegative.")
    try:
        text = contents.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError("Text uploads must be UTF-8 encoded.") from exc
    data = np.loadtxt(text.splitlines(), delimiter=delimiter, skiprows=skiprows, ndmin=2)
    if not data.size:
        raise ValueError("No numeric measurements remain after the skipped headers.")
    if len(data) > MAX_RECORDS:
        raise ValueError(f"Uploads are limited to {MAX_RECORDS:,} data rows.")
    return data


def curve_from_table(
    data: NDArray[np.float64], *, depth_column: int, load_column: int,
    stiffness_column: int | None = None, depth_scale: float = 1e-9,
    load_scale: float = 1e-3, stiffness_scale: float = 1.0,
) -> IndentationCurve:
    """Select curve columns and apply explicit conversion factors to SI."""
    columns = [depth_column, load_column]
    if stiffness_column is not None:
        columns.append(stiffness_column)
    if data.ndim != 2 or any(column < 0 or column >= data.shape[1] for column in columns):
        raise ValueError("A selected column does not exist (column indices start at zero).")
    depth_scale = positive_scalar(depth_scale, "depth_scale")
    load_scale = positive_scalar(load_scale, "load_scale")
    stiffness_scale = positive_scalar(stiffness_scale, "stiffness_scale")
    return IndentationCurve(
        data[:, depth_column] * depth_scale,
        data[:, load_column] * load_scale,
        None if stiffness_column is None else data[:, stiffness_column] * stiffness_scale,
    )


def _open_xls(contents: bytes):
    import xlrd
    from xlrd.compdoc import CompDocError

    _check_upload(contents, MAX_WORKBOOK_BYTES)
    try:
        return xlrd.open_workbook(file_contents=contents, on_demand=True)
    except (xlrd.XLRDError, CompDocError) as exc:
        raise ValueError("The file is not a readable legacy .xls workbook.") from exc


def load_popin_xls(contents: bytes) -> list[tuple[str, IndentationCurve]]:
    """Read the PopIn MTS nm/mN workbook, stopping at each loading/hold marker."""
    book = _open_xls(contents)
    curves = []
    try:
        for name in book.sheet_names():
            sheet = book.sheet_by_name(name)
            if (sheet.nrows < 3 or sheet.ncols < 3
                    or sheet.row_values(0)[1:3] != ["Displacement Into Surface", "Load On Sample"]
                    or sheet.row_values(1)[1:3] != ["nm", "mN"]):
                raise ValueError(f"{name}: expected MTS displacement/load columns in nm/mN.")
            stops = [i for i in range(2, sheet.nrows)
                     if sheet.cell_value(i, 0) == "Hold Segment Type"]
            if len(stops) != 1:
                raise ValueError(f"{name}: expected exactly one hold marker.")
            if stops[0] - 1 > MAX_RECORDS:
                raise ValueError(f"{name}: too many curve samples.")
            values = np.asarray([[sheet.cell_value(i, 1), sheet.cell_value(i, 2)]
                                 for i in range(2, stops[0] + 1)], dtype=float)
            curves.append((name, curve_from_table(values, depth_column=0, load_column=1)))
    finally:
        book.release_resources()
    if not curves:
        raise ValueError("The workbook contains no curves.")
    return curves


def load_tridimap_xls(contents: bytes) -> NDArray[np.float64]:
    """Read MTS Results H/E pairs, returning hardness and modulus columns in Pa."""
    book = _open_xls(contents)
    try:
        if "Results" not in book.sheet_names():
            raise ValueError("The workbook must contain a Results sheet.")
        sheet = book.sheet_by_name("Results")
        if sheet.nrows < 3:
            raise ValueError("The Results sheet contains no measurements.")
        header = sheet.row_values(0)
        names = ("Hardness At Max Load", "Modulus At Max Load", "Test")
        if any(name not in header for name in names):
            raise ValueError("Expected Test, Hardness At Max Load, and Modulus At Max Load columns.")
        hc, ec, tc = [header.index(name) for name in names]
        if sheet.cell_value(1, hc) != "GPa" or sheet.cell_value(1, ec) != "GPa":
            raise ValueError("The workbook hardness and modulus must use GPa.")
        rows = [sheet.row_values(i) for i in range(2, sheet.nrows)
                if str(sheet.cell_value(i, tc)).strip() not in ("Mean", "Std. Dev.", "% COV")]
        if not rows or len(rows) > MAX_RECORDS:
            raise ValueError(f"The grid must contain between 1 and {MAX_RECORDS:,} measurements.")
        ids = np.asarray([float(row[tc]) for row in rows])
        if not np.array_equal(ids, np.arange(1, len(rows) + 1)):
            raise ValueError("Expected sequential, unique Test identifiers starting at 1.")
        return np.asarray([[row[hc], row[ec]] for row in rows], dtype=float) * 1e9
    finally:
        book.release_resources()


def load_stabix_pair(
    gf2_contents: bytes, rb_contents: bytes,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Read matching GF2 grains and RB boundary segments using grain IDs.

    GF2 Euler angles are degrees; RB endpoint columns are used for plotting.
    RB Euler angles (radians) are not substituted for GF2 grain averages.
    """
    grains = read_numeric_table(gf2_contents, delimiter=None)
    boundaries = read_numeric_table(rb_contents, delimiter=None)
    if grains.shape[1] != 12 or boundaries.shape[1] != 14:
        raise ValueError("Expected 12 columns in GF2 and 14 columns in RB.")
    if not np.all(np.isfinite(grains)) or not np.all(np.isfinite(boundaries)):
        raise ValueError("GF2 and RB values must all be finite.")
    ids = grains[:, 0]
    references = boundaries[:, 12:14]
    if (np.any(ids <= 0) or np.any(ids != np.floor(ids))
            or len(np.unique(ids)) != len(ids)):
        raise ValueError("GF2 grain IDs must be unique positive integers.")
    if np.any(references != np.floor(references)) or not np.all(np.isin(references, ids)):
        raise ValueError("Every RB grain ID must refer to an existing GF2 grain.")
    if np.any(references[:, 0] == references[:, 1]):
        raise ValueError("An RB boundary must join two different grains.")
    if np.any(grains[:, 9] < 0) or np.any(grains[:, 9] != np.floor(grains[:, 9])):
        raise ValueError("GF2 phase IDs must be nonnegative integers.")
    return grains, boundaries
