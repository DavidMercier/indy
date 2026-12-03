import unittest
from unittest.mock import Mock, patch

import numpy as np
from numpy.testing import assert_allclose

from indy.workflow_io import (
    curve_from_table,
    load_popin_xls,
    load_stabix_pair,
    load_tridimap_xls,
    read_numeric_table,
)


GF2 = b"# grain phi1 Phi phi2 x y IQ CI fit phase edge diameter\n" \
      b"8 0 0 0 1 1 100 1 0 1 0 5\n3 20 45 70 2 2 100 1 0 2 0 5\n"
RB = b"# right/left Euler radians, length angle endpoints, grain IDs\n" \
     b"0 0 0 0 0 0 1 0 0 0 1 1 8 3\n"


class WorkflowInputTests(unittest.TestCase):
    def test_text_curve_columns_and_si_scales(self):
        table = read_numeric_table(
            b"\xef\xbb\xbfdepth,unused,load,stiffness\n0,9,0,5000\n10,9,2,6000\n",
            skiprows=1,
        )
        curve = curve_from_table(table, depth_column=0, load_column=2, stiffness_column=3)
        assert_allclose(curve.depth, [0, 10e-9])
        assert_allclose(curve.load, [0, 2e-3])
        assert_allclose(curve.stiffness, [5000, 6000])
        with self.assertRaisesRegex(ValueError, "column"):
            curve_from_table(table, depth_column=0, load_column=5)

    def test_stabix_matches_ids_not_row_numbers(self):
        grains, boundaries = load_stabix_pair(GF2, RB)
        assert_allclose(grains[:, 0], [8, 3])
        assert_allclose(boundaries[:, 12:14], [[8, 3]])

    def test_stabix_rejects_mismatched_or_noninteger_ids(self):
        for invalid in (RB.replace(b"8 3\n", b"8 99\n"),
                        RB.replace(b"8 3\n", b"8 3.5\n")):
            with self.subTest(invalid=invalid):
                with self.assertRaisesRegex(ValueError, "grain ID"):
                    load_stabix_pair(GF2, invalid)
        with self.assertRaisesRegex(ValueError, "unique"):
            load_stabix_pair(GF2.replace(b"3 20", b"8 20"), RB)

    def test_text_rejects_empty_and_header_only_files(self):
        with self.assertRaisesRegex(ValueError, "empty"):
            read_numeric_table(b"")
        with self.assertWarns(UserWarning):
            with self.assertRaisesRegex(ValueError, "No numeric"):
                read_numeric_table(b"depth,load\n", skiprows=1)

    def test_popin_workbook_stops_at_hold_marker(self):
        rows = [
            ["", "Displacement Into Surface", "Load On Sample"],
            ["", "nm", "mN"],
            ["", 0, 0],
            ["Hold Segment Type", 10, 2],
            ["unloading", 8, 1],
        ]
        sheet = Mock(nrows=len(rows), ncols=3)
        sheet.row_values.side_effect = lambda i: rows[i]
        sheet.cell_value.side_effect = lambda i, j: rows[i][j]
        book = Mock()
        book.sheet_names.return_value = ["Curve 1"]
        book.sheet_by_name.return_value = sheet
        with patch("indy.workflow_io._open_xls", return_value=book):
            curves = load_popin_xls(b"workbook")
        self.assertEqual(len(curves), 1)
        assert_allclose(curves[0][1].depth, [0, 10e-9])
        book.release_resources.assert_called_once()

    def test_grid_workbook_converts_gpa_and_excludes_summary(self):
        rows = [
            ["Test", "Modulus At Max Load", "Hardness At Max Load"],
            ["", "GPa", "GPa"],
            [1, 100, 2],
            [2, 200, 6],
            ["Mean", 150, 4],
        ]
        sheet = Mock(nrows=len(rows))
        sheet.row_values.side_effect = lambda i: rows[i]
        sheet.cell_value.side_effect = lambda i, j: rows[i][j]
        book = Mock()
        book.sheet_names.return_value = ["Results"]
        book.sheet_by_name.return_value = sheet
        with patch("indy.workflow_io._open_xls", return_value=book):
            values = load_tridimap_xls(b"workbook")
        assert_allclose(values, [[2e9, 100e9], [6e9, 200e9]])
        book.release_resources.assert_called_once()


if __name__ == "__main__":
    unittest.main()
