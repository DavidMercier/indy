import base64
import importlib.util
import unittest
from html.parser import HTMLParser

import numpy as np


if importlib.util.find_spec("fastapi") is None or importlib.util.find_spec("httpx") is None:
    TestClient = None
else:
    from fastapi.testclient import TestClient

    from indy.webapp import app


@unittest.skipIf(TestClient is None, "install the optional web dependencies and httpx")
class WebAppTests(unittest.TestCase):
    def setUp(self):
        self.client = TestClient(app)

    def test_health_and_analysis_choices(self):
        self.assertEqual(self.client.get("/api/health").json(), {"status": "ok"})
        choices = self.client.get("/api/analyses").json()["analyses"]
        self.assertEqual([choice["id"] for choice in choices], ["ni", "ebsd", "both"])
        self.assertEqual(self.client.get("/").status_code, 200)

    def test_welcome_images_and_favicon_are_locally_served(self):
        paths = set()

        class AssetParser(HTMLParser):
            def handle_starttag(self, tag, attrs):
                if tag in ("img", "link"):
                    for name, value in attrs:
                        if name in ("src", "href") and value and value.startswith("/assets/"):
                            paths.add(value)

        response = self.client.get("/")
        self.assertEqual(response.status_code, 200)
        AssetParser().feed(response.text)
        self.assertTrue(paths, "the browser welcome page must include local visual assets")
        for path in paths:
            with self.subTest(path=path):
                asset = self.client.get(path)
                self.assertEqual(asset.status_code, 200)
                self.assertTrue(asset.headers["content-type"].startswith("image/"))
                self.assertGreater(len(asset.content), 0)
        self.assertEqual(self.client.get("/assets/%2e%2e/%2e%2e/webapp.py").status_code, 404)

    def test_nanoindentation_map(self):
        csv = b"depth,load,stiffness\n100,1,50000\n110,1,50000\n120,1,50000\n130,1,50000\n"
        response = self.client.post(
            "/api/analyze",
            data={
                "dataset_type": "ni", "rows": "2", "columns": "2",
                "include_kamm": "true",
            },
            files={"ni_file": ("ni.csv", csv, "text/csv")},
        )
        self.assertEqual(response.status_code, 200, response.text)
        result = response.json()["results"][0]
        self.assertEqual(result["valid_measurements"], 4)
        self.assertEqual(len(result["maps"]), 3)
        self.assertEqual(len(result["maps"][0]["values"]), 2)
        self.assertEqual(len(result["maps"][0]["values"][0]), 2)
        image = result["maps"][0]["plot"].split(",", 1)[1]
        self.assertTrue(base64.b64decode(image).startswith(b"\x89PNG\r\n\x1a\n"))

    def test_ebsd_schmid_map(self):
        ebsd_csv = b"phi1,Phi,phi2\n0,0,0\n0,0,0\n0,0,0\n0,0,0\n"
        response = self.client.post(
            "/api/analyze",
            data={
                "dataset_type": "ebsd", "rows": "2", "columns": "2",
                "structure": "fcc", "load_x": "1", "load_y": "0", "load_z": "0",
            },
            files={"ebsd_file": ("ebsd.csv", ebsd_csv, "text/csv")},
        )
        self.assertEqual(response.status_code, 200, response.text)
        result = response.json()["results"][0]
        self.assertAlmostEqual(result["maps"][0]["values"][0][0], 1 / np.sqrt(6))

    def test_runs_both_data_types_independently(self):
        ni_csv = b"depth,load,stiffness\n100,1,50000\n110,1,50000\n120,1,50000\n130,1,50000\n"
        ebsd_csv = b"phi1,Phi,phi2\n0,0,0\n0,0,0\n0,0,0\n0,0,0\n"
        response = self.client.post(
            "/api/analyze",
            data={"dataset_type": "both", "rows": "2", "columns": "2"},
            files={
                "ni_file": ("ni.csv", ni_csv, "text/csv"),
                "ebsd_file": ("ebsd.csv", ebsd_csv, "text/csv"),
            },
        )
        self.assertEqual(response.status_code, 200, response.text)
        self.assertEqual(
            [result["dataset"] for result in response.json()["results"]],
            ["Nanoindentation", "EBSD"],
        )

if __name__ == "__main__":
    unittest.main()
