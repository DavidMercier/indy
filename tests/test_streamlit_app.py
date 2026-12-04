import unittest
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

try:
    STREAMLIT_SUPPORTED = tuple(int(part) for part in version("streamlit").split(".")[:2]) >= (1, 68)
except PackageNotFoundError:
    STREAMLIT_SUPPORTED = False

if STREAMLIT_SUPPORTED:
    from streamlit.testing.v1 import AppTest


@unittest.skipUnless(STREAMLIT_SUPPORTED, "install the streamlit extra")
class StreamlitWorkflowTests(unittest.TestCase):
    def page(self, name, state_key):
        app = AppTest.from_string(
            f"from indy.streamlit_app import _{name}_page\n_{name}_page()\n",
            default_timeout=20,
        )
        app.session_state[state_key] = None
        app.run()
        self.assertFalse(app.exception)
        return app

    def test_reference_nims_multilayer_fit_and_invalid_layer_count(self):
        app = self.page("nims", "nims_result")
        app.checkbox(key="nims_reference").check().run()
        app.checkbox(key="nims_multilayer").check().run()
        app.button(key="nims_run").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertEqual(app.metric[0].value, "12 / 12")
        self.assertEqual(app.metric[1].value, "80")
        app.text_input[1].set_value("120")
        app.button(key="nims_run").click().run()
        self.assertFalse(app.exception)
        self.assertTrue(app.error)

    def test_reference_popin_second_event_and_explicit_missing_events(self):
        app = self.page("popin", "popin_result")
        app.checkbox(key="popin_reference").check().run()
        app.selectbox(key="popin_detector").select("Curvature peaks")
        app.number_input(key="popin_event").set_value(2)
        app.selectbox(key="popin_parameter").select("Depth")
        app.button(key="popin_run").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertEqual(len(app.dataframe[0].value), 6)
        self.assertTrue(any("event 2 depth statistics" in item.value for item in app.caption))
        app.checkbox(key="popin_crop").check()
        app.number_input(key="popin_max_depth").set_value(25.0)
        app.button(key="popin_run").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertTrue(any("3 curves without requested event 2" in item.value for item in app.caption))

    def test_reference_tridimap_mixture_and_separate_processed_maps(self):
        app = self.page("tridimap", "grid_result")
        app.checkbox(key="grid_reference").check().run()
        app.number_input(key="grid_phases").set_value(2)
        app.selectbox(key="grid_method").select("Gaussian mixture")
        app.selectbox(key="grid_features").select("h")
        app.checkbox(key="grid_process").check()
        app.number_input(key="grid_refinement").set_value(2)
        app.number_input(key="grid_sigma").set_value(0.5)
        app.button(key="grid_run").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        result = app.session_state["grid_result"]
        self.assertEqual(result[2], 35)
        self.assertEqual(result[4][0][1].smoothed.shape, (11, 11))
        self.assertEqual(result[5]["Features"], "h")
        self.assertEqual([item["count"] for item in result[3]], [17, 18])

    def test_reference_stabix_hcp_and_clearing_old_assignments(self):
        app = self.page("stabix", "stabix_data")
        app.session_state["stabix_result"] = None
        app.checkbox(key="stabix_reference").check().run()
        app.button(key="stabix_load").click().run()
        app.selectbox(key="stabix_phase_1").select("HCP pyramidal c+a")
        app.selectbox(key="stabix_phase_2").select("BCC")
        app.number_input(key="stabix_ratio_1").set_value(1.587)
        app.button(key="stabix_run").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertEqual(app.metric[1].value, "0.0000")
        self.assertEqual(app.session_state["stabix_result"][3][1], 1.587)
        app.button(key="stabix_load").click().run()
        self.assertFalse(app.exception)
        self.assertEqual(app.selectbox(key="stabix_phase_1").value, "Not analyzed")

    def test_nims_upload_analyzes_curve_and_excludes_invalid_contact(self):
        app = self.page("nims", "nims_result")
        app.selectbox(key="nims_layout").select("Numeric CSV").run()
        app.file_uploader(key="nims_files").upload(
            "curve.csv", b"depth,load,stiffness\n0,0,50000\n100,1,50000\n110,1,50000\n",
        )
        app.button(key="nims_run").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertEqual(app.metric[0].value, "2 / 3")
        self.assertAlmostEqual(app.dataframe[0].value["Hardness (GPa)"].iloc[0], 5.64931855, places=6)

    def test_welcome_registers_workflow_links_without_requesting_uploads(self):
        path = Path(__file__).resolve().parents[1] / "src" / "indy" / "streamlit_app.py"
        app = AppTest.from_file(str(path), default_timeout=20).run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertFalse(app.file_uploader)
        self.assertEqual(
            [link.proto.page for link in app.get("page_link")],
            ["nims", "popin", "tridimap", "stabix"],
        )
        self.assertTrue(all(link.proto.page_script_hash for link in app.get("page_link")))
        self.assertEqual(
            [header.value for header in app.subheader[:5]],
            ["Choose your workflow", "Multilayer sample analysis", "Pop-in analysis",
             "2D mapping", "Slip transmission at grain boundaries"],
        )
        self.assertFalse(any("/feed/update/" in link.url for link in app.link_button))
        self.assertFalse(any("LinkedIn post" in caption.value for caption in app.caption))

    def test_workflows_keep_settings_and_results_in_responsive_panels(self):
        workflows = [
            ("nims", "nims_result", "nims_reference", "nims_run", "echarts_chart"),
            ("popin", "popin_result", "popin_reference", "popin_run", "echarts_chart"),
            ("tridimap", "grid_result", "grid_reference", "grid_run", "image"),
            ("stabix", "stabix_data", "stabix_reference", "stabix_load", "image"),
        ]
        for page, state_key, reference_key, button_key, output_type in workflows:
            with self.subTest(page=page):
                app = self.page(page, state_key)
                if page == "stabix":
                    app.session_state["stabix_result"] = None
                app.checkbox(key=reference_key).check().run()
                app.button(key=button_key).click().run()
                self.assertFalse(app.exception)
                self.assertFalse(app.error)
                row, settings, results = app.container[:3]
                self.assertTrue(row.proto.flex_container.wrap)
                self.assertEqual(settings.subheader[0].value, "Settings")
                self.assertEqual(results.subheader[0].value, "Results")
                self.assertEqual(settings.checkbox[0].key, reference_key)
                self.assertTrue(results.get(output_type))
                self.assertLessEqual(results.proto.width_config.pixel_width, 800)

    def test_upgrading_clears_old_result_shapes_with_a_notice(self):
        path = Path(__file__).resolve().parents[1] / "src" / "indy" / "streamlit_app.py"
        app = AppTest.from_file(str(path), default_timeout=20)
        app.session_state["nims_result"] = [("old result", None, None, None)]
        app.run()
        self.assertFalse(app.exception)
        self.assertIsNone(app.session_state["nims_result"])
        self.assertTrue(any("Rerun previous analyses" in message.value for message in app.info))

    def test_popin_text_candidates_and_no_event_case(self):
        app = self.page("popin", "popin_result")
        app.selectbox(key="popin_format").select("Numeric text curves").run()
        app.file_uploader(key="popin_files_False").upload(
            "curve.csv", b"depth,load\n0,0\n1,1\n10,2\n11,3\n",
        )
        app.button(key="popin_run").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertEqual(app.metric[0].value, "1 / 1")
        self.assertEqual(app.dataframe[0].value["Jump (nm)"].iloc[0], 9)
        app.number_input(key="popin_threshold").set_value(50.0)
        app.button(key="popin_run").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertEqual(app.metric[0].value, "0 / 1")
        self.assertTrue(any("No displacement" in message.value for message in app.info))

    def test_tridimap_uses_he_grid_and_serpentine_layout(self):
        app = self.page("tridimap", "grid_result")
        app.selectbox(key="grid_format").select("Numeric H/E text").run()
        app.file_uploader(key="grid_file_False").upload(
            "grid.csv", b"H,E\n2,100\n2.1,101\n6,200\n6.1,201\n",
        )
        app.number_input(key="grid_rows").set_value(2)
        app.number_input(key="grid_columns").set_value(2)
        app.number_input(key="grid_phases").set_value(2)
        app.button(key="grid_run").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        output = app.session_state["grid_result"][1]
        self.assertEqual(output[0][2].tolist(), [[2, 2.1], [6.1, 6]])
        self.assertEqual(len(output), 4)

    def test_stabix_requires_pair_and_explicit_phase_assignment(self):
        app = self.page("stabix", "stabix_data")
        app.session_state["stabix_result"] = None
        app.button(key="stabix_load").click().run()
        self.assertTrue(app.error)
        app.file_uploader(key="stabix_gf2").upload(
            "grains.txt", b"8 0 0 0 1 1 100 1 0 1 0 5\n3 0 0 0 2 2 100 1 0 1 0 5\n",
        )
        app.file_uploader(key="stabix_rb").upload(
            "boundaries.txt", b"0 0 0 0 0 0 1 0 0 0 1 1 8 3\n",
        )
        app.button(key="stabix_load").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        app.selectbox(key="stabix_phase_1").select("FCC")
        app.button(key="stabix_run").click().run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertEqual(app.metric[0].value, "1.0000")
        self.assertAlmostEqual(
            app.dataframe[0].value["Maximum Schmid factor"].iloc[0], 1 / 6**0.5,
        )


if __name__ == "__main__":
    unittest.main()
