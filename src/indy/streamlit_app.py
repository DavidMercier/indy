"""Streamlit workbench for the four supported measured-data workflows."""

from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure
from scipy.cluster.vq import ClusterError

from indy import IndentationCurve, contact, datasets, maps, popin, slip
from indy.workflow_io import (
    MAX_RECORDS,
    curve_from_table,
    load_popin_xls,
    load_stabix_pair,
    load_tridimap_xls,
    read_numeric_table,
)


_text_table = st.cache_data(scope="session", max_entries=8)(read_numeric_table)
_popin_workbook = st.cache_data(scope="session", max_entries=2)(load_popin_xls)
_grid_workbook = st.cache_data(scope="session", max_entries=2)(load_tridimap_xls)
_ebsd_pair = st.cache_data(scope="session", max_entries=2)(load_stabix_pair)
_ASSETS = Path(__file__).with_name("assets")
_PROFILE = "https://www.linkedin.com/in/david-mercier-02803824/"
_DOCS = "https://indy-toolbox.readthedocs.io/en/latest/"
_CHART_WIDTH = 760
_CHART_HEIGHT = 440


def _text_options(prefix: str, *, whitespace: bool = False) -> tuple[str | None, int]:
    delimiter_name = st.selectbox(
        "Delimiter", ["Comma", "Tab", "Whitespace"], index=2 if whitespace else 0,
        key=f"{prefix}_delimiter",
    )
    skiprows = st.number_input(
        "Header rows to skip", min_value=0, value=0 if whitespace else 1,
        key=f"{prefix}_skiprows",
    )
    assert delimiter_name is not None
    return {"Comma": ",", "Tab": "\t", "Whitespace": None}[delimiter_name], skiprows


def _column(label: str, default: int, key: str) -> int:
    return st.number_input(label, min_value=0, value=default, step=1, key=key)


def _curve_options(prefix: str, *, nims: bool = False) -> tuple[int, int, float, float]:
    depth_column = _column("Depth column (zero-based)", 0, f"{prefix}_depth_column")
    load_column = _column("Load column (zero-based)", 2 if nims else 1, f"{prefix}_load_column")
    depth_unit = st.selectbox("Depth unit", ["nm", "um", "m"], key=f"{prefix}_depth_unit")
    load_unit = st.selectbox("Load unit", ["mN", "N"], key=f"{prefix}_load_unit")
    assert depth_unit is not None and load_unit is not None
    return (
        depth_column, load_column,
        {"nm": 1e-9, "um": 1e-6, "m": 1.0}[depth_unit],
        {"mN": 1e-3, "N": 1.0}[load_unit],
    )


def _curve_plot(curve: IndentationCurve, events: list[popin.PopInEvent] | None = None) -> None:
    data = pd.DataFrame({"Depth (nm)": curve.depth * 1e9, "Load (mN)": curve.load * 1e3})
    datasets = [{"source": data}]
    series = [{
        "type": "line", "name": "Measured curve", "showSymbol": False,
        "encode": {"x": "Depth (nm)", "y": "Load (mN)"},
    }]
    if events:
        datasets.append({"source": pd.DataFrame({
            "Depth (nm)": [event.depth * 1e9 for event in events],
            "Load (mN)": [event.load * 1e3 for event in events],
        })})
        series.append({
            "type": "scatter", "name": "Threshold candidates", "datasetIndex": 1,
            "encode": {"x": "Depth (nm)", "y": "Load (mN)"},
        })
    st.echarts_chart(
        {
            "dataset": datasets, "tooltip": {"trigger": "item"}, "legend": {},
            "xAxis": {"type": "value", "name": "Depth (nm)"},
            "yAxis": {"type": "value", "name": "Load (mN)"},
            "series": series,
        },
        width=_CHART_WIDTH, height=_CHART_HEIGHT,
        alt="Measured indentation load versus depth; markers identify threshold candidates when present.",
    )


def _show_map(values: np.ndarray, title: str, units: str) -> None:
    figure = Figure(figsize=(6, 4), layout="constrained")
    maps.plot_map(values, ax=figure.subplots(), title=title, units=units)
    st.pyplot(figure, width=_CHART_WIDTH, alt=f"{title} across scan rows and columns, in {units}.")


def _workflow_columns():
    with st.container(horizontal=True, gap="large"):
        settings = st.container(width=320)
        results = st.container(width=_CHART_WIDTH)
    return settings, results


def _nims_page() -> None:
    st.caption("Load indentation curves with measured stiffness to calculate contact properties.")
    st.info("These are partial NIMS workflows, not the full MATLAB application. "
            "The area model below is an ideal tip, not an instrument calibration.")
    settings, results_column = _workflow_columns()
    with settings:
        st.subheader("Settings")
        reference = st.checkbox("Use bundled synthetic reference data", key="nims_reference")
        multilayer = st.checkbox("Fit multilayer top-film modulus", key="nims_multilayer")
        preset = "NIMS MTS text (depth/load/stiffness in columns 0/2/4)" if reference else st.selectbox(
            "Input layout", ["NIMS MTS text (depth/load/stiffness in columns 0/2/4)", "Numeric CSV"],
            key="nims_layout",
        )
        nims_layout = preset == "NIMS MTS text (depth/load/stiffness in columns 0/2/4)"
        with st.form("nims_form"):
            files = []
            delimiter, skiprows, depth_col, load_col = None, 0, 0, 2
            depth_scale, load_scale, stiffness_col, stiffness_scale = 1e-9, 1e-3, 4, 1.0
            if reference:
                st.caption("Synthetic multilayer curve: nm, mN, N/m; expected ideal-tip hardness 3 GPa.")
            else:
                files = st.file_uploader(
                    "Indentation curve files", type=["csv", "txt"], accept_multiple_files=True,
                    max_upload_size=10, key="nims_files",
                )
                delimiter, skiprows = _text_options(f"nims_{nims_layout}", whitespace=nims_layout)
                depth_col, load_col, depth_scale, load_scale = _curve_options(
                    f"nims_{nims_layout}", nims=nims_layout,
                )
                stiffness_col = _column(
                    "Stiffness column (zero-based)", 4 if nims_layout else 2, f"nims_stiffness_{nims_layout}",
                )
                stiffness_scale = st.number_input(
                    "Stiffness scale to N/m", min_value=1e-30, value=1.0, format="%.6g",
                )
            method = st.selectbox("Contact-depth model", ["Oliver-Pharr", "Loubet"])
            area_coefficient = st.number_input("Ideal area coefficient", min_value=0.01, value=24.5)
            epsilon = st.number_input("Oliver-Pharr epsilon", min_value=0.01, value=0.75)
            beta = st.number_input("Tip correction beta", min_value=0.01, value=1.0)
            if multilayer:
                st.caption("Fixed nominal layers, ordered surface to substrate. Enter plane-strain "
                           "moduli E/(1-nu squared), not Young's or combined indentation moduli.")
                thickness_text = st.text_input("Film thicknesses from surface (nm)", "500,500,500")
                lower_text = st.text_input("Known lower-film plane-strain moduli (GPa)", "120,70")
                substrate = st.number_input("Substrate plane-strain modulus (GPa)", min_value=0.01, value=180.0)
                indenter = st.number_input("Indenter Young's modulus (GPa)", min_value=0.01, value=1140.0)
                indenter_nu = st.number_input("Indenter Poisson ratio", min_value=-0.99, max_value=0.49, value=0.07)
            submitted = st.form_submit_button("Run NIMS analysis", key="nims_run", type="primary")
    with results_column:
        st.subheader("Results")
        if submitted:
            st.session_state.nims_result = None
            try:
                inputs = ([(path.name, path.read_bytes()) for path in datasets.files("nims")] if reference
                          else [(file.name, file.getvalue()) for file in files])
                if not inputs:
                    raise ValueError("Upload at least one indentation curve.")
                results = []
                for name, contents in inputs:
                    data = _text_table(contents, delimiter=delimiter, skiprows=skiprows)
                    curve = curve_from_table(
                        data, depth_column=depth_col, load_column=load_col,
                        stiffness_column=stiffness_col, depth_scale=depth_scale,
                        load_scale=load_scale, stiffness_scale=stiffness_scale,
                    )
                    stiffness = curve.stiffness
                    if stiffness is None:
                        raise ValueError("A measured stiffness column is required.")
                    valid = (curve.depth > 0) & (curve.load > 0) & (stiffness > 0)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        contact_depth = (curve.depth - epsilon * curve.load / stiffness
                                         if method == "Oliver-Pharr"
                                         else 1.2 * (curve.depth - curve.load / stiffness))
                    valid &= contact_depth > 0
                    if not valid.any():
                        raise ValueError(f"{name}: no positive valid contact points.")
                    properties = contact.calibrated_contact(
                        curve.depth[valid], curve.load[valid], stiffness[valid], [area_coefficient],
                        method="oliver_pharr" if method == "Oliver-Pharr" else "loubet",
                        epsilon=epsilon, beta=beta,
                    )
                    film_fit = None
                    if multilayer:
                        thickness = np.array([float(value) for value in thickness_text.split(",")]) * 1e-9
                        lower = (np.array([float(value) for value in lower_text.split(",")])
                                 if lower_text.strip() else np.array([]))
                        sample = contact.sample_reduced_modulus(properties.indentation_modulus, indenter * 1e9, indenter_nu)
                        film_fit = contact.fit_multilayer_top_modulus(
                            np.sqrt(properties.area / np.pi), sample, thickness, lower * 1e9, substrate * 1e9,
                        )
                    results.append((name, curve, valid, properties, film_fit))
                st.session_state.nims_result = results
            except (ValueError, RuntimeError) as exc:
                st.error(str(exc))
        if st.session_state.nims_result is None:
            st.info("Choose settings and run the analysis to see results.")
            return
        results = st.session_state.nims_result
        chosen = st.selectbox(
            "Curve to display", range(len(results)), format_func=lambda i: results[i][0],
            key="nims_selected",
        )
        name, curve, valid, properties, film_fit = results[chosen]
        st.caption(f"Last submitted analysis: {name}. Change inputs and run again to update.")
        st.metric("Valid contact points", f"{int(valid.sum())} / {len(curve.depth)}")
        _curve_plot(curve)
        table = pd.DataFrame({
            "Depth (nm)": curve.depth[valid] * 1e9,
            "Hardness (GPa)": properties.hardness / 1e9,
            "Combined indentation modulus (GPa)": properties.indentation_modulus / 1e9,
        })
        st.echarts_chart(
            {
                "dataset": {"source": table}, "tooltip": {"trigger": "axis"}, "legend": {},
                "xAxis": {"type": "value", "name": "Depth (nm)"},
                "yAxis": [{"type": "value", "name": "Hardness (GPa)"},
                          {"type": "value", "name": "Modulus (GPa)"}],
                "series": [
                    {"type": "line", "name": "Hardness", "showSymbol": False,
                     "encode": {"x": "Depth (nm)", "y": "Hardness (GPa)"}},
                    {"type": "line", "name": "Combined modulus", "showSymbol": False, "yAxisIndex": 1,
                     "encode": {"x": "Depth (nm)", "y": "Combined indentation modulus (GPa)"}},
                ],
            },
            width=_CHART_WIDTH, height=_CHART_HEIGHT,
            alt="Hardness and combined indentation modulus versus depth for valid contact points.",
        )
        st.dataframe(table, alt="Calculated contact properties at each accepted measurement.")
        if film_fit is not None:
            st.metric("Top-film plane-strain modulus (GPa)", f"{film_fit.top_reduced_modulus / 1e9:.4g}")
            st.dataframe(pd.DataFrame({
                "Contact radius (nm)": np.sqrt(properties.area / np.pi) * 1e9,
                "Fitted stack plane-strain modulus (GPa)": film_fit.predicted / 1e9,
                "Residual (GPa)": film_fit.residuals / 1e9,
            }), alt="Multilayer fitted stack moduli and residuals.")
            st.caption("Only the top-film modulus is fitted. This forward-model approximation has "
                       "no CSM correction, thickness correction, or uncertainty estimate.")


def _popin_page() -> None:
    st.caption("Load curves, detect displacement-increment candidates, and inspect event statistics.")
    st.info("Threshold candidates are exploratory, not confirmed pop-ins or MATLAB detector parity. "
            "Text files must contain only the loading segment you want analyzed.")
    settings, results_column = _workflow_columns()
    with settings:
        st.subheader("Settings")
        reference = st.checkbox("Use bundled synthetic reference data", key="popin_reference")
        source = "Numeric text curves" if reference else st.selectbox(
            "Curve format", ["PopIn MTS workbook (.xls)", "Numeric text curves"], key="popin_format",
        )
        workbook = source == "PopIn MTS workbook (.xls)"
        with st.form("popin_form"):
            files = []
            if reference:
                st.caption("Three synthetic nm/mN curves, with two imposed displacement jumps each.")
            else:
                files = st.file_uploader(
                    "PopIn curve files", type=["xls"] if workbook else ["csv", "txt"],
                    accept_multiple_files=True, max_upload_size=100 if workbook else 10,
                    key=f"popin_files_{workbook}",
                )
            delimiter, skiprows = None, 0
            depth_col, load_col, depth_scale, load_scale = 0, 1, 1e-9, 1e-3
            if not workbook and not reference:
                delimiter, skiprows = _text_options("popin_text")
                depth_col, load_col, depth_scale, load_scale = _curve_options("popin_text")
            threshold = st.number_input("Minimum depth increment (nm)", min_value=0.001, value=5.0,
                                        key="popin_threshold")
            detector = st.selectbox("Detection method", ["Grouped increments", "Increment peaks", "Curvature peaks"],
                                    key="popin_detector")
            prominence = st.number_input("Peak prominence (nm)", min_value=0.001, value=5.0, key="popin_prominence")
            crop = st.checkbox("Crop loading depth window", key="popin_crop")
            minimum = st.number_input("Minimum depth, inclusive (nm)", value=0.0, key="popin_min_depth")
            maximum = st.number_input("Maximum depth, exclusive (nm)", value=1000.0, key="popin_max_depth")
            event_number = st.number_input("Event number for statistics", min_value=1, value=1, key="popin_event")
            parameter = st.selectbox("Critical parameter", ["Load", "Depth"], key="popin_parameter")
            fit_weibull = st.checkbox("Fit Weibull to positive selected-event values", value=True)
            submitted = st.form_submit_button("Run PopIn analysis", key="popin_run", type="primary")
    with results_column:
        st.subheader("Results")
        if submitted:
            st.session_state.popin_result = None
            try:
                inputs = ([(path.name, path.read_bytes()) for path in datasets.files("popin")] if reference
                          else [(file.name, file.getvalue()) for file in files])
                if not inputs:
                    raise ValueError("Upload at least one curve file.")
                curves = []
                for name, contents in inputs:
                    if workbook:
                        curves.extend((f"{name}: {sheet}", curve)
                                      for sheet, curve in _popin_workbook(contents))
                    else:
                        data = _text_table(contents, delimiter="," if reference else delimiter, skiprows=skiprows)
                        curves.append((name, curve_from_table(
                            data, depth_column=depth_col, load_column=load_col,
                            depth_scale=depth_scale, load_scale=load_scale,
                        )))
                if crop and minimum >= maximum:
                    raise ValueError("The minimum depth must be less than the maximum depth.")
                detected = []
                for name, curve in curves:
                    if crop:
                        selected = (curve.depth >= minimum * 1e-9) & (curve.depth < maximum * 1e-9)
                        if selected.sum() < 4:
                            raise ValueError(f"{name}: fewer than four samples in the selected window.")
                        curve = IndentationCurve(curve.depth[selected], curve.load[selected])
                    events = (popin.detect_jumps(curve, threshold * 1e-9) if detector == "Grouped increments"
                              else popin.detect_peaks(
                                  curve, prominence * 1e-9,
                                  criterion="depth_increment" if detector == "Increment peaks" else "depth_curvature",
                              ))
                    detected.append((name, curve, events))
                st.session_state.popin_result = detected, fit_weibull, threshold, event_number, parameter, detector
            except ValueError as exc:
                st.error(str(exc))
        if st.session_state.popin_result is None:
            st.info("Choose settings and run the analysis to see results.")
            return
        detected, fit_weibull, threshold, event_number, parameter, detector = st.session_state.popin_result
        st.caption(f"Last submitted analysis: {detector}; event {event_number} {parameter.lower()} statistics. "
                   "Indices refer to the displayed, optionally cropped curve; peak stencils are not burst durations.")
        chosen = st.selectbox(
            "Curve to display", range(len(detected)), format_func=lambda i: detected[i][0],
            key="popin_selected",
        )
        _, curve, events = detected[chosen]
        _curve_plot(curve, events)
        st.metric("Curves with candidates", f"{sum(bool(item[2]) for item in detected)} / {len(detected)}")
        event_rows = [
            {"Curve": name, "Start index": event.start_index, "End index": event.end_index,
             "Jump (nm)": event.displacement_jump * 1e9, "Load (mN)": event.load * 1e3}
            for name, _, curve_events in detected for event in curve_events
        ]
        if event_rows:
            st.dataframe(event_rows, alt="Threshold candidate indices, jumps, and endpoint loads by curve.")
        else:
            st.info("No displacement increments met the selected threshold.")
        selected_values = np.asarray([
            items[event_number - 1].load if parameter == "Load" else items[event_number - 1].depth
            for _, _, items in detected if len(items) >= event_number
        ])
        positive = selected_values[selected_values > 0]
        value_label = "Load (mN)" if parameter == "Load" else "Depth (nm)"
        display_scale = 1e3 if parameter == "Load" else 1e9
        st.caption(f"{len(detected) - len(selected_values)} curves without requested event {event_number}; "
                   f"{len(selected_values) - len(positive)} nonpositive selected-event values excluded from statistics. "
                   "The distribution describes the detected subset, without censoring correction.")
        if positive.size:
            x, y = popin.empirical_cdf(positive)
            cdf = pd.DataFrame({value_label: x * display_scale, "Observed CDF": y})
            chart_datasets = [{"source": cdf}]
            series = [{"type": "line", "name": "Observed CDF", "step": "end",
                       "encode": {"x": value_label, "y": "Observed CDF"}}]
            if fit_weibull:
                if np.unique(positive).size < 2:
                    st.info("Weibull fitting requires at least two distinct positive selected-event values.")
                else:
                    fit = popin.fit_weibull(positive)
                    fit_x = np.linspace(0, positive.max() * 1.1, 200)
                    chart_datasets.append({"source": pd.DataFrame({
                        value_label: fit_x * display_scale, "Weibull CDF": fit.cdf(fit_x),
                    })})
                    series.append({"type": "line", "name": "Weibull MLE", "datasetIndex": 1,
                                   "showSymbol": False,
                                   "encode": {"x": value_label, "y": "Weibull CDF"}})
                    st.caption(f"Weibull shape = {fit.shape:.4g}; scale = {fit.scale * display_scale:.4g} "
                               f"{'mN' if parameter == 'Load' else 'nm'}.")
            st.echarts_chart(
                {"dataset": chart_datasets, "tooltip": {"trigger": "axis"}, "legend": {},
                 "xAxis": {"type": "value", "name": f"Event {event_number} {value_label}"},
                 "yAxis": {"type": "value", "name": "CDF", "min": 0, "max": 1},
                 "series": series},
                width=_CHART_WIDTH, height=_CHART_HEIGHT,
                alt=f"Empirical distribution of positive event {event_number} {parameter.lower()} and optional Weibull fit.",
            )


def _tridimap_page() -> None:
    st.caption("Load an indentation grid of measured hardness and modulus, not a single load-depth curve.")
    settings, results_column = _workflow_columns()
    with settings:
        st.subheader("Settings")
        reference = st.checkbox("Use bundled synthetic reference data", key="grid_reference")
        source = "Numeric H/E text" if reference else st.selectbox(
            "Grid format", ["MTS Results workbook (.xls)", "Numeric H/E text"], key="grid_format",
        )
        workbook = source == "MTS Results workbook (.xls)"
        with st.form("grid_form"):
            upload = None
            if reference:
                st.caption("Synthetic 6x6 row-major grid in GPa: 35 valid pairs, two known populations.")
            else:
                upload = st.file_uploader(
                    "Indentation grid file", type=["xls"] if workbook else ["csv", "txt"],
                    max_upload_size=100 if workbook else 10, key=f"grid_file_{workbook}",
                )
            delimiter, skiprows, hardness_col, modulus_col, scale = None, 0, 0, 1, 1.0
            if reference:
                delimiter, scale = ",", 1e9
            elif not workbook:
                delimiter, skiprows = _text_options("grid_text")
                hardness_col = _column("Hardness column (zero-based)", 0, "grid_hardness_column")
                modulus_col = _column("Modulus column (zero-based)", 1, "grid_modulus_column")
                units = st.selectbox("Hardness and modulus unit", ["GPa", "Pa"], key="grid_units")
                scale = 1e9 if units == "GPa" else 1.0
            if reference:
                rows, columns, serpentine = 6, 6, False
            else:
                rows = st.number_input("Grid rows", min_value=1, value=25, key="grid_rows")
                columns = st.number_input("Grid columns", min_value=1, value=25, key="grid_columns")
                serpentine = st.checkbox("Serpentine acquisition", value=True, key="grid_serpentine")
            include_kamm = st.checkbox("Calculate KAMM", value=True, key="grid_kamm")
            order = st.selectbox("KAMM shell order", [1, 2], key="grid_order")
            assert order is not None
            phases = st.number_input("Cluster count (0 disables clustering)", min_value=0,
                                     max_value=20, value=0, key="grid_phases")
            clustering_method = st.selectbox("Clustering method", ["K-means", "Gaussian mixture"], key="grid_method")
            feature_set = st.selectbox("Gaussian mixture features", ["he", "h", "e", "he_kamm"], key="grid_features")
            minimum_posterior = st.number_input("Minimum mixture posterior", min_value=0.0, max_value=1.0,
                                                value=0.0, step=0.05, key="grid_posterior")
            process = st.checkbox("Show processed maps (display only)", key="grid_process")
            refinement = st.number_input("Display refinement factor", min_value=1, max_value=10, value=1,
                                         key="grid_refinement")
            sigma = st.number_input("Smoothing sigma (refined pixels)", min_value=0.0, value=0.0, key="grid_sigma")
            fill_missing = st.checkbox("Allow filling missing display pixels", key="grid_fill")
            submitted = st.form_submit_button("Run TriDiMap analysis", key="grid_run", type="primary")
    with results_column:
        st.subheader("Results")
        if submitted:
            st.session_state.grid_result = None
            try:
                if upload is None and not reference:
                    raise ValueError("Upload an indentation grid.")
                if rows * columns > MAX_RECORDS:
                    raise ValueError(f"The grid is limited to {MAX_RECORDS:,} pixels.")
                if reference:
                    path = datasets.files("tridimap")[0]
                    name, contents = path.name, path.read_bytes()
                else:
                    assert upload is not None
                    name, contents = upload.name, upload.getvalue()
                if workbook:
                    data = _grid_workbook(contents)
                    hardness_col, modulus_col = 0, 1
                else:
                    data = _text_table(contents, delimiter=delimiter, skiprows=skiprows)
                if max(hardness_col, modulus_col) >= data.shape[1]:
                    raise ValueError("A selected grid column does not exist.")
                hardness = maps.rasterize_scan(data[:, hardness_col] * scale, rows, columns,
                                                serpentine=serpentine)
                modulus = maps.rasterize_scan(data[:, modulus_col] * scale, rows, columns,
                                              serpentine=serpentine)
                valid = np.isfinite(hardness) & np.isfinite(modulus) & (hardness > 0) & (modulus > 0)
                if not valid.any():
                    raise ValueError("The grid contains no positive finite hardness/modulus pairs.")
                output = [("Hardness", "GPa", np.where(valid, hardness / 1e9, np.nan)),
                          ("Modulus", "GPa", np.where(valid, modulus / 1e9, np.nan))]
                if include_kamm:
                    output.append(("KAMM", "GPa squared",
                                   maps.kamm_descriptors(hardness, modulus, order=order).kamm / 1e18))
                statistics = []
                mixture_summary = None
                if phases:
                    if clustering_method == "Gaussian mixture":
                        assert feature_set is not None
                        mixture = maps.gaussian_mixture_phases(
                            hardness, modulus, phases, seed=42, feature_set=feature_set,
                            kamm_order=order, minimum_posterior=minimum_posterior,
                        )
                        clustered = mixture
                        output.append(("Mixture posterior confidence", "Probability", mixture.confidence))
                        mixture_summary = {
                            "AIC (standardized features)": mixture.aic,
                            "BIC (standardized features)": mixture.bic,
                            "Mixture weights": mixture.weights.tolist(),
                            "Assigned fractions of valid features": mixture.fractions.tolist(),
                            "Features": feature_set,
                        }
                    else:
                        clustered = maps.cluster_phases(
                            hardness, modulus, phases, seed=42, kamm_order=order if include_kamm else None,
                        )
                    output.append(("Statistical clusters", "Cluster ID", clustered.labels))
                    if np.any(clustered.labels > 0):
                        statistics = [asdict(item) for item in
                                      maps.phase_statistics(hardness / 1e9, clustered.labels)]
                processed = []
                if process:
                    for title, values in (("Hardness", hardness), ("Modulus", modulus)):
                        processed.append((title, maps.process_map(
                            np.where(valid, values / 1e9, np.nan), refinement=refinement,
                            sigma=sigma, fill_missing=fill_missing,
                        )))
                st.session_state.grid_result = name, output, int(valid.sum()), statistics, processed, mixture_summary
            except (ValueError, ClusterError, RuntimeError, ImportError) as exc:
                st.error(str(exc))
        if st.session_state.grid_result is None:
            st.info("Choose settings and run the analysis to see results.")
            return
        name, output, count, statistics, processed, mixture_summary = st.session_state.grid_result
        st.caption(f"Last submitted analysis: {name}. Raster coordinates are grid indices, not measured positions.")
        st.metric("Valid H/E pairs", count)
        for title, units, values in output:
            _show_map(values, title, units)
        if statistics:
            st.dataframe(statistics, alt="Hardness statistics in GPa for each statistical cluster.")
            st.caption("Statistics fractions use assigned pixels only. Mixture fractions use all valid feature pixels.")
        if mixture_summary is not None:
            st.write(mixture_summary)
            st.caption("Compare AIC/BIC only on identical raw samples and features. Mixture weights are "
                       "not assigned area fractions; Gaussian components are not identified physical phases. "
                       "Label 0 includes invalid or uncertain measurements.")
        for title, processed_map in processed:
            figure = Figure(figsize=(6, 4), layout="constrained")
            axis = figure.subplots()
            image = axis.pcolormesh(processed_map.x, processed_map.y, processed_map.smoothed,
                                   shading="nearest")
            axis.invert_yaxis()
            axis.set(xlabel="Original column index", ylabel="Original row index",
                     title=f"Processed {title.lower()} (display only)", aspect="equal")
            figure.colorbar(image, ax=axis, label="GPa")
            st.pyplot(figure, width=_CHART_WIDTH,
                      alt=f"Processed {title.lower()} in GPa, retaining original grid-index coordinates.")
            st.caption("Interpolation/smoothing does not change the raw measurements used for clustering or statistics.")


def _systems(choice: str, c_over_a: float = 1.633) -> slip.SlipSystems:
    if choice == "HCP basal only":
        return slip.hexagonal_slip_systems("basal", c_over_a=c_over_a)
    if choice == "HCP prismatic":
        return slip.hexagonal_slip_systems("prismatic", c_over_a=c_over_a)
    if choice == "HCP pyramidal c+a":
        return slip.hexagonal_slip_systems("pyramidal_ca", c_over_a=c_over_a)
    return slip.cubic_slip_systems(choice.lower())


@st.cache_data(scope="session", max_entries=2)
def _boundary_analysis(
    grains: np.ndarray, boundaries: np.ndarray, assignments: dict[int, str],
    loading: tuple[float, float, float],
    lattice_ratios: dict[int, float] | None = None,
) -> tuple[np.ndarray, list[dict]]:
    ratios = {} if lattice_ratios is None else lattice_ratios
    crystal_systems = {phase: _systems(choice, ratios.get(phase, 1.633)) for phase, choice in assignments.items()
                       if choice != "Not analyzed"}
    rotated = {}
    schmid_rows = []
    for grain in grains:
        phase = int(grain[9])
        if phase not in crystal_systems:
            continue
        systems = crystal_systems[phase].rotated(slip.bunge_rotation(grain[1:4]))
        rotated[int(grain[0])] = systems
        schmid_rows.append({"Grain ID": int(grain[0]), "Phase ID": phase,
                            "Maximum Schmid factor": float(slip.schmid_factors(systems, loading).max())})
    pair_values = {}
    values = np.full(len(boundaries), np.nan)
    for i, boundary in enumerate(boundaries):
        first, second = map(int, boundary[12:14])
        if first not in rotated or second not in rotated:
            continue
        pair = tuple(sorted((first, second)))
        if pair not in pair_values:
            pair_values[pair] = float(slip.mprime(rotated[first], rotated[second]).max())
        values[i] = pair_values[pair]
    if not np.any(np.isfinite(values)):
        raise ValueError("No RB boundary joins two grains with assigned slip systems.")
    return values, schmid_rows


def _boundary_plot(boundaries: np.ndarray, values: np.ndarray | None, selected: int) -> None:
    figure = Figure(figsize=(7, 5), layout="constrained")
    axis = figure.subplots()
    segments = boundaries[:, 8:12].reshape(-1, 2, 2)
    axis.add_collection(LineCollection(segments.tolist(), colors="lightgray", linewidths=0.7))
    if values is not None:
        valid = np.isfinite(values)
        colored = LineCollection(segments[valid], array=values[valid], cmap="viridis", linewidths=1.5)
        colored.set_clim(0, 1)
        axis.add_collection(colored)
        figure.colorbar(colored, ax=axis, label="Maximum m-prime")
    axis.plot(segments[selected, :, 0], segments[selected, :, 1], color="red",
              linewidth=3, linestyle="--", label="Selected RB segment")
    axis.autoscale()
    axis.set_aspect("equal")
    axis.set(xlabel="X (um)", ylabel="Y (um)", title="Measured RB boundary traces")
    axis.legend()
    st.pyplot(figure, width=_CHART_WIDTH,
              alt="Measured grain-boundary traces; dashed line marks the selected RB segment, "
              "colored traces show maximum m-prime where slip systems are assigned.")


def _stabix_page() -> None:
    st.caption("Load matching GF2 grain averages and RB boundary traces, then assign slip systems by phase.")
    st.info("GF2 orientations use Bunge ZXZ degrees. RB Euler columns are radians and are not "
            "used in place of GF2 grain averages. A 2D boundary trace does not determine a boundary plane.")
    settings, results_column = _workflow_columns()
    with settings:
        st.subheader("Settings")
        reference = st.checkbox("Use bundled synthetic reference data", key="stabix_reference")
        with st.form("stabix_upload_form"):
            gf2 = rb = None
            if reference:
                st.caption("Synthetic paired GF2/RB: three grains, three boundary segments; no 3D boundary normals.")
            else:
                gf2 = st.file_uploader("GF2 grain file (12 columns)", type=["txt", "gf2"],
                                   max_upload_size=10, key="stabix_gf2")
                rb = st.file_uploader("RB boundary file (14 columns)", type=["txt", "rb"],
                                  max_upload_size=10, key="stabix_rb")
            load = st.form_submit_button("Load EBSD files", key="stabix_load", type="primary")
    with results_column:
        st.subheader("Results")
        if load:
            st.session_state.stabix_data = None
            st.session_state.stabix_result = None
            try:
                if reference:
                    gf2_path, rb_path = datasets.files("stabix")
                    gf2_name, rb_name = gf2_path.name, rb_path.name
                    gf2_bytes, rb_bytes = gf2_path.read_bytes(), rb_path.read_bytes()
                else:
                    if gf2 is None or rb is None:
                        raise ValueError("Upload both the GF2 grain file and the matching RB boundary file.")
                    gf2_name, rb_name = gf2.name, rb.name
                    gf2_bytes, rb_bytes = gf2.getvalue(), rb.getvalue()
                grains, boundaries = _ebsd_pair(gf2_bytes, rb_bytes)
                for key in list(st.session_state):
                    if key.startswith(("stabix_phase_", "stabix_ratio_")):
                        del st.session_state[key]
                st.session_state.stabix_data = grains, boundaries, gf2_name, rb_name
            except ValueError as exc:
                st.error(str(exc))
        if st.session_state.stabix_data is None:
            st.info("Load the paired files to configure the analysis and see results.")
            return
    grains, boundaries, gf2_name, rb_name = st.session_state.stabix_data
    results_column.caption(f"Loaded: {gf2_name} and {rb_name}; {len(grains)} grains, {len(boundaries)} RB segments.")
    with settings:
        with st.form("stabix_analysis_form"):
            assignments = {}
            ratios = {}
            for phase in np.unique(grains[:, 9]).astype(int):
                choice = st.selectbox(
                    f"Slip systems for phase {phase}",
                    ["Not analyzed", "FCC", "BCC", "HCP basal only", "HCP prismatic", "HCP pyramidal c+a"],
                    key=f"stabix_phase_{phase}",
                )
                assert choice is not None
                assignments[int(phase)] = choice
                ratios[int(phase)] = st.number_input(
                    f"HCP c/a for phase {phase}", min_value=0.01, value=1.633, key=f"stabix_ratio_{phase}",
                )
            st.caption("HCP choices contain 3 basal, 3 prismatic or 12 first-order pyramidal c+a systems. "
                       "Set the material's c/a; no family competition or CRSS is inferred.")
            load_x = st.number_input("Loading direction X", value=1.0, key="stabix_load_x")
            load_y = st.number_input("Loading direction Y", value=0.0, key="stabix_load_y")
            load_z = st.number_input("Loading direction Z", value=0.0, key="stabix_load_z")
            submitted = st.form_submit_button("Run STABiX analysis", key="stabix_run", type="primary")
    with results_column:
        if submitted:
            st.session_state.stabix_result = None
            try:
                values, schmid_rows = _boundary_analysis(
                    grains, boundaries, assignments, (load_x, load_y, load_z), ratios,
                )
                st.session_state.stabix_result = values, schmid_rows, assignments, ratios
            except ValueError as exc:
                st.error(str(exc))
    with results_column:
        selected = st.number_input(
            "RB segment index (zero-based)", min_value=0, max_value=len(boundaries) - 1,
            value=0, key="stabix_segment",
        )
        result = st.session_state.stabix_result
        _boundary_plot(boundaries, None if result is None else result[0], selected)
        if result is None:
            return
        values, schmid_rows, used_assignments, used_ratios = result
        st.caption(f"Last submitted slip systems: {used_assignments}. "
                   f"{np.count_nonzero(~np.isfinite(values))} unassigned segments remain gray.")
        first_id, second_id = map(int, boundaries[selected, 12:14])
        st.write(f"Selected segment: grain {first_id} / grain {second_id}")
        if np.isfinite(values[selected]):
            by_id = {int(row[0]): row for row in grains}
            first, second = by_id[first_id], by_id[second_id]
            first_systems = _systems(used_assignments[int(first[9])], used_ratios[int(first[9])]).rotated(slip.bunge_rotation(first[1:4]))
            second_systems = _systems(used_assignments[int(second[9])], used_ratios[int(second[9])]).rotated(slip.bunge_rotation(second[1:4]))
            compatibility = slip.mprime(first_systems, second_systems)
            st.metric("Selected boundary maximum m-prime", f"{compatibility.max():.4f}")
            if first[9] == second[9]:
                symmetry = "hexagonal" if used_assignments[int(first[9])].startswith("HCP") else "cubic"
                angle = slip.misorientation_angle(first[1:4], second[1:4], symmetry=symmetry)
                st.metric("Selected same-phase disorientation (degrees)", f"{angle:.4f}")
            _show_map(compatibility, f"Grain {first_id} / {second_id} slip-pair m-prime", "Dimensionless")
        else:
            st.info("Assign slip systems to both phases on the selected boundary to calculate its m-prime.")
        st.dataframe(schmid_rows, alt="Maximum uniaxial Schmid factor by analyzed grain and phase.")


def _workflow_pages() -> dict:
    return {
        "Topics": [
            st.Page(_nims_page, title="Multilayer sample analysis", icon=":material/layers:",
                    url_path="nims",
                    help="Load curves with stiffness and calculate contact properties."),
            st.Page(_popin_page, title="Pop-in analysis", icon=":material/show_chart:", url_path="popin",
                    help="Find displacement-jump candidates and inspect selected-event statistics."),
            st.Page(_tridimap_page, title="2D mapping", icon=":material/grid_on:",
                    url_path="tridimap", help="Plot measured H/E grids, KAMM, and clusters."),
            st.Page(_stabix_page, title="Slip transmission at grain boundaries", icon=":material/hub:", url_path="stabix",
                    help="Load matching RB/GF2 files and calculate slip-transfer geometry."),
        ],
    }


def _home_page() -> None:
    with st.container(horizontal=True, vertical_alignment="center"):
        st.image(str(_ASSETS / "indy-icon.png"), width=76, alt="indy materials-analysis icon")
        with st.container():
            st.title("indy")
            st.caption("Indentation and microstructure, in one research workbench.")
    st.header("Turn your measurements into materials insight.")
    st.write("Explore indentation curves, displacement bursts, mechanical-property maps and "
             "grain-boundary geometry. Choose a workflow, load your data, and review the "
             "analysis with clear units and explicit scientific assumptions.")
    with st.container(horizontal=True):
        st.badge("Local processing", icon=":material/computer:", color="blue")
        st.badge("4 workflows", icon=":material/apps:", color="green")
        st.badge("Reference datasets included", icon=":material/database:", color="blue")
    st.subheader("Choose your workflow", icon=":material/route:")
    summaries = {
        "nims": ("Contact mechanics and layered-film response.", "Depth, load and stiffness / TXT or CSV"),
        "popin": ("Displacement-burst candidates and selected-event statistics.", "Loading curves / MTS XLS or numeric text"),
        "tridimap": ("Hardness, modulus, heterogeneity and statistical populations.", "Indentation grids / MTS XLS or H/E text"),
        "stabix": ("Slip transfer, Schmid factors and same-phase disorientation.", "Paired grain and boundary files / GF2 + RB"),
    }
    with st.grid(2, min_column_width=300, gap="medium"):
        for pages in _workflow_pages().values():
            for page in pages:
                with st.container(border=True, height="stretch"):
                    st.subheader(page.title, icon=page.icon)
                    description, inputs = summaries[page.url_path]
                    st.write(description)
                    st.caption(inputs)
                    st.page_link(page, label="Open workflow", icon=":material/arrow_forward:")
    st.subheader("From experiments to materials design", icon=":material/science:")
    st.image(str(_ASSETS / "toolboxes-illustration.jpg"), width="stretch",
             alt="Materials-design overview linking displacement bursts, indentation properties, "
                 "slip transfer and property maps to experimental evidence.")
    st.caption("indy brings together NIMS contact mechanics, PopIn displacement-burst analysis, "
               "TriDiMap property maps and STABiX crystallographic geometry. The illustration "
               "shows the wider toolbox ecosystem; ScratchPlot and 3D maps are not indy workflows.")
    resources, contact_column = st.columns(2, gap="large")
    with resources.container(border=True, height="stretch"):
        st.subheader("Explore and learn", icon=":material/menu_book:")
        st.markdown(f"[Documentation]({_DOCS})  \n"
                    f"[Reference datasets]({_DOCS}reference_datasets.html)  \n"
                    f"[Notebook coverage]({_DOCS}notebook_coverage.html)  \n"
                    "[Source code](https://github.com/DavidMercier/indy)")
        st.caption("New to indy? Enable 'Use bundled synthetic reference data' on any workflow page.")
    with contact_column.container(border=True, height="stretch"):
        st.subheader("Contact and feedback", icon=":material/forum:")
        st.write("Developed by David Mercier. Share feedback, discuss nanomechanics and "
                 "materials characterization, or suggest a collaboration.")
        st.link_button("Connect on LinkedIn", _PROFILE, icon=":material/person:")
        st.link_button("Report an issue", "https://github.com/DavidMercier/indy/issues",
                       icon=":material/bug_report:")
    st.caption("Research building blocks, not certified measurements. Verify calibrations and "
               "coordinate conventions. Separate experiments are not automatically registered.")


def main() -> None:
    st.set_page_config(page_icon=str(_ASSETS / "indy-icon.png"),
                       layout="wide", initial_sidebar_state="auto")
    st.logo(str(_ASSETS / "indy-icon.png"), link=_DOCS,
            icon_image=str(_ASSETS / "indy-icon.png"), size="large")
    result_keys = ("nims_result", "popin_result", "grid_result", "stabix_data", "stabix_result")
    if st.session_state.get("_indy_result_version") != 1:
        if any(st.session_state.get(name) is not None for name in result_keys):
            st.info("The workbench was updated. Rerun previous analyses with the new options.")
        for name in result_keys:
            st.session_state[name] = None
        st.session_state["_indy_result_version"] = 1
    with st.sidebar:
        st.title("indy")
        st.caption("Indentation and microstructure workbench")
        st.markdown(f"[Guide]({_DOCS}) / [Contact]({_PROFILE})")
    page = st.navigation(
        {"Start here": [st.Page(_home_page, title="Welcome", icon=":material/home:",
                                default=True)], **_workflow_pages()},
        position="sidebar",
    )
    if page.title != "Welcome":
        st.title(page.title)
        st.caption("Research building blocks: verify calibrations, units, loading segments, and orientation conventions.")
    page.run()


if __name__ == "__main__":
    main()
