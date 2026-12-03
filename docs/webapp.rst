Interactive web apps
====================

Streamlit workbench
-------------------

The Streamlit app opens on **Welcome**, with a short introduction, four
workflow summaries, reference-data guidance, documentation and contact links.
Choose an **Open workflow** link or use the left-hand navigation menu.
The bundled light/dark theme works from an installed package as well as a
checkout; appearance can be changed in Streamlit settings.

The welcome illustration links to
`David Mercier's LinkedIn post <https://www.linkedin.com/feed/update/urn:li:activity:7531369252814036992/>`_.
It describes the wider scientific toolbox ecosystem; it is not a claim of
complete feature parity or an automatically integrated pipeline. ScratchPlot
is not an indy workflow.

Install it in your active Python environment and launch it from the project
directory::

    python -m pip install -e ".[streamlit]"
    indy-ui

Open ``http://127.0.0.1:8501``. In PowerShell, use a second terminal to open your
browser::

    Start-Process "http://127.0.0.1:8501"

The launcher binds to localhost. If port 8501 is occupied, choose another::

    indy-ui --server.port=8502

Then open ``http://127.0.0.1:8502`` instead. If the launcher is not on your
PATH, activate the environment where you installed the extra, or run the
script directly from the checkout::

    python -m streamlit run src\indy\streamlit_app.py --server.address=127.0.0.1

Keep the server terminal open; Ctrl+C stops it. The Streamlit app does not
require the REST server to be running.

Workflows in the left menu
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every analysis page offers **Use bundled synthetic reference data**. This loads small,
documented examples without an upload or sibling repository. See
:doc:`reference_datasets` for units and known results. These are demonstrations,
not measured validation data. The :doc:`notebook_coverage` review explains
which upstream workflows are supported and which are not.

* **NIMS curves:** upload one or more numeric CSV or text curves containing
  depth, load, and measured stiffness. The NIMS MTS text preset uses
  whitespace-separated columns 0, 2, and 4, with no skipped header rows,
  depth in nm, load in mN, and stiffness in N/m. The CSV preset defaults to
  columns 0, 1, and 2, skipping one header row. Delimiter, columns, and units
  are configurable. Choose ideal-tip Oliver-Pharr or Loubet contact depth;
  inspect the load-depth curve and hardness/combined-modulus-versus-depth
  results. Nonpositive contact points are excluded and their count reported.
  Optionally enable **Fit multilayer top-film modulus**. Supply nominal film
  thicknesses from surface to substrate, fixed lower-film/substrate
  plane-strain moduli, and indenter properties. The fit removes indenter
  compliance and estimates only the top-film plane-strain modulus; it does not
  apply CSM or depth-dependent thickness corrections or estimate uncertainty.
* **PopIn curves:** upload one or more legacy MTS ``.xls`` workbooks (sheets
  with displacement/load in nm/mN and a ``Hold Segment Type`` marker), or
  numeric text curves with configurable columns and units. Text curves must
  already be limited to the intended loading segment. Select the displacement
  increment threshold or a peak detector on first/second depth differences
  with an explicit prominence in nm. Optionally crop a depth interval
  (inclusive minimum, exclusive maximum), select an event number, and choose
  load or depth for Weibull/CDF statistics. Candidate indices refer to the
  displayed cropped curve; peak stencils are not physical burst durations.
  Missing requested events and nonpositive critical values are counted
  explicitly, without censoring correction.
* **TriDiMap grid:** upload a legacy MTS ``.xls`` Results sheet with Test,
  Hardness At Max Load, and Modulus At Max Load columns in GPa, or numeric
  H/E text data. Set rows, columns, and serpentine acquisition order. Plot
  hardness and modulus maps, optional KAMM, and optional statistical clusters.
  Choose K-means or full-covariance Gaussian mixtures. Mixtures accept H, E,
  H/E or H/E/KAMM, with posterior-confidence rejection and AIC/BIC. Weights
  are not assigned area fractions; labels are not identified phases.
  Optional refinement/smoothing is **display-only**, preserves missing
  footprints unless filling is explicitly enabled, and leaves raw measurements
  unchanged for fits and statistics. Processed coordinates remain original
  grid indices; sigma uses refined pixels. Output is capped at 100,000 pixels.
* **STABiX EBSD:** upload **both** a 12-column GF2 grain file and the matching
  14-column RB boundary file, then click Load EBSD files. Comment headers
  beginning with ``#`` are supported. Grain IDs must be unique positive
  integers, and every RB grain reference must exist in GF2. Assign FCC, BCC,
  or HCP basal, prismatic or first-order pyramidal c+a systems to each phase
  you want analyzed. Set the material's c/a for each HCP phase, enter a
  sample-frame loading direction, and run the analysis. The app plots the
  measured boundary traces colored by maximum m-prime, individual grain
  Schmid factors, and the slip-pair m-prime matrix of a selected RB segment.
  Unassigned phases remain gray. GF2 Bunge Euler angles are in degrees;
  RB Euler angles are in radians but are not used in place of GF2 averages.
  Selected same-phase pairs additionally show cubic/hexagonal
  symmetry-reduced disorientation. Loading a new pair clears prior phase
  assignments so unrelated phase IDs are not reused silently.

Text uploads are limited to 10 MiB each and legacy workbooks to 100 MiB each;
text tables and grids are limited to 100,000 records.
Uploaded data and submitted results are kept in the user's
server session, not written to project files. Each page retains its last
submitted results while the session is active; submit again after changing
inputs to update them.

These are partial scientific workflows, not the original MATLAB GUIs.
The NIMS area model is ideal, not an instrument calibration; PopIn candidates
are not confirmed events; the three HCP family choices do not cover every
HCP family or infer CRSS/activity.
Orientations, coordinate frames, scan order, and units require verification.
Grid coordinates are indices, and a 2D boundary trace does not establish a
full grain-boundary plane. Separate experiments are not spatially registered
or correlated by this app.

Separate REST service
---------------------

The existing FastAPI browser interface and JSON REST API remain available.
Its landing page includes a capability overview, a local copy of the
illustration, documentation and contact links. Use **Start an analysis** to
reach the CSV form, or **API docs** to open the interactive REST documentation.
The notebook-derived options above are exposed through the Python API and
Streamlit; they do not add or change REST request fields.
Install and start them separately with::

    python -m pip install -e ".[web]"
    python -m indy.webapp

Open ``http://127.0.0.1:8000`` in a browser. The service binds to localhost by
default; do not expose it to an untrusted network without adding appropriate
authentication and deployment protections. Uploaded files are processed in
memory and are not saved to disk. Each CSV is limited to 10 MiB and each map
to 100,000 pixels.

Opening the app from PowerShell
-------------------------------

Keep the server terminal open. In a second PowerShell terminal, open the URL
in your default browser with::

    Start-Process "http://127.0.0.1:8000"

A URL on its own is not a PowerShell command; alternatively, paste it into
your browser's address bar.

If startup reports ``WinError 10048``, another process is already using the
port. Leave that process running and choose another port, for example::

    python -m indy.webapp --port 8001

After startup succeeds, open the matching URL from a second terminal::

    Start-Process "http://127.0.0.1:8001"

Press Ctrl+C in the server terminal when you want to stop the app.

Supported inputs
----------------

Choose Nanoindentation, EBSD, or both. The combined option runs each dataset
independently; it does not register, correlate, or overlay the maps.

* **Nanoindentation:** upload a numeric comma-separated file with one
  indentation per row and depth, load, and stiffness columns. Set the grid
  dimensions and column indices in the form. Defaults assume depth in nm,
  load in mN, and stiffness in N/m. Unit scale fields convert depth and load
  to metres and newtons. The analysis calculates ideal-tip Oliver-Pharr
  hardness and combined indentation modulus maps. Invalid contact measurements
  are omitted from the maps. KAMM and H/E clustering are optional. The ideal
  area coefficient is an approximation, not an instrument calibration.
* **EBSD:** upload one orientation per pixel, with Bunge ZXZ Euler angles
  ``phi1, Phi, phi2`` in degrees. Set the grid dimensions, CSV columns, cubic
  crystal structure (FCC or BCC), and sample-frame loading direction. The map
  shows the maximum Schmid factor across the generated cubic slip systems.
  HCP and vendor-specific EBSD formats are not currently supported; export
  Euler angles to a numeric CSV first.

In both cases, rows must be in acquisition order. Enable serpentine layout
when alternate scan rows were acquired in reverse. No physical spacing,
coordinates, calibration, or registration is inferred.

REST API
--------

* ``GET /api/health`` returns service status.
* ``GET /api/analyses`` lists the available analysis modes.
* ``POST /api/analyze`` accepts multipart form data. It returns JSON summaries,
  numerical map values (``null`` for omitted/nonfinite values), and PNG plots
  as data URLs. The form field names and types are described by
  ``GET /docs`` (the generated OpenAPI interface).

For ``POST /api/analyze``, send ``dataset_type`` as ``ni``, ``ebsd``, or
``both``, along with positive integer ``rows`` and ``columns``. Include
``ni_file`` and/or ``ebsd_file`` as required by the selected mode. The browser
form exposes the supported column, unit, grid, and model settings.
