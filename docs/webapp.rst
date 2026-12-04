Streamlit web app
=================

Streamlit workbench
-------------------

The Streamlit app opens on **Welcome**, with a short introduction, four
workflow summaries, reference-data guidance, documentation and contact links.
Choose an **Open workflow** link or use the left-hand navigation menu.
The bundled light/dark theme works from an installed package as well as a
checkout; appearance can be changed in Streamlit settings.

The supplied welcome illustration introduces the materials-design context
for NIMS contact mechanics, PopIn displacement-burst analysis, TriDiMap
property maps and STABiX crystallographic geometry. It also shows the wider
toolbox ecosystem; ScratchPlot and 3D maps are not indy workflows.

Install the published workbench from PyPI in your active Python environment::

    python -m pip install "indy-indentation[streamlit]"
    indy-ui

See :doc:`installation` for downloaded wheels and source installation.
From a source checkout, use ``python -m pip install ".[streamlit]"`` instead.

.. note::

   The interface described below reflects the current source checkout. The
   published 0.2.0 package may show older topic names, icons and layouts until
   a new release is published.

After installation, ``indy-ui`` works from any directory; a checkout is not
required. Use an editable install (``-e``) only when developing the source.

Open ``http://127.0.0.1:8501``. In PowerShell, use a second terminal to open your
browser::

    Start-Process "http://127.0.0.1:8501"

The launcher binds to localhost. If port 8501 is occupied, choose another::

    indy-ui --server.port=8502

Then open ``http://127.0.0.1:8502`` instead. If Windows says ``indy-ui`` is
not recognized, activate the environment where you installed the extra or
use its ``Scripts\indy-ui.exe`` launcher; see :ref:`windows-launcher`.
When running from a source checkout instead, launch the app from the project
root with::

    python -m streamlit run src\indy\streamlit_app.py --server.address=127.0.0.1

Keep the server terminal open; Ctrl+C stops it. The launcher binds to
localhost and disables usage telemetry. Do not expose the app to an untrusted
network without appropriate authentication and deployment protections.

Topics in the left menu
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The left navigation switches topics. Each workflow keeps its settings on the
left and its results on the right when space permits; on narrower screens
they stack. Charts and maps have a maximum display width to remain readable
on wide screens. The multilayer topic uses a stacked-layers icon, and Pop-in
uses a curve icon. The original toolbox names are retained below for reference.

Every analysis page offers **Use bundled synthetic reference data**. This loads small,
documented examples without an upload or sibling repository. See
:doc:`reference_datasets` for units and known results. These are demonstrations,
not measured validation data. The :doc:`notebook_coverage` review explains
which upstream workflows are supported and which are not.

* **Multilayer sample analysis (NIMS):** upload one or more numeric CSV or text curves containing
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
* **Pop-in analysis (PopIn):** upload one or more legacy MTS ``.xls`` workbooks (sheets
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
* **2D mapping (TriDiMap):** upload a legacy MTS ``.xls`` Results sheet with Test,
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
* **Slip transmission at grain boundaries (STABiX):** upload **both** a 12-column GF2 grain file and the matching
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
