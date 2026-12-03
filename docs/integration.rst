Indy: integrating indentation and microstructure workflows
==========================================================

.. image:: assets/indy-logo.png
   :alt: indy: indentation and microstructure
   :align: center
   :width: 800px

Purpose and original documentation
----------------------------------

``indy`` brings selected concepts from four toolboxes into one pip-installable
Python API. It is an independently written, **partial implementation**, not
a wrapper around the MATLAB GUIs and not a complete port. For the original
methods, workflows and citations, see:

* `NIMS documentation <https://nims.readthedocs.io/en/latest/>`_:
  nanoindentation, contact mechanics and thin films.
* `PopIn documentation <https://popin.readthedocs.io/en/latest/>`_:
  pop-in detection, contact and event statistics.
* `STABiX documentation <https://stabix.readthedocs.io/en/latest/>`_:
  crystallography and slip transfer across grain boundaries.
* `TriDiMap documentation <https://tridimap.readthedocs.io/en/latest/>`_:
  mechanical property maps and phase analysis.

The original repositories include different licenses and third-party material.
This project does not redistribute their example data or MATLAB code.
It now bundles its own :doc:`reference_datasets`; the
:doc:`notebook_coverage` review records all 13 upstream notebooks and remaining
capability gaps.

Shared data and model flow
--------------------------

::

    load-depth-(stiffness) -> IndentationCurve
           |                       |
           |                       +-> popin: event detection, CDF, event energy
           +-> contact: H, indentation modulus, thin-film models
                                         |
    gridded measurements (H, E) --------> maps: KAMM, clustering, plotting
    crystallography + orientations -----> slip: Schmid, m-prime, N, residual

The modules share SI numerical conventions and can be composed by the caller;
they do not automatically register separate experiments to one another.
In particular, an EBSD map cannot be associated with an indentation map
without measured coordinates and an independently determined registration.
The demonstration datasets below are **different specimens**, so their
results are not correlated or combined into one physical dataset.

The central ``IndentationCurve`` holds depth in metres, load in newtons and
optional stiffness in N/m. ``contact`` returns contact depth, projected area,
hardness and combined indentation modulus in SI. For an ideal tip, for example,
Oliver-Pharr uses :math:`h_c=h-\epsilon P/S`, :math:`A=24.5h_c^2`,
:math:`H=P/A`, and :math:`E_r=S\sqrt{\pi}/(2\beta\sqrt{A})`. The calibrated
area and Loubet options are available for suitable calibrations. Bilayer
models instead use sample plane-strain moduli :math:`E/(1-\nu^2)`, not the
combined indenter/sample modulus.

``popin`` operates on the same curve objects. Its grouped increments and
prominence-based difference peaks are **not** PopIn's MATLAB peak detector.
``slip`` accepts Cartesian slip
directions and normals in the same frame and applies explicit Bunge rotations.
``maps`` operates on 2D E/H rasters in Pa; it offers KAMM, K-means, Gaussian
mixtures, phase statistics and separate interpolation/smoothing outputs.
KAMM uses grid-index neighbourhoods, not measured
distances. Missing and nonpositive map pairs remain unassigned.

.. list-table::
   :header-rows: 1

   * - Source toolbox
     - Implemented examples in indy
     - Not yet ported
   * - NIMS
     - Oliver-Pharr, Loubet, calibrated area, Doerner-Nix, Saha, Mencik,
       Bhattacharya-Nix, bilayer fit and layered top-film modulus fit
     - Other multilayer models, CSM correction, uncertainty and FEM
   * - PopIn
     - Hertz, increment/curvature peaks, selected-event statistics, Weibull,
       modified Weibull and conditional energy
     - MATLAB detection parity, Mason distribution and GUI
   * - STABiX
     - Rotations, cubic/HCP families, same-phase disorientation, GF2/RB maps,
       m-prime, N, residual Burgers, Schmid and boundary-plane geometry
     - Vendor EBSD pixel import, full HCP system generators, CPFEM and MATLAB GUI
   * - TriDiMap
     - Rasterization, KAMM, K-means/GMM, probabilities, AIC/BIC,
       phase statistics and separate interpolation/smoothing
     - Image registration, 3D/4D and original MATLAB GUI

For example, the same curve can be passed independently to contact and pop-in
analysis:

.. code-block:: python

    from indy import IndentationCurve, contact, popin

    curve = IndentationCurve.from_csv(
        "measurements.csv", stiffness_column=2,
        depth_scale=1e-9, load_scale=1e-3, stiffness_scale=1.0,
    )
    events = popin.detect_jumps(curve, minimum_increment=5e-9)
    # Select a physically appropriate positive sample; instrument calibration
    # and frame compliance corrections must be handled separately.
    i = 20
    properties = contact.oliver_pharr(curve.depth[i], curve.load[i], curve.stiffness[i])
    print(events, properties.hardness)

The threshold, sample index, input column order and unit scales are examples;
they are not suitable for every file. For a registered, regular grid of such
measurements, the resulting H/E arrays can subsequently be passed to
``maps.kamm_descriptors`` and ``maps.cluster_phases``. Do not mix a combined
indentation modulus with a sample Young's modulus without documenting and
applying the indenter correction.

Four reproducible examples
--------------------------

From the ``indy`` project directory, create an environment and install::

    python -m pip install -e ".[examples]"

The examples expect the source repositories under the same parent folder as
``indy``. Set the ``INDY_DATA_ROOT`` environment variable for notebooks if
they are elsewhere. For scripts, pass ``--data-root`` instead. No source
repository or upstream measured example data is included in the pip distribution.
For independent examples without those repositories, use
``python examples\reference_workflows.py all`` or the reference notebook
described in :doc:`reference_datasets`.

The notebooks are independent and can be run separately or concurrently.
Open them in Jupyter or VS Code, select the environment with the examples
extra installed, and run all cells. Each uses the corresponding workflow in
``examples/workflows.py`` and displays its result. The script can instead
open a plot interactively or save one with ``--output``::

    python examples\workflows.py nims --output nims.png
    python examples\workflows.py popin --output popin.png
    python examples\workflows.py stabix --output stabix.png
    python examples\workflows.py tridimap --output tridimap.png

To override the data location on Windows, append for example
``--data-root C:\github``.

* `NIMS notebook <https://github.com/DavidMercier/indy/blob/main/notebooks/nims.ipynb>`_: the bundled
  ``MTS_3films_Au-Ti-SiO2-Si_CSM-1nm.txt`` has six columns, in nm, mN
  and N/m. The example uses depth, load and stiffness, with an ideal area
  and no CSM correction. It reports composite hardness and combined modulus,
  **not** a fit of three separate films.
* `PopIn notebook <https://github.com/DavidMercier/indy/blob/main/notebooks/popin.ipynb>`_: the 50-sheet
  ``mts-XP_Indcon5um_Al2O3-40nm.xls`` workbook uses nm and mN and has a
  loading/hold segment marker. Events are threshold candidates, not
  confirmed pop-ins. The Weibull CDF excludes unobserved and nonpositive
  events, without censoring correction.
* `STABiX notebook <https://github.com/DavidMercier/indy/blob/main/notebooks/stabix.ipynb>`_: the measured
  ``MPIE_Ti_alloy_GF2_RDdownTDright.txt`` grain file and
  ``MPIE_Ti_alloy_RB_RDdownTDright.txt`` boundary file provide orientations
  and traced boundaries. The script uses the first alpha-alpha segment and
  three HCP **basal** systems specified explicitly, not all HCP systems;
  the plotted maximum cannot establish slip activity.
* `TriDiMap notebook <https://github.com/DavidMercier/indy/blob/main/notebooks/tridimap.ipynb>`_: the 625 GPa E/H pairs
  from ``MTS_example1_25x25_flower.xls`` are a steel matrix/carbide example.
  The 25-by-25 X-fast serpentine raster follows the source example, but its
  summary lacks XY coordinates or spacing. Verify the assumed orientation.
  Cluster labels are statistical, not verified phase identities.

In the current local examples, the scripts ran successfully with 37 NIMS
contact points, 50 PopIn curves, 430 STABiX grain records and 625 TriDiMap
measurements. The PopIn threshold yielded 20 curves with candidates, of
which two had nonpositive first-event loads; the other 30 had no detected
event. These counts depend on the input files and settings.

All examples are exploratory. Use instrument calibrations, acquisition
metadata, appropriate uncertainty analysis and independent experimental
validation before making scientific claims.

Interactive workflows
---------------------

The :doc:`webapp` provides a Streamlit workbench with separate sidebar pages
for NIMS and PopIn curves, TriDiMap H/E grids, and paired STABiX GF2/RB files.
The example scripts and the app share the MTS workbook and GF2/RB readers.
The workbench does not extend the underlying models to full MATLAB parity
or automatically register different experiments.

Visual identity
---------------

The logo, :download:`PNG icon <assets/indy-icon.png>` and
:download:`multi-size ICO icon <assets/indy-icon.ico>` are derived from the
supplied source illustration.
