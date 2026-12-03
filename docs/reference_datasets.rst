Bundled reference datasets
============================================================

Every installation includes ``src/indy/reference_datasets`` (inside the
installed ``indy`` package). These compact files are **synthetic demonstrations**,
not experimental measurements or validation against the original toolboxes.
They were generated in indy; no upstream measurements are redistributed.
They use the project's GPL-2.0-only license.

Try them without downloading another repository
------------------------------------------------------------

Install the workbench and launch it::

    python -m pip install "indy-indentation[streamlit]"
    indy-ui

On any workflow page, select **Use bundled synthetic reference data** and
submit the analysis. STABiX still requires explicit slip-family assignments.
For NIMS, enable the optional multilayer fit with its default layer inputs.
For TriDiMap, choose two components and Gaussian mixture; ``h`` fits the
hardness distribution alone. Raw data always drive clustering and statistics.

From a checkout, the same demonstrations run as a script::

    python -m pip install -e ".[analysis]"
    python examples\reference_workflows.py all

Or install ``.[examples,analysis]`` and run
`the self-contained reference notebook
<https://github.com/DavidMercier/indy/blob/main/notebooks/reference_datasets.ipynb>`_.
The four original measured-data notebooks remain separate examples requiring
their documented sibling repositories.

Access the installed files from Python:

.. code-block:: python

    import json
    import numpy as np
    from indy import datasets

    print(datasets.files("nims"))
    path = datasets.get_path("tridimap_grid.csv")
    values = np.loadtxt(path, delimiter=",")
    manifest = json.loads(datasets.get_path("manifest.json").read_text())

``datasets.files`` accepts ``nims``, ``popin``, ``tridimap`` or ``stabix``.
Paths refer to package resources: copy a file elsewhere before editing it.
Comment headers start with ``#``; no extra header skipping is required.

Contents, units and expected results
------------------------------------------------------------

* ``nims_curve.txt``: 12 whitespace-separated six-column samples. Columns are
  depth (nm), depth SD, load (mN), load SD, stiffness (N/m), stiffness SD.
  The SD columns are zero placeholders, **not measured uncertainties**.
  Oliver-Pharr with epsilon 0.75, beta 1 and area coefficient 24.5 gives
  hardness 3 GPa. Removing the 1140 GPa, Poisson-ratio 0.07 indenter compliance
  and fitting the layered model recovers a top-film plane-strain modulus
  of 80 GPa. Three nominal 500 nm films are ordered from the surface:
  plane-strain moduli 80, 120 and 70 GPa, above a 180 GPa substrate.
  This is a forward-model round trip, not independent validation of that theory.
* ``popin_curve_1.csv`` through ``popin_curve_3.csv``: depth (nm), load (mN).
  Each contains two imposed jumps. With a 5 nm grouped-increment threshold
  or a 5 nm curvature-peak prominence, event endpoints are zero-based indices
  3 and 7. First-event loads are 0.15, 0.24 and 0.33 mN; second-event loads
  are 0.35, 0.56 and 0.77 mN. These artificial bursts do not calibrate a
  detection threshold for measured experiments.
* ``tridimap_grid.csv``: hardness (GPa), modulus (GPa), and known synthetic
  population ID. Reshape to 6 by 6 in row-major order, **without serpentine
  reversal**. Ignore the third column as a feature. There are 35 valid pairs,
  populations of 17 and 18, and a missing pair at row 2, column 2. A two-component
  hardness mixture with seed 42 recovers those assignments. The example compares
  BIC for one through three components; these are statistical populations,
  not identified material phases.
* ``stabix_GF2.txt`` and ``stabix_RB.txt``: a matched three-grain, three-segment
  pair using the app's 12/14-column formats. GF2 Euler angles are Bunge degrees,
  RB Euler angles radians, and coordinates micrometres. For this demonstration,
  phase 1 is hexagonal and phase 2 cubic BCC. Grains 1 and 2 differ by a
  hexagonal symmetry operation and have zero hexagonal disorientation, within
  floating-point precision. No boundary-plane normals or co-registration with
  the indentation examples are supplied.

Provenance and reproducibility
------------------------------------------------------------

``manifest.json`` records roles, units, parameters, expected checks and SHA-256
hashes. The deterministic generator is
``examples/generate_reference_datasets.py``; run it from a checkout to regenerate
the bundled files. Tests verify hashes, regeneration, analytical contact
properties, event indices, population recovery and GF2/RB linkage.
Regeneration is checked numerically: different numerical stacks may change
last floating-point digits and therefore file hashes.

Synthetic examples test software behavior. Scientific validation still
requires calibrated measured data, acquisition metadata, independent reference
results and an uncertainty assessment.
