Notebook review and capability coverage
============================================================

The local Python notebook inventory contains 13 upstream notebooks:
three NIMS, one PopIn, seven STABiX and two TriDiMap. All source cells were
reviewed, along with relevant delegated helper routines and indy's four
measured-data notebooks. Upstream notebooks were **not executed wholesale**:
some invoke commercial FEM, external databases or optional scientific stacks.
This is a capability review, not certification of every upstream result.

The local inventories correspond to these repositories:
`NIMS <https://github.com/DavidMercier/NIMS>`_,
`PopIn <https://github.com/DavidMercier/PopIn>`_,
`STABiX <https://github.com/stabix/stabix>`_ and
`TriDiMap <https://github.com/DavidMercier/TriDiMap>`_.
The reviewed copies use GPLv2 for NIMS/PopIn and AGPLv3 for STABiX/TriDiMap;
third-party material may have separate terms. New indy implementations
are independently written; neither their code nor measured data is bundled.

Notebook-by-notebook crosswalk
------------------------------------------------------------

NIMS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``notebooks/multilayer_elastic_vs_plastic.ipynb``: calibrated contact and
  layered elastic fitting motivate ``contact.multilayer_modulus`` and
  ``fit_multilayer_top_modulus``. Indy fits only the top film with fixed
  deeper layers, using nominal thicknesses. The notebook's CSM correction,
  depth-dependent thickness correction and Saha/Mercier film-hardness
  inversions are not reproduced.
* ``notebooks/multilayer_indentation.ipynb``: the same layered compliance
  workflow is available in the Python API and Streamlit. Saved MATLAB YAML
  reference checks, legacy indenter conventions, Abaqus/Abapy and FEM mesh
  export remain upstream. Indy removes indenter compliance using the physical
  ``1-nu_i**2`` convention, not the notebook's legacy elastic reduction.
* ``notebooks/single_film_elastic_vs_plastic.ipynb``: existing indy functions
  cover Doerner-Nix fitting, Saha and Mencik variants, and Bhattacharya-Nix
  hardness. The notebook's 13-model scorecard, Gao/Perriot/Korsunsky/Jung/Hay
  options, CSM correction and propagated hardness sensitivity are not claimed.
  In particular, the reviewed Hay comparison defines a fit parameter that its
  prediction does not use; that comparison was not adopted as a valid fit.

PopIn
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``python/popin_detection.ipynb``: indy now offers grouped increments or
  prominence-based first/second-difference peaks, selectable event number,
  inclusive-minimum/exclusive-maximum depth cropping, and load or depth
  statistics. ``popin.detect_peaks`` also supports dh/dP compliance in the
  Python API. It uses SciPy's peak prominence, **not** the upstream padded
  six-criterion hysteresis detector or its automatic delta rule. Endpoint
  candidates are not confirmed peaks. Missing requested events and nonpositive
  critical values are reported. Weibull remains zero-location MLE, not the
  notebook's least-squares fit to modified plotting positions.

STABiX
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``MTEX2016_exercises/MTEX2016_Mercier_1st_exercise_python.ipynb``:
  rotations, m-prime and symmetry-reduced same-phase misorientation are
  available. New HCP generators cover basal, prismatic and first-order
  pyramidal c+a families. General Miller-index conversion, CIF import and
  complete MTEX crystal support remain upstream.
* ``MTEX2016_exercises/MTEX2016_Mercier_2nd_exercise_python.ipynb``:
  indy has Cartesian rotations and residual Burgers magnitudes.
  Its residual is minimized over direction sign, unlike a fixed signed-vector
  difference. No general HCP Miller rotation-axis interface is provided.
* ``MTEX2016_exercises/MTEX2016_Mercier_3rd_exercise_python.ipynb``:
  ``slip.boundary_trace_factor`` uses intersections of slip **planes** with an
  explicit 3D boundary plane. The exercise's direction-based cross-product
  expression is not treated as the same formula. Two-dimensional RB traces
  cannot supply the missing boundary normal.
* ``MTEX2016_exercises/MTEX2016_Mercier_4th_exercise_python.ipynb``:
  grain-average Schmid and slip-transfer geometry are supported through paired
  GF2/RB import. Pixel-level MTEX grain reconstruction and segmentation are not.
* ``python/chi_factor_example.ipynb``: ``boundary_trace_factor`` supplies the
  absolute intersection-alignment times direction-alignment geometry used by
  the chi example. It rejects undefined intersections. No literature-specific
  threshold, activity or mechanistic interpretation is inferred.
* ``python/ebsd_mprime_example.ipynb``: indy supports paired GF2/RB boundary
  maps, cubic/HCP systems, m-prime, signed N and sign-minimized residuals.
  The UI retains maximum-m-prime coloring and adds selected same-phase
  disorientation. Length-weighted grain-pair exports, every HCP family and
  literature-table reproduction remain upstream.
* ``python/experimental_descriptors.ipynb``: shared unloading/contact and
  slip-geometry concepts are partly available. AFM scan processing, CRSS
  competition, IPF/quaternion feature tables, clustered uncertainty models,
  ordinal mechanism evidence and Granta MI schema/upload integration are not
  ported. Its database and export cells were inspected, not executed.

TriDiMap
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``python/kamm_clustering.ipynb``: indy now supports H/E or H/E/KAMM
  Gaussian mixtures in addition to existing K-means and five KAMM descriptors.
  Mixtures expose posterior probabilities, uncertainty rejection, component
  weights, physical-unit centers/covariances and AIC/BIC. No universal
  improvement over H/E clustering or physical-phase identification is claimed.
* ``python/pdf_deconvolution.ipynb``: one-property hardness/modulus mixtures
  support statistical deconvolution and comparison of component counts through
  returned AIC/BIC. Independent interpolation/smoothing outputs preserve raw
  data and missing footprints by default. Streamlit processing is display-only:
  fits and statistics use raw measurements. Automated physical phase naming,
  multi-file analysis exports and xlsx support remain outside this extension.

New API conventions
------------------------------------------------------------

Layered compliance uses surface-first films, with effective radii
:math:`a_0=a` and :math:`a_{j+1}=a_j+2t_j/\pi`:

.. math::

   \frac{1}{E_\mathrm{stack}^*}
   = 2a\left[\sum_j
       \frac{t_j}{a_j(\pi a_j+2t_j)E_j^*}
       +\frac{1}{2a_n E_s^*}\right].

Here :math:`E^*=E/(1-\nu^2)`, not combined indenter/sample modulus.
Only one modulus is fitted; all thicknesses and lower moduli must be known.
No uniqueness, experimental validity or confidence interval follows merely
from numerical convergence.

HCP Cartesian X follows a1, Z follows c, and
``a2=(-1/2,sqrt(3)/2,0)``. Families contain 3 basal, 3 prismatic or 12
first-order pyramidal c+a systems, without sign duplicates. Supply the actual
material c/a, especially for pyramidal systems. Misorientation accepts proper
cubic O or hexagonal D6 symmetry for same-phase comparisons.

Mixtures require ``.[analysis]`` (included in ``.[streamlit]``). Their features
are ``h``, ``e``, ``he`` or ``he_kamm``. Labels and posterior columns follow
increasing first-feature means. Invalid pixels have NaN probabilities and
label 0; rejected uncertain pixels retain their probabilities but get label 0.
Mixture weights differ from assigned area fractions. AIC/BIC use standardized
features and may only be compared on the same features and samples.
``phase_statistics`` fractions instead use assigned finite pixels only.

``maps.process_map`` returns interpolation, smoothing and original-index X/Y
coordinates without modifying inputs. Sigma is in refined pixels, not
micrometres. Processed pixels are correlated estimates, not additional indents.
Its output is limited to 100,000 pixels; missing footprints remain NaN unless
filling is explicitly requested and sufficient support exists.

See :doc:`reference_datasets` for reproducible self-contained demonstrations,
and :doc:`webapp` for the exposed UI options. The original measured-data
notebooks remain useful for comparison, but do not imply complete parity.
