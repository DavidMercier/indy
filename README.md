# indy

<img src="https://raw.githubusercontent.com/DavidMercier/indy/main/docs/assets/indy-logo.png" alt="indy: indentation and microstructure" width="900">

`indy` is a Python library for indentation and microstructure analysis,
inspired by the NIMS, PopIn, STABiX and TriDiMap toolboxes. It is **not a
complete port**: the MATLAB applications remain the reference for their full
features, model options and validated workflows.

## Install

Python 3.10 or newer is required. The distribution is named
`indy-indentation`; import it as `indy`.

Install the Streamlit workbench from [PyPI](https://pypi.org/project/indy-indentation/):

```powershell
python -m pip install "indy-indentation[streamlit]"
indy-ui
```

On Windows, if `indy-ui` is not recognized, the install may still have
succeeded: Python's `Scripts` directory may not be on `PATH`. See the
[installation guide](https://indy-toolbox.readthedocs.io/en/latest/installation.html#windows-launcher)
for how to find and run the installed launcher.

For the Python library alone, use `python -m pip install indy-indentation`.
Version [0.2.0](https://pypi.org/project/indy-indentation/0.2.0/) is published;
no source checkout is required.

From a downloaded or cloned source checkout, use `python -m pip install .`.
For development only, use `python -m pip install -e .`.
Run tests with `python -m unittest discover -s tests`.

For four runnable source-data examples and Jupyter notebooks, install
`python -m pip install -e ".[examples]"` and see the
[integration guide](https://indy-toolbox.readthedocs.io/en/latest/integration.html). It describes the common data
flow, assumptions and links to the original toolbox documentation.

After launching `indy-ui`, open <http://127.0.0.1:8501>, start on **Welcome**, and use the left menu for
**Multilayer sample analysis** (NIMS), **Pop-in analysis**, **2D mapping** (TriDiMap),
or **Slip transmission at grain boundaries** (STABiX).
These topic names and the updated layout describe the current source checkout;
the published 0.2.0 package may look different until a new release is published.
See the [web app guide](https://indy-toolbox.readthedocs.io/en/latest/webapp.html) for formats,
launch options, and scientific limitations.

### Downloadable packages

A wheel is a real installable package: users do not need a source checkout.
From the folder containing a downloaded wheel:

```powershell
python -m pip install ".\indy_indentation-0.2.0-py3-none-any.whl[streamlit]"
indy-ui
```

If Windows reports that `indy-ui` is not recognized, use the Windows launcher
instructions in the [installation guide](https://indy-toolbox.readthedocs.io/en/latest/installation.html#windows-launcher).

Omit `[streamlit]` for the Python library alone. See the
[installation and publishing guide](https://indy-toolbox.readthedocs.io/en/latest/installation.html)
for building wheel/source archives, sharing them through GitHub Releases,
and publishing to PyPI.

## Reference datasets and notebook coverage

Every installation includes a compact [reference datasets folder](https://github.com/DavidMercier/indy/tree/main/src/indy/reference_datasets)
with synthetic NIMS curves, three PopIn curves, a two-population indentation grid,
and matching STABiX GF2/RB files. Select **Use bundled synthetic reference data**
on any Streamlit analysis page; no sibling toolbox checkout is needed.

The [dataset guide](https://indy-toolbox.readthedocs.io/en/latest/reference_datasets.html) documents units, provenance,
hashes and expected results. Run all four self-contained examples with:

```powershell
python -m pip install -e ".[analysis]"
python examples\reference_workflows.py all
```

For Jupyter, install `.[examples,analysis]` and open the
[reference notebook](https://github.com/DavidMercier/indy/blob/main/notebooks/reference_datasets.ipynb).
The [notebook coverage review](https://indy-toolbox.readthedocs.io/en/latest/notebook_coverage.html) maps all 13 reviewed
upstream notebooks to supported features and explicit gaps. Synthetic results
demonstrate software behavior, not experimental validation.

To build the documentation locally, install `docs/requirements.txt` and run
`python -m sphinx -b html docs docs/_build/html`.

## Example

```python
import numpy as np
from indy import IndentationCurve, contact, maps, popin, slip

curve = IndentationCurve(
    depth=np.array([0, 10, 20, 45, 50]) * 1e-9,
    load=np.array([0, 0.1, 0.2, 0.3, 0.4]) * 1e-3,
)
events = popin.detect_jumps(curve, minimum_increment=20e-9)
properties = contact.oliver_pharr(
    depth=100e-9, load=1e-3, stiffness=50_000, beta=1.0,
)
systems = slip.SlipSystems(normals=[[0, 0, 1]], directions=[[1, 0, 0]])
compatibility = slip.mprime(systems, systems)
phases = maps.cluster_phases(
    np.array([[2., 2.1], [6., 6.1]]) * 1e9,
    np.array([[100., 101.], [200., 201.]]) * 1e9, 2, kamm_order=1,
)
```

`IndentationCurve.from_csv` loads numeric columns; specify explicit scale
factors for conversion to metres, newtons and newtons per metre. The curve's
`loading_work()` integrates a user-selected monotonic loading segment. Use
`maps.plot_curve` and `maps.plot_map` for basic visualizations.

### Additional workflows

```python
# Calibrated area coefficients must be in SI; here an ideal Berkovich tip.
props = contact.calibrated_contact(100e-9, 1e-3, 50_000, [24.5], method="loubet")
# Sample plane-strain moduli, not combined tip/sample moduli.
composite = contact.mencik([50e-9, 100e-9], 200e-9, 80e9, 180e9,
                           model="reciprocal_exponential", alpha=1.0)
fit = contact.fit_doerner_nix([50e-9, 100e-9, 200e-9],
                              [82e9, 95e9, 120e9], 200e-9, 180e9,
                              initial_film_modulus=80e9)

fcc = slip.cubic_slip_systems("fcc")
other = fcc.rotated(slip.bunge_rotation([20, 45, 70]))
pairwise_mprime = slip.mprime(fcc, other)
pairwise_n = slip.n_factor(fcc, other)
residual_m = slip.residual_burgers(fcc, other, 0.25e-9, 0.25e-9)

hardness = maps.rasterize_scan([2e9, 3e9, 5e9, 4e9], 2, 2, serpentine=True)
modulus = maps.rasterize_scan([100e9, 110e9, 200e9, 190e9], 2, 2, serpentine=True)
descriptors = maps.kamm_descriptors(hardness, modulus, order=1)
```

`popin.event_energy(curve, start, end)` integrates a manually selected event,
using inclusive, zero-based indices. Optional dissipation requires an explicit
elastic energy change. Fracture energy, energy release rate and an LEFM
toughness estimate additionally require a fracture fraction, fracture area,
specimen Young's modulus, Poisson ratio and plane-stress/plane-strain choice.
No missing physical quantities are inferred.

## Scope and scientific conventions

| Area | Implemented | Not yet implemented |
|---|---|---|
| NIMS | Oliver-Pharr/Loubet, calibrated area, modulus conversion, bilayer models/fitting, layered compliance and top-film modulus fitting | remaining film models, CSM correction, uncertainty and FEM |
| PopIn | grouped increments, prominence peaks, selected-event load/depth statistics, Hertz, Weibull, conditional event energy and LEFM estimates | MATLAB six-criterion detector parity, Mason model and GUI |
| STABiX | FCC/BCC and basal/prismatic/pyramidal HCP systems, Bunge rotations, same-phase disorientation, m-prime, N, residual Burgers, Schmid, boundary-plane geometry and paired GF2/RB maps | full HCP family coverage, pixel grain reconstruction, AFM/CRSS workflows and CPFEM |
| TriDiMap | rasterization, KAMM, K-means, Gaussian mixtures with posteriors/AIC/BIC, phase statistics, separate interpolation/smoothing | ISOMAP, image registration and 3D/4D maps |

Depth and radius are in **m**, load in **N**, stiffness in **N/m**, modulus
and hardness in **Pa**, area in **m²**, work in **J**, energy release rate
in **J/m²**, and toughness estimate in **Pa sqrt(m)**. Input CSV units
are not inferred. Bilayer models take sample reduced moduli E/(1-nu²);
the Hertz and Oliver-Pharr functions use the combined sample/indenter
indentation modulus. The default ideal Berkovich area coefficient and epsilon
are approximations, not instrument calibration. The calibrated-area function
requires coefficients compatible with SI input and output; convert each
coefficient individually if the calibration uses nm. No frame-compliance or
pile-up correction is applied. Loubet and Saha model assumptions and the
applicability range of each film model must be checked for the experiment.
The Doerner-Nix fit assumes known substrate modulus and thickness and does not
provide uncertainty; a converged fit does not ensure a well-constrained
solution. The Hertz fit fixes radius and assumes zero depth and load offsets.

The grouped jump detector remains available. `popin.detect_peaks` instead uses
prominence on first/second depth differences or dh/dP compliance; it requires
interior peaks and is not the upstream hysteresis detector. Streamlit adds
depth-window cropping and selectable event number and critical parameter.
Weibull fitting uses
maximum likelihood with zero location; this differs from fitting a plotted
empirical CDF. Modified Weibull fitting instead uses least squares on distinct
empirical CDF points and its scale parameter is the median; this differs from
the MATLAB GUI's data selection, tie weighting and fitting bounds. Energy
estimates are conditional on user-supplied physical inputs, not measured KIc.

KAMM uses Pa inputs, grid-index Manhattan shells and includes the centre in
each average. Shell 2 excludes shell 1. KAMM has units Pa²; KAEM and KAPM
have units Pa. The ratio denominator regularizer is 1000 Pa and population
standard deviations are floored at 0.001 Pa, matching TriDiMap's GPa-based
constants. The ratio may be nonfinite at a singular denominator; other
descriptors remain available. Spatial distances are not used. Clustering
excludes missing, nonfinite and nonpositive H/E pairs
as label 0. K-means labels are sorted by mean hardness; mixture labels follow
the first selected feature. Neither identifies physical phases. Mixture
probabilities remain available for uncertain measurements rejected as label 0;
fractions include all valid feature pixels, while `phase_statistics` fractions
use assigned finite pixels only. KAMM is an optional third feature.
Random initialization is seeded. Rasterization assumes the first row proceeds
left-to-right and reverses alternate rows only when explicitly selected.
Coordinates, units and rotation conventions must be supplied consistently;
Bunge uses intrinsic ZXZ crystal-to-sample rotations, and slip pairs must be
rotated into one Cartesian frame before comparison. Burgers residuals minimize
over direction sign; signed N factors depend on the input vector signs.
A 2D boundary trace cannot establish a full grain-boundary plane.

Layered fitting requires known nominal thicknesses and deeper plane-strain
moduli, ordered from surface to substrate. It does not fit every layer or
apply CSM corrections. HCP generation needs the material's c/a; disorientation
is defined here only for same-phase comparisons. Mixtures require the optional
`analysis` extra, included in `streamlit`. Compare AIC/BIC only on identical
samples/features. Map processing returns separate arrays; Streamlit uses
processed maps only for display and keeps raw data for statistical analysis.

These are research building blocks, not certified measurements. Validate
against calibrated experiments and the original toolboxes before use in
scientific conclusions.

## Sources and provenance

Equations and concepts are described in:

* Oliver and Pharr (1992), contact depth and stiffness-based modulus:
  <https://doi.org/10.1557/JMR.1992.1564>.
* Doerner and Nix (1986), depth-sensing indentation:
  <https://doi.org/10.1557/JMR.1986.0601>.
* Mencik et al. (1997), thin-layer modulus approximation functions including
  Doerner-Nix: <https://doi.org/10.1557/JMR.1997.0327>.
* Hochstetter et al., Loubet contact-depth approach:
  <https://doi.org/10.1080/00222349908248131>.
* Chechenin et al., modified Weibull:
  <https://doi.org/10.1016/S0040-6090(94)06494-6>.
* Livingston and Chalmers (1957), N factor:
  <https://doi.org/10.1016/0001-6160(57)90044-5>.
* Mercier and El Gharoussi, KAMM:
  <https://doi.org/10.1016/j.msea.2026.151351>.
* Johnson, *Contact Mechanics* (1985), Hertz spherical contact.
* Weibull (1951), statistical distribution for strength.
* Luster and Morris (1995), slip compatibility:
  <https://doi.org/10.1007/BF02670762>.
* NIMS <https://github.com/DavidMercier/NIMS>,
  PopIn <https://github.com/DavidMercier/PopIn>,
  STABiX <https://github.com/stabix/stabix>, and
  TriDiMap <https://github.com/DavidMercier/TriDiMap>.

The implementation here is independently written rather than copied from the
toolboxes. Their repositories include different licenses and third-party
components; assess compatibility and required notices before incorporating
their source code into this project.
