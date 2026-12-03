Local map-analysis web app
==========================

The optional web app provides a browser interface and JSON REST API over the
existing ``indy`` analysis functions. From the project directory, install and
start it with::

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
