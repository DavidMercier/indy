Installation and publishing
===========================

``indy-indentation`` is the distribution name; ``indy`` is the Python import
name. Python 3.10 or newer is required. Streamlit is the interactive web
interface; it is optional for users who only need the scientific library.

Version 0.2.0 is published on
`PyPI <https://pypi.org/project/indy-indentation/0.2.0/>`_.

Install from PyPI
-----------------

Install the workbench into your active Python environment::

    python -m pip install "indy-indentation[streamlit]"
    indy-ui

For the library alone::

    python -m pip install indy-indentation

No source checkout is required. To install exactly this release, use
``python -m pip install "indy-indentation[streamlit]==0.2.0"``.
Open ``http://127.0.0.1:8501`` after launching the workbench.

Install from source
-------------------

In a downloaded or cloned checkout::

    python -m pip install ".[streamlit]"
    indy-ui

For the library alone, use ``python -m pip install .``. Developers can use
``python -m pip install -e ".[streamlit]"`` so source edits take effect without
reinstalling. Normal users do not need an editable install.

Install a downloaded wheel
--------------------------

Download the wheel attached to a GitHub Release or supplied by a maintainer.
From the directory containing the downloaded file::

    python -m pip install ".\indy_indentation-0.2.0-py3-none-any.whl[streamlit]"
    indy-ui

Replace the filename when installing another release. Pip installs the
declared dependencies; no source checkout or sibling toolbox is needed.
Omit ``[streamlit]`` to install only the library. The theme, welcome
illustration and synthetic reference datasets are included in the package.

Open ``http://127.0.0.1:8501``. In PowerShell, use a second terminal::

    Start-Process "http://127.0.0.1:8501"

After installation, ``indy-ui`` can be launched from any directory when its
Scripts directory is on ``PATH``. See :ref:`windows-launcher` if Windows
does not recognize the command, and :doc:`webapp` for formats, port selection
and scientific limitations.

Understanding package information
---------------------------------

Use the same Python command that installed the package to inspect it. For
example, if you installed with ``py -m pip``, run::

    py -m pip show indy-indentation

In version 0.2.0, some fields in this output may be blank:

* **Home-page:** the package supplies named Documentation, Source and Issues
  URLs instead of the older Home-page field. See the
  `PyPI project page <https://pypi.org/project/indy-indentation/>`_.
* **Author-email:** no email address was supplied in the package metadata.
* **License:** a blank field does not mean there is no license. The distribution
  includes the project's `LICENSE file
  <https://github.com/DavidMercier/indy/blob/main/LICENSE>`_, which contains
  GNU General Public License version 2.

These blanks do not prevent installation. Updating the metadata displayed by
``pip show`` for a published package requires a new release.

.. _windows-launcher:

Windows launcher
----------------

The ``indy-ui`` command is installed as ``indy-ui.exe`` in a Python
``Scripts`` directory. If Windows says the command is not recognized, the
directory may not be on ``PATH``. First check that the package is installed
for the Python command you used to install it::

    py -m pip show indy-indentation

In **PowerShell**, copy and run these commands to find the launcher for your
own Python installation::

    $indyScripts = py -c "import sysconfig; print(sysconfig.get_path('scripts'))"
    $indyLauncher = Join-Path $indyScripts "indy-ui.exe"
    $indyLauncher
    Test-Path -LiteralPath $indyLauncher

The output shows the actual path and then ``True`` if the executable exists.
The path depends on your Python installation or virtual environment; do not
copy a path belonging to another user.

If the result is ``True``, launch it in the **same PowerShell window**::

    & $indyLauncher

If the result is ``False``, a per-user installation may instead use the user
base. Check that location with::

    $indyUserBase = py -c "import site; print(site.getuserbase())"
    $indyLauncher = Join-Path $indyUserBase "Scripts\indy-ui.exe"
    $indyLauncher
    Test-Path -LiteralPath $indyLauncher

If this second check prints ``True``, launch it in the same window with
``& $indyLauncher``.

If neither file exists, verify the selected Python and reinstall using
``py -m pip install "indy-indentation[streamlit]"``. Use ``python`` instead
of ``py`` in these commands if that is how you installed the package.

The variable is specific to the current PowerShell window; repeat the commands
in a new window. To run ``indy-ui`` by name instead, add the directory
containing the executable to your user ``PATH`` through Windows Environment
Variables, then close and reopen the terminal. ``python -m indy-ui`` is not a
valid launch command.

Build downloadable distributions
--------------------------------

For maintainers, use a separate release environment so publishing-tool
dependencies do not affect your development or documentation environment.
From the project root, create and activate it in PowerShell::

    python -m venv .release-venv
    .\.release-venv\Scripts\Activate.ps1

Then install the app and publishing tools, test, build and check the archives::

    python -m pip install ".[streamlit]" build twine
    python -m unittest discover -s tests
    python -m build
    python -m twine check dist\indy_indentation-0.2.0-py3-none-any.whl dist\indy_indentation-0.2.0.tar.gz

``python -m build`` creates two files in ``dist``:

* ``indy_indentation-0.2.0-py3-none-any.whl``: the ready-to-install package.
* ``indy_indentation-0.2.0.tar.gz``: the source distribution, including
  documentation, tests and example scripts.

The wheel contains Python code rather than platform-specific compiled
extensions. Its dependencies still need wheels compatible with the user's
Python version and operating system.

Before sharing, install the wheel into a new virtual environment and run the
workbench from outside the checkout::

    python -m venv .package-test
    .\.package-test\Scripts\python.exe -m pip install ".\dist\indy_indentation-0.2.0-py3-none-any.whl[streamlit]"
    .\.package-test\Scripts\indy-ui.exe

Check all four workflows with the bundled synthetic data. Review the included
project ``LICENSE`` and artwork ``NOTICE.txt`` before public distribution.
Do not include measured private datasets or credentials.

To share downloadable archives on
`GitHub Releases <https://github.com/DavidMercier/indy/releases>`_, attach
both files to a release. When Trusted Publishing is configured, publishing
that release also triggers a PyPI upload as described below.

Publish automatically with GitHub Actions
-----------------------------------------

The ``python-publish.yml`` workflow publishes a new release through
`PyPI Trusted Publishing <https://docs.pypi.org/trusted-publishers/>`_,
without storing an API token in GitHub.

In the `PyPI publishing settings
<https://pypi.org/manage/project/indy-indentation/settings/publishing/>`_,
add a GitHub Actions trusted publisher with these values:

* **Owner:** ``DavidMercier``
* **Repository:** ``indy``
* **Workflow name:** ``python-publish.yml`` (the filename only)
* **Environment name:** ``pypi``

In GitHub, configure the ``pypi`` environment under the repository's
**Settings > Environments**. You can restrict deployment branches or tags
and require approval where supported. The PyPI environment name must match
the GitHub environment exactly.

Commit and push ``.github/workflows/python-publish.yml`` before publishing.
For each release, update ``project.version`` in ``pyproject.toml`` to a new,
unpublished version, commit the changes, and create a GitHub release with a
matching tag, such as ``v0.2.1`` for version ``0.2.1``. Publishing the GitHub
release triggers the workflow: it checks the tag, builds the distributions
and uploads them to PyPI. Review its result under GitHub **Actions**.

To publish an existing release that was created before the workflow existed,
open **Actions > Upload Python Package > Run workflow** on GitHub. Select
the default branch for the workflow, enter the existing release tag (for
example ``v0.3.0``), and select **Run workflow**. The build checks out that
tag, not the current branch, and verifies that the tag matches the package
version. Check the run result before installing.

The existing version 0.2.0 cannot be uploaded again. Merely pushing commits,
creating a draft release or creating a tag does not publish a package.

Publish on PyPI
---------------

Version 0.2.0 has already been published and must not be uploaded again.
For a new release, first update ``project.version`` in ``pyproject.toml``,
then test, rebuild and check the new archives as described above.
The upload examples below use 0.2.1 as an example of a future release;
replace the filenames with the version you built.

Create a `PyPI account <https://pypi.org/account/register/>`_, verify your email,
enable two-factor authentication and set up publishing credentials.
An optional rehearsal uses a separate TestPyPI account::

    python -m twine upload --repository testpypi --username __token__ dist\indy_indentation-0.2.1-py3-none-any.whl dist\indy_indentation-0.2.1.tar.gz

Once the release is validated, publish the same checked files to production::

    python -m twine upload --username __token__ dist\indy_indentation-0.2.1-py3-none-any.whl dist\indy_indentation-0.2.1.tar.gz

Paste the API token only at Twine's hidden token/password prompt, then press
Enter. No characters or dots appear while pasting; this is normal.
Do not paste the token at the ordinary shell prompt.
For future uploads, prefer a token scoped to the existing ``indy-indentation``
project. Never put tokens in the repository, documentation or chat.
For automated releases, use the Trusted Publishing workflow described above.
No upload is performed by building the package.

PyPI checks name availability when publishing. For each later release, update
``project.version`` in ``pyproject.toml``, rebuild and use the new filenames.
Published filenames cannot be overwritten, even after deletion. Upload only
the files for the intended version, not stale archives from older builds.

Further guidance:
`Python Packaging User Guide <https://packaging.python.org/en/latest/tutorials/packaging-projects/>`_.
