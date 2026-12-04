indy documentation
==================

``indy`` is a Python library for indentation and microstructure analysis,
inspired by NIMS, PopIn, STABiX and TriDiMap. It is a partial implementation,
not a complete port of the MATLAB toolboxes.

Version 0.2.0 is available on
`PyPI <https://pypi.org/project/indy-indentation/0.2.0/>`_.
Install the Streamlit workbench without a source checkout::

    python -m pip install "indy-indentation[streamlit]"
    indy-ui

Open ``http://127.0.0.1:8501``. For the library alone, use
``python -m pip install indy-indentation``. See :doc:`installation` for
source and wheel installation and maintainer publishing instructions.
On Windows, if ``indy-ui`` is not recognized, see the
:ref:`Windows launcher instructions <windows-launcher>`.

.. toctree::
   :maxdepth: 2
   :caption: Contents

   Installation and publishing <installation>
   Toolbox integration <integration>
   Streamlit web app <webapp>
   Reference datasets <reference_datasets>
   Notebook coverage <notebook_coverage>
