"""Launch the Streamlit workbench without importing UI code in bare mode."""

import sys
from pathlib import Path


def main() -> None:
    from streamlit.web import cli

    script = Path(__file__).with_name("streamlit_app.py")
    sys.argv = ["streamlit", "run", str(script.resolve()),
                "--server.address=127.0.0.1", "--browser.gatherUsageStats=false", *sys.argv[1:]]
    raise SystemExit(cli.main())
