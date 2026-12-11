"""Entry point for climdata_gui.

Run from the ``climdata_gui`` directory:

    python main.py
"""

from __future__ import annotations

import os
import sys

# A windowed (console-less) build starts with sys.stdout/sys.stderr = None, in
# the app and in every worker process it spawns. print() tolerates that, but
# library code calling sys.stdout.flush() (ISIMIP3BASD's BCSD workers) raises.
# Module level, so worker processes get it too before freeze_support() runs.
for _name in ("stdout", "stderr"):
    if getattr(sys, _name) is None:
        setattr(sys, _name, open(os.devnull, "w", encoding="utf-8"))


def _ensure_on_path() -> None:
    """Make sibling packages (gui/, backend/, ...) importable when launched
    via ``python main.py`` from inside ``climdata_gui``."""
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)


def main() -> int:
    _ensure_on_path()

    # Before anything can open an HTTPS connection: a frozen build's OpenSSL
    # looks for CA certificates where it was built, not where it now runs.
    from utils.certs import configure_ca_bundle
    configure_ca_bundle()

    # Local, git-ignored secrets (SAIA_API_KEY for the Assistant tab).
    from utils.secrets import load_local_env
    load_local_env()

    # Headless check of the packaged backend: climdata_gui --self-test REPORT
    if "--self-test" in sys.argv:
        i = sys.argv.index("--self-test")
        report = sys.argv[i + 1] if len(sys.argv) > i + 1 else "climdata_selftest.txt"
        from utils.selftest import run as run_self_test
        return run_self_test(os.path.abspath(report))

    from app import create_app
    from gui.main_window import MainWindow

    app = create_app(sys.argv)
    window = MainWindow()
    window.show()
    return app.exec()


if __name__ == "__main__":
    # A frozen Windows build starts worker processes (BCSD's process pool,
    # Dask's LocalCluster) by re-running this exe: without this each worker
    # would open another dashboard instead of running its task.
    import multiprocessing
    multiprocessing.freeze_support()
    sys.exit(main())
