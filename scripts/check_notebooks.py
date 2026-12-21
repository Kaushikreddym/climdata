"""Static checks for the example notebooks (run in CI, no data or credentials).

Every notebook must:
  * be valid nbformat 4 with no saved outputs or execution counts;
  * contain no local or HPC paths;
  * tag each code cell that uses credentials with both ``requires-credentials``
    (documents it) and ``nbval-skip`` (CI skips it, visibly).

Usage: python scripts/check_notebooks.py docs/examples tests/notebooks
"""

import re
import sys
from pathlib import Path

import nbformat

CRED_TAGS = {"requires-credentials", "nbval-skip"}
# Cell source that only runs with an account or key.
CRED_USE = re.compile(
    r"dataset=mswx|google_service_account|build_client\(|ClimateAssistant\(|"
    r"MSWXmirror\(|cdsapi|ERA5Mirror\(",
    re.IGNORECASE,
)
LOCAL_PATH = re.compile(r"/beegfs|/data01|/home/\w|/Users/\w|[A-Z]:\\\\Users")


def check(path):
    errors = []
    nb = nbformat.read(path, as_version=4)
    nbformat.validate(nb)
    for i, cell in enumerate(nb.cells):
        where = f"{path}: cell {i}"
        if LOCAL_PATH.search(cell.source):
            errors.append(f"{where}: local path")
        if cell.cell_type != "code":
            continue
        if cell.get("outputs") or cell.get("execution_count"):
            errors.append(f"{where}: saved output; clear it before committing")
        tags = set(cell.metadata.get("tags", []))
        if CRED_USE.search(cell.source) and not CRED_TAGS <= tags:
            errors.append(f"{where}: uses credentials but lacks tags {sorted(CRED_TAGS - tags)}")
    return errors


def main(dirs):
    notebooks = sorted(p for d in dirs for p in Path(d).rglob("*.ipynb")
                       if ".ipynb_checkpoints" not in p.parts)
    errors = [e for nb in notebooks for e in check(nb)]
    for nb in notebooks:
        n = sum("requires-credentials" in c.metadata.get("tags", [])
                for c in nbformat.read(nb, as_version=4).cells)
        print(f"{nb}: {'credentialed cells: %d (tag-checked, not executed)' % n if n else 'no credentials'}")
    print("\n".join(errors) or f"OK: {len(notebooks)} notebooks")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or ["docs/examples", "tests/notebooks"]))
