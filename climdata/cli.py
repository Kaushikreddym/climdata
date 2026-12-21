"""Command-line entry point: ``climdata key=value ...``.

Every argument is a Hydra override, exactly as accepted by
:class:`climdata.ClimData`. The command extracts the configured dataset,
computes ``index`` when one is set, and writes the result to CSV::

    climdata dataset=mswx lat=52.5 lon=13.4 \\
        time_range.start_date=2000-01-01 time_range.end_date=2000-12-31 \\
        variables=[tas] data_dir=./data
"""

from __future__ import annotations

import sys
from typing import List, Optional

USAGE = """\
usage: climdata [-h] [--version] OVERRIDE [OVERRIDE ...]

Extract climate data with climdata and write it to CSV.

Each OVERRIDE is a Hydra override of the form key=value, for example:
  climdata dataset=mswx lat=52.5 lon=13.4 \\
      time_range.start_date=2000-01-01 time_range.end_date=2000-12-31 \\
      variables=[tas] data_dir=./data

If the configuration sets `index`, that index is computed before writing.

options:
  -h, --help     show this message and exit
  --version      print the climdata version and exit
"""


def run(argv: Optional[List[str]] = None) -> int:
    """Run the CLI with ``argv`` (defaults to ``sys.argv[1:]``)."""
    args = sys.argv[1:] if argv is None else list(argv)

    if not args or args[0] in ("-h", "--help"):
        print(USAGE, end="")
        return 0 if args else 2
    if args[0] == "--version":
        from climdata import __version__

        print(f"climdata {__version__}")
        return 0

    from climdata import ClimData

    extractor = ClimData(overrides=args)
    ds = extractor.extract()
    if extractor.cfg.get("index"):
        ds = extractor.calc_index(ds)
    df = extractor.to_dataframe(ds)
    extractor.to_csv(df)
    return 0


if __name__ == "__main__":
    sys.exit(run())
