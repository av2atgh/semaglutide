#!/usr/bin/env python3
"""Report (and, with --get, download) the natural-product libraries.

The library files are large and externally owned, so they are not versioned in
this repo; data/libraries/ is gitignored. Landing pages are listed rather than
direct links where the provider requires a form or gives versioned DOIs, so
that the downloaded release is always recorded by hand in
data/libraries/PROVENANCE.md.
"""

import os
import sys
import urllib.request

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from semaglutide.library import SOURCES

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.join(ROOT, "data", "libraries")

DIRECT = {
    # name: (direct file url, filename) -- only providers that serve a plain file
}


def main(argv):
    os.makedirs(OUT, exist_ok=True)
    print("natural-product libraries\n")
    for name, (url, note) in SOURCES.items():
        have = [f for f in os.listdir(OUT) if f.startswith(name)]
        print(f"  {name:10s} {note}\n{'':13s}{url}\n{'':13s}local: {have or '-'}")
    if "--get" in argv:
        for name, (url, fn) in DIRECT.items():
            path = os.path.join(OUT, fn)
            if os.path.exists(path):
                print("have", path)
                continue
            print("fetching", url)
            urllib.request.urlretrieve(url, path)
    else:
        print("\nno direct downloads are wired up: fetch a release by hand, drop the "
              "SMILES/CSV file in data/libraries/, and record the version in "
              "data/libraries/PROVENANCE.md. Any file with a smiles column, or one "
              "SMILES per line, is accepted by library.load_filtered().")


if __name__ == "__main__":
    main(sys.argv[1:])
