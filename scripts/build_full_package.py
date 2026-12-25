#!/usr/bin/env python3
"""Build ``geckopy-<version>-full.zip``: the package with the BRENDA files that it downloads on first use.

    python scripts/build_full_package.py dist/geckopy-4.0.0* --out full

The ZIP holds the given distribution files (wheel and source archive) and a cache folder with every BRENDA
file in the registry of the installed geckopy. Each download is checked against the SHA256 of its registry
entry. The Python dependencies are not included.
"""

import argparse
import os
import shutil
import tempfile
from pathlib import Path

import geckopy
from geckopy.databases import brenda_asset

README = """\
geckopy {version}, full package
https://github.com/CompMetEng/geckopy

Contents
  - geckopy-{version}-py3-none-any.whl: the Python package
  - geckopy-{version}.tar.gz: its source code
  - cache/raven_toolbox: the BRENDA files (BRENDA 2026.1, https://www.brenda-enzymes.org, CC BY 4.0), in
    the cache folder of raven-toolbox

Installation
  1. Install the wheel with pip. The Python dependencies, for example cobra and raven-toolbox, are not in
     this package; pip downloads them unless they are installed already.
  2. Copy the folder cache/raven_toolbox to the folder .cache in your home folder, on every platform. When
     the environment variable XDG_CACHE_HOME is set, copy it to that folder instead.

geckopy then finds these files and does not download them.

Documentation: https://gecko-docs.readthedocs.io
"""


def fill_cache(cache_home: Path) -> None:
    """Download and decompress every BRENDA file of the registry into the cache under ``cache_home``."""
    os.environ["XDG_CACHE_HOME"] = str(cache_home)
    names = brenda_asset._REGISTRY["brenda"]["files"]
    brenda_asset.fetch_brenda_asset([name.removesuffix(".gz") for name in names])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("dist", type=Path, nargs="+", help="the wheel and the source archive")
    parser.add_argument("--out", type=Path, default=Path("."), help="folder for the ZIP (default: this folder)")
    args = parser.parse_args()

    version = geckopy.__version__
    names = {f"geckopy-{version}-py3-none-any.whl", f"geckopy-{version}.tar.gz"}
    if {path.name for path in args.dist} != names:
        parser.error(f"geckopy {version} is installed, so the files must be {' and '.join(sorted(names))}")

    name = f"geckopy-{version}-full"
    args.out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out) as tmp:
        root = Path(tmp) / name
        root.mkdir()
        for path in args.dist:
            shutil.copy(path, root)
        (root / "README.txt").write_text(README.format(version=version), encoding="utf-8")
        fill_cache(root / "cache")
        archive = shutil.make_archive(str(args.out / name), "zip", tmp, name)
    print(f"{archive}: {Path(archive).stat().st_size / 1e6:.0f} MB")


if __name__ == "__main__":
    main()
