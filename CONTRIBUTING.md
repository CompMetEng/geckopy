# Contributing to geckopy

The user documentation is on [gecko-docs](https://github.com/CompMetEng/gecko-docs), which covers this package and GECKO (MATLAB). Its API reference is generated from the docstrings of this package.

## Development setup

```bash
pip install "raven-toolbox @ git+https://github.com/CompMetEng/raven-toolbox@develop"
pip install -e ".[dev]"
ruff check src tests
pytest -q
```

Pull requests go to `develop`.

## Make a new release

Every pull request to `develop` that users notice adds an entry to the section `## Unreleased` at the top of `CHANGELOG.md`, and adds that section when it is missing. The section becomes the text of the next release.

1. Start the workflow [Prepare release](https://github.com/CompMetEng/geckopy/actions/workflows/prepare-release.yml) with the version, for example `4.1.0`. It creates the branch `release/<version>` from `develop`, sets `version` in `pyproject.toml` and names the section `Unreleased` after the version, with the date. Open the pull request to `develop` with the link in the run summary, check it and merge it. `python scripts/prepare_release.py <version>` makes the same changes in a checkout.
2. Open a pull request from `develop` to `main` and merge it with *Create a merge commit*.
3. Tag the merge commit `v<version>`, for example `v4.0.0`, and push the tag. The workflow [Release](https://github.com/CompMetEng/geckopy/actions/workflows/release.yml) then builds the package, publishes it on PyPI and creates the GitHub release. It stops when the tag and the version differ, or when the changelog has no section for the version. It can be started by hand for an existing tag.
4. The same workflow attaches the full package (geckopy with the BRENDA files) to the release and, except for a pre-release, makes a new version of the Zenodo record. The repository variable `ZENODO_RECORD` holds the number of the record; without it, nothing is uploaded. The upload runs the workflow [zenodo.yml](https://github.com/CompMetEng/RAVEN/blob/main/.github/workflows/zenodo.yml) on the `main` branch of RAVEN.
