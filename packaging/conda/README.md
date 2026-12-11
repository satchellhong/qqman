# Official TENSAXIS Conda distribution

These recipes build the exact published qqman 1.1.3 and 2.0.3 PyPI source distributions, verified by SHA-256. They do not change the Python package version, implementation, dependencies, license, or DOI.

- Build number: 0; noarch Python.
- Source: public PyPI sdist, pinned hashes and corresponding immutable Git commits in releases.json.
- Tests: original regression suites in a Conda test environment and installed-package checks on Linux, macOS and Windows, including representative minimum/new Python environments.
- Publication: the first authorized push runs the gated publish job after every build/install test succeeds; subsequent publications require manual dispatch from master. The publish job targets the tensaxis organization and uses the GitHub Actions secret ANACONDA_ORG_TOKEN. The token must authorize writes to that organization. No credentials are stored in these recipes. No force overwrite is allowed.
- Public package: https://anaconda.org/tensaxis/qqman (after publication).
- Project archive: https://doi.org/10.5281/zenodo.25078518.

After publication, install with:

    conda install --override-channels -c tensaxis -c conda-forge tensaxis::qqman

For the maintained 1.x series:

    conda install --override-channels -c tensaxis -c conda-forge tensaxis::qqman=1.1.3

This is an additional distribution of the existing software, not a new PyPI release.
