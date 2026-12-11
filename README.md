# qqman for Python

[![TENSAXIS](https://img.shields.io/badge/TENSAXIS-tensaxis.com-183349)](https://tensaxis.com/) [![Zenodo (all versions)](https://zenodo.org/badge/DOI/10.5281/zenodo.25078518.svg)](https://doi.org/10.5281/zenodo.25078518)

An open-source research software project maintained under the [TENSAXIS](https://tensaxis.com/) brand. Original developer: Seokchol Hong. Existing contributor attribution and MIT licensing are preserved.

[![PyPI](https://img.shields.io/badge/PyPI-qqman-blue)](https://pypi.org/project/qqman/) [![Documentation](https://img.shields.io/badge/docs-1.1.3-green)](https://pypi.org/project/qqman/1.1.3/) ![Python](https://img.shields.io/badge/python-3.8%2B-blue) ![License](https://img.shields.io/badge/license-MIT-green)

A lightweight Python library for visualizing genome-wide association study (GWAS) results with Manhattan and quantile–quantile (QQ) plots. Accepts PLINK-style whitespace-delimited association files and pandas DataFrames; QQ plots also accept Series, NumPy arrays, and lists. Inspired by the [R qqman package](https://github.com/stephenturner/qqman).

**This documentation describes qqman 1.1.3 (the 1.x maintenance series).** This citation-only patch adds the permanent Zenodo project identifier and preserves the TENSAXIS branding, Python source, public API, rank-based Manhattan layout and dependency requirements of 1.1.2. The separate 2.x series provides BP-based coordinates and explicit probability representations and zero policies; these features are not available in 1.x.

## Choose the version for your workflow

| Version | Intended use |
| --- | --- |
| `1.1.0` and earlier | Reproduce an existing analysis with the original package version. |
| `1.1.3` / `1.x` | Maintain the existing API and rank-based layout, with corrected plotting and input-handling bugs and pandas 3 compatibility. |
| `2.x` | Current major series with BP layout and explicit probability handling. Consult the [migration guide](https://github.com/satchellhong/qqman/blob/master/docs/MIGRATION_2.md). |

To reproduce this documented release exactly:

```bash
python -m pip install qqman==1.1.3
```

To allow future maintenance updates without automatically installing a major revision:

```bash
python -m pip install 'qqman>=1.1.1,<2'
```

On Windows Command Prompt, use double quotes around the version constraint. For an established analysis, keep the exact qqman and dependency versions in your environment or lock file. Installing a new release does not modify already-installed environments; the bug fixes below can nevertheless change results when you deliberately upgrade.

## Installation and compatibility

```bash
python -m pip install qqman
```

The unpinned command installs the newest compatible PyPI release, which is the 2.x series if compatible with your environment. To use the API documented here, prefer the version constraints above.

| Dependency | Supported requirement in 1.1.3 |
| --- | --- |
| Python | >=3.8 |
| NumPy | >=1.23.5, <3 |
| pandas | >=1.5.3, <4 |
| Matplotlib | >=3.7, <4 |

Python 3.8–3.14 and representative dependency combinations are tested in CI; pandas 3 requires a sufficiently recent Python version. Existing 1.1.0 upgrade and downgrade paths were tested for 1.1.1; the citation patch checks the 1.1.2 baseline against 1.1.3 on Linux, macOS and Windows. See [validation runs](https://github.com/satchellhong/qqman/actions/workflows/validation.yml). These checks cover representative environments, not every possible dependency combination.

## Quick start

The following example is self-contained and uses synthetic data, not real association results.

```python
import pandas as pd
from qqman import qqman

df = pd.DataFrame({
    'CHR': [1, 1, 1, 2, 2, 2],
    'BP': [100, 200, 10000, 100, 800, 2000],
    'SNP': ['rs1', 'rs2', 'rs3', 'rs4', 'rs5', 'rs6'],
    'P': [0.42, 1e-6, 0.02, 0.8, 1e-9, 1.0],
})

qqman.manhattan(df, out='manhattan.png')
qqman.qqplot(df, out='qqplot.png')

# PLINK-style whitespace-delimited input is also supported.
df.to_csv('example.assoc', sep=' ', index=False)
qqman.manhattan('example.assoc', out='manhattan-from-file.png')
```

## Scientific interpretation in 1.x

### Manhattan plot: rank-based x-axis

Each marker is positioned in chromosome and numeric BP order, with equal spacing between consecutive markers within a chromosome. The `BP` column determines **order**, not physical horizontal distance. Two markers separated by 100 bp and two markers separated by 1 Mb may therefore appear equally spaced. This is the historical Python qqman layout, not the physical BP layout of R qqman.

Use it to visualize the association signal distribution by chromosome and variant order. Do not interpret its horizontal distances as physical base-pair distances or linkage disequilibrium (LD) block widths. LD must be estimated separately from suitable genotype data or an LD reference.

The y-axis is `-log10(P)`. Default reference lines correspond to P = 1e-5 (suggestive) and P = 5e-8 (conventional genome-wide threshold). These defaults are not universally appropriate for every study; specify study-appropriate thresholds in negative-log10 units or disable them.

![Historical rank-based Manhattan plot example](https://raw.githubusercontent.com/satchellhong/qqman/ed654cde2105c52a57b48b0adc33227567ad1317/static/images/Manhattan.png)

*Illustrative example from the earlier 1.x series.*

### QQ plot: expected versus observed significance

The observed coordinates are `-log10` of sorted valid p-values. Expected probabilities follow the [R ppoints convention](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ppoints.html): `(i - a) / (n + 1 - 2*a)` for `i = 1, ..., n`, with `a = 3/8` for `n <= 10` and `a = 1/2` otherwise. The expected coordinates are their negative base-10 logarithms; the diagonal is the identity line.

This is a diagnostic visualization, not a formal test of population stratification or a substitute for the underlying GWAS model. Departures from the diagonal may have multiple causes.

![Historical QQ plot example](https://raw.githubusercontent.com/satchellhong/qqman/ed654cde2105c52a57b48b0adc33227567ad1317/static/images/QQplot.png)

*Illustrative example from the earlier 1.x series.*

### P-value precision and zero values

Both functions accept **raw p-values**, not precomputed `-log10(P)` values. The valid plotted domain is finite `0 < P <= 1`. In 1.1.3 (unchanged from 1.1.2 and 1.1.1):

- `P = 1` is valid and maps to zero; QQ plots now include it in the sample size.
- Positive representable binary64 p-values are log-transformed without arbitrary clipping.
- `P = 0`, negative values, values above one, missing values and infinities are reported and omitted from plotting. Manhattan plots preserve their marker positions; QQ plots recompute expected quantiles using the remaining values.
- If no valid p-values remain, the function raises an error. Non-numeric or complex inputs are rejected.

A stored zero may represent numerical underflow, not absence of association. **Omitting such markers can hide the most significant associations and affect QQ interpretation.** Use original representable positive p-values when available. If the analysis supplies only `-log10(P)` or values below binary64 representability, do not treat them as raw p-values in this version. Explicit log-space and censored-value support is provided in the separate 2.x series; 1.x does not reconstruct a lost p-value.

## API reference

Use `from qqman import qqman`. Both functions draw into `ax` when supplied, create an internal figure otherwise, and return `None`. At least one of `ax`, `out`, and `show` must be specified. Saving occurs before showing; a caller-supplied figure is not closed.

### `qqman.manhattan(assoc, ...)`

| Parameter | Default | Meaning |
| --- | --- | --- |
| `assoc` | required | A whitespace-delimited file path (string) or pandas DataFrame. |
| `col_chr`, `col_bp`, `col_p` | `CHR`, `BP`, `P` | Required input columns. Chromosome labels may be numeric or strings; categorical order is preserved. Positions must be finite, real and nonnegative. |
| `col_snp` | `SNP` | Optional variant identifier; a missing column generates a warning. |
| `gap` | `10` | Inter-chromosome spacing in the rank layout, scaled by marker count; not a BP distance. |
| `cmap` | `False` | Matplotlib Colormap instance; default uses Greys_r. |
| `cmap_var` | `2` | Positive color sampling parameter or nonempty list of colors. |
| `point_size` | `8` | Marker size passed to Matplotlib scatter. |
| `suggestiveline` | `5` | Suggestive reference line in `-log10(P)` units; `False` disables it. |
| `genomewideline` | `-log10(5e-8)` | Genome-wide reference line in `-log10(P)` units; `False` disables it. |
| `**kwargs` | — | Additional Matplotlib scatter arguments; do not duplicate the internally supplied `marker`, `s`, or `color`. |

### `qqman.qqplot(assoc, ...)`

| Parameter | Default | Meaning |
| --- | --- | --- |
| `assoc` | required | A whitespace-delimited file path (string), pandas DataFrame/Series, one-dimensional NumPy array, or list of raw p-values. |
| `col_p` | `P` | P-value column for file/DataFrame input. |
| `**kwargs` | — | Matplotlib scatter arguments, e.g. `s=5`, `color='blue'`. |

### Shared options

| Parameter | Default | Meaning |
| --- | --- | --- |
| `out` | `False` | Output filename/path-like object. Format is inferred from the extension (e.g. PNG, SVG, PDF); without an extension, PNG is used. |
| `show` | `False` | Show the plot when a GUI backend is available. |
| `ax` | `False` | An existing Matplotlib Axes. |
| `title` | `False` | Plot title. |
| `xtick_size`, `ytick_size` | `10`, `10` | Tick-label font sizes. |
| `xrotation`, `yrotation` | `0`, `0` | Tick-label rotation in degrees. |
| `label_size`, `title_size` | `15`, `20` | Axis-label and title font sizes. |

### Compose plots with Matplotlib

```python
import matplotlib.pyplot as plt
import pandas as pd
from qqman import qqman

df = pd.DataFrame({
    'CHR': ['1', '2', '10', 'X'],
    'BP': [100, 150, 200, 1000],
    'SNP': ['rs1', 'rs2', 'rs3', 'rs4'],
    'P': [0.5, 1e-8, 0.01, 0.3],
})
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
qqman.manhattan(df, ax=axes[0], cmap_var=['#4c78a8', '#999999'])
qqman.qqplot(df['P'], ax=axes[1], color='black', s=10)
fig.tight_layout()
fig.savefig('combined.svg')
plt.close(fig)
```

## What changed in 1.1.3?

- Added the fixed [Zenodo project DOI](https://doi.org/10.5281/zenodo.25078518) to README, package metadata, and citation metadata. This identifies the project across all versions, not the specific release. No changes to scientific implementation or API.

## Changes previously introduced in 1.1.2

- TENSAXIS branding, project homepage, citation metadata, and updated version guidance only. Scientific implementation and API are unchanged from 1.1.1.

## Changes previously introduced in 1.1.1

- Compatibility with pandas 3 while retaining the previous minimum Python and core dependency requirements.
- Natural numeric chromosome ordering (including numeric strings and `chr` prefixes), preserving explicit categorical ordering.
- Correct valid `P=1` handling, clearer invalid-input diagnostics, and no arbitrary replacement of zero p-values.
- Fixed figure ownership and output format detection, small-chromosome spacing, custom scatter colors and several data/coordinate handling defects.
- Existing public signatures, import path, and the historical rank-based x-axis remain unchanged.

Bug fixes intentionally affect previously incorrect output, including plots with numeric chromosome strings, small chromosome groups, or `P=1` in QQ plots. See the [changelog](https://github.com/satchellhong/qqman/blob/maintenance/v1.1.3/CHANGELOG.md) and [release history](https://pypi.org/project/qqman/#history).

## Reproducibility, citation and support

Record the qqman version, Python/dependency versions, input p-value representation and any custom thresholds in your analysis. If you use 1.x figures in a report, state that the Manhattan layout is rank-based. For attribution, cite **Seokchol Hong, qqman for Python, version 1.1.3**, with the [version-specific PyPI release](https://pypi.org/project/qqman/1.1.3/) and its own version DOI when archived. The [Zenodo project DOI](https://doi.org/10.5281/zenodo.25078518) is the permanent all-versions link. Use it to discover archived releases; for reproducible research cite the actual version's DOI, not the project DOI as if it were a version DOI. R qqman is a methodological and inspiration reference, not a substitute for citing this Python version.

Report reproducible problems on the [GitHub issue tracker](https://github.com/satchellhong/qqman/issues), including your installed version, dependency versions and a minimal non-sensitive example. Please do not post private genomic or patient data.

## Credits and license

Author: [Seokchol Hong](https://github.com/satchellhong). Maintained under [TENSAXIS](https://tensaxis.com/). Thanks to Michael Denyer for the original maintenance contributions in [PR #4](https://github.com/satchellhong/qqman/pull/4) and [PR #5](https://github.com/satchellhong/qqman/pull/5), and to the other contributors. Distributed under the [MIT license](https://github.com/satchellhong/qqman/blob/master/LICENSE).


Reference: Turner, S. D. (2018). *qqman: an R package for visualizing GWAS results using Q-Q and manhattan plots*. Journal of Open Source Software, 3(25), 731. https://doi.org/10.21105/joss.00731. The Python implementation originated independently in 2020, inspired by the earlier R project. No upstream endorsement or new statistical method is claimed.
