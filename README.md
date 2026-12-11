# qqman for Python

[![TENSAXIS](https://img.shields.io/badge/TENSAXIS-tensaxis.com-183349)](https://tensaxis.com/) [![Zenodo (all versions)](https://zenodo.org/badge/DOI/10.5281/zenodo.25078518.svg)](https://doi.org/10.5281/zenodo.25078518)

An open-source research software project maintained under the [TENSAXIS](https://tensaxis.com/) brand. Original developer: Seokchol Hong. Existing contributor attribution and MIT licensing are preserved.

[![PyPI stable releases](https://img.shields.io/pypi/v/qqman)](https://pypi.org/project/qqman/) ![Documentation](https://img.shields.io/badge/docs-2.0.3-blue) ![Python](https://img.shields.io/badge/python-3.8%2B-blue) ![License](https://img.shields.io/badge/license-MIT-green)

**Documentation for qqman 2.0.3.** This citation-only patch adds the permanent Zenodo project identifier and preserves TENSAXIS branding, Python source, scientific calculations, public API, and dependency requirements of 2.0.2. Version 2.x changes the default Manhattan plot coordinate system and the handling of raw zero p-values. For historical reproducibility, see the [1.x release history](https://pypi.org/project/qqman/#history) and [1.1.1 documentation](https://github.com/satchellhong/qqman/blob/b1b479e2e93c16a6674b9f10dd8c19b064c91c0b/README.md) or the [1.1.3 maintenance documentation](https://github.com/satchellhong/qqman/blob/maintenance/v1.1.3/README.md).

A lightweight Python package for Manhattan and quantile–quantile (QQ) plots of genome-wide association study (GWAS) summary statistics. Inspired by [R qqman](https://github.com/stephenturner/qqman). The 2.x revision makes genomic spacing and significance representation explicit, including extremely small p-values.

## Plot gallery

![BP-based Manhattan plot from synthetic association results](https://raw.githubusercontent.com/satchellhong/qqman/145a018ed4e2dff4a0d27c4aa14eb9030df627b5/static/images/v2/manhattan-bp.png)

![QQ plot from the same synthetic association results](https://raw.githubusercontent.com/satchellhong/qqman/145a018ed4e2dff4a0d27c4aa14eb9030df627b5/static/images/v2/qqplot.png)

These figures were generated with the released qqman 2.0.0 plotting functions on deterministic synthetic data (not real GWAS results). The calculations are unchanged in 2.0.1, 2.0.2 and 2.0.3. See the [reproducible gallery script](https://github.com/satchellhong/qqman/blob/145a018ed4e2dff4a0d27c4aa14eb9030df627b5/docs/generate_gallery.py) for the input generation, colors and figure sizes.

## Version selection and migration

| Workflow | Import / option | Manhattan x-axis | Raw P=0 |
| --- | --- | --- | --- |
| New 2.x workflow | `from qqman import qqman` | Physical BP spacing (default) | Raises unless an explicit policy is supplied |
| 2.x with old layout | `position_mode='rank'` | Historical SNP rank | Uses the new 2.x significance policy |
| Frozen 1.1.1 compatibility API inside 2.x | `from qqman import legacy as qqman` | Historical SNP rank | Warns and omits zeros |
| Reproduce a published 1.x analysis | Pin the original version, e.g. `qqman==1.1.1` | Depends on the pinned release | Depends on the pinned release |

Install the latest compatible stable version, or pin this documentation's version:

```bash
python -m pip install qqman
python -m pip install qqman==2.0.3
```

To upgrade an existing environment intentionally:

```bash
python -m pip install --upgrade qqman
```

For existing analyses, pin the exact previously used release and its dependencies. To remain on the 1.x maintenance line:

```bash
python -m pip install 'qqman>=1.1.1,<2'
```

On Windows Command Prompt, use double quotes around the requirement. An unpinned `pip install qqman` or `pip install --upgrade qqman` can select a newer major version; existing installed environments are not automatically updated. See the [migration guide](https://github.com/satchellhong/qqman/blob/master/docs/MIGRATION_2.md) before changing an established analysis.

## Requirements

Python >=3.8, NumPy >=1.23.5,<3, pandas >=1.5.3,<4, and Matplotlib >=3.7,<4. The release CI exercises representative Python 3.8–3.14 and dependency combinations plus installed-package upgrade/downgrade checks on Linux, Windows and macOS. pandas 3 requires a sufficiently recent Python version.

## Quick start

The examples below use synthetic data, not real association results.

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

# Read a whitespace-delimited PLINK-style file; paths may also be pathlib.Path.
df.to_csv('example.assoc', sep=' ', index=False)
qqman.manhattan('example.assoc', out='manhattan-from-file.png')
```

## Legacy compatibility: keep the 1.1.1 API

The `qqman.legacy` module contains the frozen 1.1.1 implementation. **Changing the import is sufficient for ordinary existing 1.1.1 calls** to `manhattan()` and `qqplot()`; you do not have to rewrite their arguments. For the closest historical reproducibility, pin the original package and dependencies instead. The legacy module does not guarantee identical rendering across different Matplotlib or other dependency versions.

```python
import pandas as pd
from qqman import legacy as qqman

df = pd.DataFrame({
    'CHR': [1, 1, 2, 2],
    'BP': [100, 10000, 200, 500],
    'SNP': ['a', 'b', 'c', 'd'],
    'P': [0.1, 1e-8, 0.4, 1.0],
})

# Existing 1.1.1 calls are unchanged after switching the import.
qqman.manhattan(df, out='legacy-manhattan.png')
qqman.qqplot(df['P'], out='legacy-qqplot.png')

# Legacy file input uses a string path.
df.to_csv('legacy-example.assoc', sep=' ', index=False)
qqman.manhattan('legacy-example.assoc', out='legacy-file.png')
```

If you want both APIs in one script, use `from qqman import qqman, legacy` and call `legacy.manhattan(...)` or `legacy.qqplot(...)` alongside the new functions.

| Behavior | `qqman.manhattan(..., position_mode='rank')` / v2 QQ | `legacy.manhattan()` / `legacy.qqplot()` |
| --- | --- | --- |
| Historical Manhattan rank layout | Yes | Yes |
| New high-precision raw p-values and precomputed log-p input | Yes | No |
| Raw P=0 | New explicit `zero_policy` | Warns and omits |
| `p_scale`, `zero_policy`, `zero_upper_bound_log10` | Supported | Not supported |
| Legacy `gap=10` default and function signatures | Rank default resolves to 10; v2 signatures differ | Preserved from 1.1.1 |

Legacy input is the raw probability scale and uses the original binary64-based calculation. Do not pass precomputed log-p data to it. Legacy QQ plots omit zero and invalid p-values, which changes the retained sample size and can obscure the most significant tail. The v2 rank option changes the coordinate layout only; it does not revert the entire significance algorithm. To deliberately keep the old omission policy while retaining the v2 API, pass `zero_policy='omit'` to either new plotting function and `position_mode='rank'` to the new Manhattan function. Prefer original p-values or explicit log-p input when available.

## Manhattan coordinates

`position_mode='bp'` is the new default. Within a chromosome, plotted x differences equal input BP differences. Duplicate BP positions share a coordinate. A single chromosome uses original BP coordinates and a numeric BP axis. For multiple chromosomes, the first chromosome uses its original coordinates; each subsequent chromosome starts one base after the preceding plotted maximum (plus an optional `gap` in BP), and the within-chromosome offsets are preserved. The multi-chromosome tick is the median of the plotted marker positions. This follows the coordinate calculation in [R qqman](https://github.com/stephenturner/qqman/blob/ce9ff6ca7aeb928573baa9edbcfe85f2f940db45/R/manhattan.R) when the extra gap is zero. It is not an assertion of identical rendering, complete API parity, or a chromosome-length reference-genome layout.

The layout uses observed positions, not reference chromosome lengths. Across chromosome boundaries the axis is a concatenated plotting coordinate, not a biological distance. The input must use consistent genome assembly coordinates. Chromosomes are sorted numerically where possible, then other labels by name; a supplied pandas categorical order is preserved. String labels are supported and distinct labels are not silently merged. Positions must be real, finite and nonnegative; coordinates that cannot be distinguished at plotting precision are rejected rather than silently collapsed.

`position_mode='rank'` restores equal within-chromosome marker spacing (historical 1.x coordinates). The `gap` default is `None`, resolved to 0 additional BP in BP mode or 10 in rank mode. A supplied gap is interpreted in BP in BP mode and in the old count-scaled rank units in rank mode. Neither plot computes LD or identifies LD block boundaries; use separate genotype-based LD analysis.

![BP-based versus rank-based Manhattan plots of identical unevenly spaced synthetic variants](https://raw.githubusercontent.com/satchellhong/qqman/145a018ed4e2dff4a0d27c4aa14eb9030df627b5/static/images/v2/bp-vs-rank.png)

The same variants are shown in both panels. BP spacing reveals the input coordinate gaps, while rank spacing puts successive markers at equal intervals. The plots are not LD estimates.

The y-axis is `-log10(P)`. The default suggestive and genome-wide reference lines represent P = 1e-5 and 5e-8, respectively. These are conventional defaults, not universal significance thresholds. Pass study-specific thresholds in negative-log10 units or disable a line with `False`.

## Significance representation and precision

| `p_scale` | Meaning | Valid domain |
| --- | --- | --- |
| `'raw'` (default) | Raw probability, transformed once | Finite `0 < P <= 1`; raw zero requires a policy |
| `'neg_log10'` | Already computed negative base-10 log p-value | Finite `value >= 0`; zero is exactly P=1 |

Do not mix these scales in one column. Known log-value column names (`NEG_LOG10_P`, `neg_log_10_p_value`, `MLOG10P`, case-insensitive) require explicit `p_scale='neg_log10'`. Other column names do not imply the scale. Non-finite, missing and out-of-domain numeric values are reported and omitted; nonnumeric or complex inputs raise. If no usable observations remain, plotting raises.

### Extremely small p-values and PLINK 2

PLINK 2 can output text p-values smaller than the smallest positive binary64 float (e.g. `1e-7890`) or output negative-log10 significance directly. qqman reads the selected significance column of an input file as text; a string or `decimal.Decimal` in a DataFrame, Series or list is also accepted. Ordinary numeric data use a vectorized path. The final plotted log coordinate is binary64; the original high-precision value is not first rounded to zero.

```python
from qqman import qqman
qqman.qqplot(['1e-7890', '1.23456e-400', '1e-100', '0.5', '1'],
              out='extreme-qq.png')

import pandas as pd
plink = pd.DataFrame({
    '#CHROM': [1, 1, 2], 'POS': [100, 10000, 200],
    'ID': ['a', 'b', 'c'], 'NEG_LOG10_P': [0, 8, 7890],
})
qqman.manhattan(plink, col_chr='#CHROM', col_bp='POS', col_snp='ID',
                col_p='NEG_LOG10_P', p_scale='neg_log10',
                out='log-manhattan.png')
```

If you load the file yourself, keep the raw significance column as text, e.g. `pd.read_csv(path, sep=r'\s+', dtype={'P': str})`. Python numeric literal `1e-7890` is already zero before qqman sees it; write `'1e-7890'` instead. Values that have already rounded to zero cannot be reconstructed.

For PLINK 2, use `--glm log10` when appropriate and select the intended phenotype/test rows before plotting. A summary-statistics file may contain multiple tests or alleles per variant; qqman visualizes the supplied rows and does not perform association testing or choose the correct model.

### Raw P=0 and censoring

GWAS Catalog requires precision information when a raw p-value is zero. A zero is not enough to infer its true significance. The package never substitutes an arbitrary small probability as an exact observation.

| `zero_policy` | Behavior |
| --- | --- |
| `'raise'` (default) | Stop and explain unknown raw-zero magnitude |
| `'omit'` | Explicitly exclude raw zeros with diagnostics (legacy policy) |
| `'censor'` | Require `zero_upper_bound_log10`, a justified positive finite bound L indicating true P <= 10^(-L); display open triangle at L with a legend explaining the lower bound |

Example with **synthetic** values whose generating procedure is assumed to establish P <= 1e-300 for every stored zero:

```python
from qqman import qqman
qqman.qqplot([0, 0, '1e-12', 0.1, 1],
              zero_policy='censor', zero_upper_bound_log10=300,
              out='censored-qq.png')
```

The number 300 is an example, not a recommended universal default. Determine the bound from source precision or software metadata. Censoring is valid only with raw input; in the negative-log10 scale, zero already means P=1.

![QQ plots showing exact extreme p-values and explicitly censored zero p-values](https://raw.githubusercontent.com/satchellhong/qqman/145a018ed4e2dff4a0d27c4aa14eb9030df627b5/static/images/v2/extreme-and-censored.png)

The left panel uses original text p-values, including `1e-7890`. The right uses an assumed common lower bound on negative-log10 significance of 300; open triangles are bounds, not exact observations. These are synthetic demonstrations, not universal censoring settings.

## QQ plot interpretation

Expected probabilities use the [R ppoints convention](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ppoints.html): `(i-a)/(n+1-2*a)` for i=1,...,n; a=3/8 for n<=10 and a=1/2 otherwise. The observed and expected probabilities are displayed as negative base-10 logarithms with largest log values first and an identity reference line.

With exact observations only, n is the retained valid sample size. With an explicit common censoring bound, censored observations are included in n **only when their placement in the most significant tail is identifiable**: the bound L must be at least the largest exact observed log-p. They occupy the first ranks as lower-bound triangle markers, with no claim of exact magnitude or ordering among censored observations. If the bound is smaller than any exact observed log-p, their ranks are uncertain and QQ plotting raises. Supply original log-p values or explicitly omit those zeros instead. This is a conservative bound visualization, not an estimator of a censored distribution or a formal statistical test.

Filtering or omitting observations changes the interpretation and sample size. Use complete appropriate association results rather than significance-filtered results when interpreting a QQ plot. Deviations may have several causes, not exclusively population stratification.

## API reference

Both `manhattan()` and `qqplot()` draw into supplied `ax`, create an internal figure otherwise, and return `None`. Provide at least one of `ax`, `out` or `show`. Functions save before displaying and do not close caller-owned figures.

### `qqman.manhattan(assoc, ...)`

| Parameter | Default | Meaning |
| --- | --- | --- |
| `assoc` | required | File path (string/PathLike) or pandas DataFrame |
| `position_mode` | `'bp'` | `'bp'` or `'rank'` coordinates (keyword-only) |
| `gap` | `None` | Additional BP gap (defaults to 0), or legacy scaled rank gap (defaults to 10) |
| `col_chr`, `col_bp`, `col_p`, `col_snp` | `CHR`, `BP`, `P`, `SNP` | Input column names; SNP identifier is optional |
| `cmap`, `cmap_var` | `False`, `2` | Matplotlib Colormap instance and positive sampling parameter or nonempty color list |
| `point_size` | `8` | Matplotlib scatter marker size |
| `suggestiveline`, `genomewideline` | `5`, `-log10(5e-8)` | Reference lines in log units; `False` disables |
| `**kwargs` | — | Extra scatter arguments; do not duplicate internally specified marker, size or color |

### `qqman.qqplot(assoc, ...)`

| Parameter | Default | Meaning |
| --- | --- | --- |
| `assoc` | required | File path (string/PathLike), DataFrame/Series, one-dimensional array or list |
| `col_p` | `P` | Significance column for file or DataFrame |
| `**kwargs` | — | Matplotlib scatter arguments, e.g. `s=5`, `color='blue'` |

### Shared controls

| Parameter | Default | Meaning |
| --- | --- | --- |
| `p_scale` | `'raw'` | Explicit significance representation (keyword-only) |
| `zero_policy` | `'raise'` | Raw-zero handling (keyword-only) |
| `zero_upper_bound_log10` | `None` | Required for `censor`, justified log lower bound |
| `out`, `ax`, `show`, `title` | `False` | Output path, caller Axes, GUI display, title |
| `xtick_size`, `ytick_size` | `10`, `10` | Tick label font sizes |
| `xrotation`, `yrotation` | `0`, `0` | Tick rotations |
| `label_size`, `title_size` | `15`, `20` | Axis-label and title font sizes |

Output format follows the extension (e.g. PNG, SVG, PDF); without an extension, PNG is used. Additional scatter styling applies to the regular points; censored markers have a separate fixed shape/legend. Supply per-point styling only with care because plot points are sorted/grouped.

### Combine plots with Matplotlib; compare modes and customize styling

```python
import matplotlib.pyplot as plt
import pandas as pd
from qqman import qqman, legacy
df = pd.DataFrame({'CHR':[1,1,1,2], 'BP':[100,200,10000,100],
                   'SNP':['a','b','c','d'], 'P':[.1,1e-6,.01,.5]})
fig, axes = plt.subplots(1, 2, figsize=(12,5))
qqman.manhattan(df, ax=axes[0], title='BP')
qqman.manhattan(df, ax=axes[1], position_mode='rank', title='Rank')
fig.tight_layout()
fig.savefig('combined.svg')
plt.close(fig)

# The frozen 1.1.1 API and behavior are separately accessible.
legacy.manhattan(df, out='legacy.png')
legacy.qqplot(df, out='legacy-qq.png')
```

A 2 × 2 gallery using the legacy functions, custom colors, optional threshold lines and caller-owned axes:

![Four subplot examples: legacy Manhattan and QQ plots, and customized v2 Manhattan and QQ plots](https://raw.githubusercontent.com/satchellhong/qqman/145a018ed4e2dff4a0d27c4aa14eb9030df627b5/static/images/v2/subplot-gallery.png)

```python
import matplotlib.pyplot as plt
import pandas as pd
from qqman import qqman, legacy

df = pd.DataFrame({
    'CHR': [1, 1, 1, 2, 2],
    'BP': [100, 200, 10000, 100, 300],
    'SNP': ['a', 'b', 'c', 'd', 'e'],
    'P': [0.5, 1e-8, 0.01, 0.3, 1e-6],
})
fig, axes = plt.subplots(2, 2, figsize=(12, 8))
legacy.manhattan(df, ax=axes[0, 0], title='Legacy Manhattan')
legacy.qqplot(df, ax=axes[0, 1], title='Legacy QQ', s=10)
qqman.manhattan(df, ax=axes[1, 0], cmap_var=['#3a7167', '#a5bdb6'],
                suggestiveline=False, genomewideline=False,
                title='Custom colors and no reference lines')
qqman.qqplot(df, ax=axes[1, 1], color='#3a7167', s=10, title='Custom QQ')
fig.tight_layout()
fig.savefig('subplot-gallery.png', dpi=120)
plt.close(fig)
```

## Command line

CLI: `python -m qqman.qqman --assoc example.assoc --plot manhattan --out manhattan.png`. Use `--position-mode rank`, `--p-scale neg_log10`, `--col-p NEG_LOG10_P`, and custom `--col-chr`, `--col-bp`, `--col-snp` as needed. Use `--zero-policy censor --zero-upper-bound-log10 L` only with a justified numeric bound.

The CLI uses the v2 API. For exact legacy Python signatures and behavior, import the legacy module explicitly as shown above.

## Reproducibility and references

Record the package version, dependency versions, genome assembly, significance scale, zero policy and its precision basis, coordinate mode, included tests/alleles and thresholds. For historical reproducibility use the exact 1.x release or the documented legacy API. This library provides visualization, not a GWAS association engine or LD estimator.

- [R qqman coordinate source (pinned reference)](https://github.com/stephenturner/qqman/blob/ce9ff6ca7aeb928573baa9edbcfe85f2f940db45/R/manhattan.R)
- [R ppoints](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ppoints.html)
- [PLINK 2 association analysis](https://www.cog-genomics.org/plink/2.0/assoc) and [p-value underflow](https://www.cog-genomics.org/plink/2.0/other)
- [EMBL-EBI GWAS Catalog summary statistics format](https://www.ebi.ac.uk/gwas/docs/summary-statistics-format/)

## Credits, citation and support

Author: [Seokchol Hong](https://github.com/satchellhong). Maintained under [TENSAXIS](https://tensaxis.com/). Thanks to Michael Denyer for the original maintenance work in [#4](https://github.com/satchellhong/qqman/pull/4) and [#5](https://github.com/satchellhong/qqman/pull/5), and all contributors. Cite the Python software version actually used: [qqman 2.0.3 on PyPI](https://pypi.org/project/qqman/2.0.3/) and its own version-specific DOI when archived. The [Zenodo project DOI](https://doi.org/10.5281/zenodo.25078518) is the permanent all-versions link. Use it to discover archived releases; for reproducible research cite the actual version's DOI, not the project DOI as if it were a version DOI. Cite Turner's R qqman when discussing that upstream project or its methods, not as a substitute for citing the Python implementation. Licensed under MIT. Report issues with a minimal non-sensitive example on [GitHub](https://github.com/satchellhong/qqman/issues). Do not post private genomic or patient data.


Reference: Turner, S. D. (2018). *qqman: an R package for visualizing GWAS results using Q-Q and manhattan plots*. Journal of Open Source Software, 3(25), 731. https://doi.org/10.21105/joss.00731. The Python implementation originated independently in 2020, inspired by the earlier R project. No upstream endorsement or new statistical method is claimed.
