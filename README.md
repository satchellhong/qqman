# qqman for Python

[![PyPI stable releases](https://img.shields.io/pypi/v/qqman)](https://pypi.org/project/qqman/) ![Documentation](https://img.shields.io/badge/docs-2.0.0-blue) ![Python](https://img.shields.io/badge/python-3.8%2B-blue) ![License](https://img.shields.io/badge/license-MIT-green)

**Documentation for qqman 2.0.0.** This major release changes the default Manhattan plot coordinate system and the handling of raw zero p-values. For historical reproducibility, see the [1.x release history](https://pypi.org/project/qqman/#history) and [1.1.1 documentation](https://github.com/satchellhong/qqman/blob/b1b479e2e93c16a6674b9f10dd8c19b064c91c0b/README.md).

A lightweight Python package for Manhattan and quantile–quantile (QQ) plots of genome-wide association study (GWAS) summary statistics. Inspired by [R qqman](https://github.com/stephenturner/qqman). The 2.x revision makes genomic spacing and significance representation explicit, including extremely small p-values.

## Version selection and migration

| Version | Manhattan x-axis | Raw P=0 | Intended use |
| --- | --- | --- | --- |
| 1.x | Historical SNP rank | Omitted with diagnostics in 1.1.1 | Existing workflows and historical figures |
| 2.x | BP-based by default; rank mode available | Explicit policy; unknown zero raises by default | New scientific workflows |

To install the version documented here when available on PyPI:

```bash
python -m pip install qqman==2.0.0
```

For existing analyses, pin the exact previously used release and its dependencies. To remain on the 1.x maintenance line:

```bash
python -m pip install 'qqman>=1.1.1,<2'
```

On Windows Command Prompt, use double quotes around the requirement. An unpinned `pip install qqman` or `pip install --upgrade qqman` can select a newer major version; existing installed environments are not automatically updated. See the [migration guide](https://github.com/satchellhong/qqman/blob/development/v2.0.0/docs/MIGRATION_2.md) before changing an established analysis.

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

## Manhattan coordinates

`position_mode='bp'` is the new default. Within a chromosome, plotted x differences equal input BP differences. Duplicate BP positions share a coordinate. A single chromosome uses original BP coordinates and a numeric BP axis. For multiple chromosomes, the first chromosome uses its original coordinates; each subsequent chromosome starts one base after the preceding plotted maximum (plus an optional `gap` in BP), and the within-chromosome offsets are preserved. The multi-chromosome tick is the median of the plotted marker positions. This follows the coordinate calculation in [R qqman](https://github.com/stephenturner/qqman/blob/ce9ff6ca7aeb928573baa9edbcfe85f2f940db45/R/manhattan.R) when the extra gap is zero. It is not an assertion of identical rendering, complete API parity, or a chromosome-length reference-genome layout.

The layout uses observed positions, not reference chromosome lengths. Across chromosome boundaries the axis is a concatenated plotting coordinate, not a biological distance. The input must use consistent genome assembly coordinates. Chromosomes are sorted numerically where possible, then other labels by name; a supplied pandas categorical order is preserved. String labels are supported and distinct labels are not silently merged. Positions must be real, finite and nonnegative; coordinates that cannot be distinguished at plotting precision are rejected rather than silently collapsed.

`position_mode='rank'` restores equal within-chromosome marker spacing (historical 1.x coordinates). The `gap` default is `None`, resolved to 0 additional BP in BP mode or 10 in rank mode. A supplied gap is interpreted in BP in BP mode and in the old count-scaled rank units in rank mode. Neither plot computes LD or identifies LD block boundaries; use separate genotype-based LD analysis.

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

### Compare BP and rank modes; reproduce legacy behavior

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
```

CLI: `python -m qqman.qqman --assoc example.assoc --plot manhattan --out manhattan.png`. Use `--position-mode rank`, `--p-scale neg_log10`, `--col-p NEG_LOG10_P`, and custom `--col-chr`, `--col-bp`, `--col-snp` as needed. Use `--zero-policy censor --zero-upper-bound-log10 L` only with a justified numeric bound.

## Reproducibility and references

Record the package version, dependency versions, genome assembly, significance scale, zero policy and its precision basis, coordinate mode, included tests/alleles and thresholds. For historical reproducibility use the exact 1.x release or the documented legacy API. This library provides visualization, not a GWAS association engine or LD estimator.

- [R qqman coordinate source (pinned reference)](https://github.com/stephenturner/qqman/blob/ce9ff6ca7aeb928573baa9edbcfe85f2f940db45/R/manhattan.R)
- [R ppoints](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ppoints.html)
- [PLINK 2 association analysis](https://www.cog-genomics.org/plink/2.0/assoc) and [p-value underflow](https://www.cog-genomics.org/plink/2.0/other)
- [EMBL-EBI GWAS Catalog summary statistics format](https://www.ebi.ac.uk/gwas/docs/summary-statistics-format/)

## Credits, citation and support

Author: [Seokchol Hong](https://github.com/satchellhong). Thanks to Michael Denyer for the original maintenance work in [#4](https://github.com/satchellhong/qqman/pull/4) and [#5](https://github.com/satchellhong/qqman/pull/5), and all contributors. Cite the version actually used and the [PyPI project](https://pypi.org/project/qqman/) or [GitHub repository](https://github.com/satchellhong/qqman). Licensed under MIT. Report issues with a minimal non-sensitive example on [GitHub](https://github.com/satchellhong/qqman/issues). Do not post private genomic or patient data.
