# Changelog

## 2.0.0

- Default to R qqman-style cumulative BP coordinates and median chromosome ticks, with single-chromosome numeric BP axis and explicit rank mode.
- Add raw text/Decimal extreme p-value support and explicit precomputed negative-log10 input; guard known log-p headers against misinterpretation.
- Require explicit handling of unknown raw zeros; support justified censoring bounds with distinct markers and reject ambiguous QQ ranks.
- Retain frozen `qqman.legacy` 1.1.1 API and regression tests; add independent v2 scientific tests, pinned R differential validation, migration documentation and release gates.
- Add PathLike input and CLI scale, zero policy, coordinate mode and custom column options; report CLI failure with nonzero exit status.
- Keep the Python/core dependency requirements unchanged. Validate both distribution formats, the documented examples, R reference coordinates and the real PyPI 1.1.1 upgrade/rollback paths before publication.

## 1.1.1

### Compatibility and maintenance
- Allow pandas 3.x while retaining the declared Python >=3.8 minimum.
- Add regression tests, dependency-lock checks and installed-wheel CI.
- Restore the original commits from Michael Denyer's PRs [#4](https://github.com/satchellhong/qqman/pull/4) and [#5](https://github.com/satchellhong/qqman/pull/5). Thanks to Michael for the compatibility and plotting fixes and regression tests.

### Manhattan plots
- Sort numeric chromosome labels naturally, including labels with a chr prefix, while retaining explicitly provided categorical order.
- Do not mutate the caller's DataFrame or overwrite custom column names with internal coordinates.
- Preserve numeric BP ordering without integer truncation or platform-dependent overflow; reject nonfinite/negative positions and gaps and complex numeric inputs.
- Document the historical rank-based x-axis (not physical base-pair spacing).
- Preserve marker positions for invalid p-values while excluding their invalid y-coordinates.
- Handle small-chromosome gaps, excessive colormap sizes, and invalid inputs more clearly.

### QQ plots
- Include valid p-values of exactly 1 in the empirical and expected quantiles.
- Warn and exclude non-finite, nonpositive and above-one p-values. Do not substitute a guessed value for numerical underflow.
- Avoid singular axis ranges for singleton or constant inputs.
- Respect caller-provided scatter color and reject empty valid input.

### Plot output
- Save the figure that owns the supplied axes, infer format from the filename extension, save before showing, and close only internally created figures.

These fixes intentionally change plots affected by the corrected behavior; unchanged valid inputs retain the existing API and plotting conventions.
