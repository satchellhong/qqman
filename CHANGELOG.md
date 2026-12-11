# Changelog

## 1.1.3

- Add the permanent Zenodo concept DOI 10.5281/zenodo.25078518 (all versions) to README, package project URLs, and citation metadata.
- Distinguish the project identifier from release-specific DOIs; cite the actual version used.
- Citation and metadata only: Python implementation, existing regression tests, API, dependencies, MIT license, and TENSAXIS branding are unchanged from 1.1.2.

## 1.1.2

- Introduce TENSAXIS branding and https://tensaxis.com/ as the project homepage in the README and package metadata.
- Preserve original author and contributor attribution, independent Python software citation, upstream references, and MIT license.
- Add version-specific citation metadata and source identity checks.
- Branding and metadata only: Python implementation files, existing regression tests, API and core dependency requirements are unchanged from 1.1.1.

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
