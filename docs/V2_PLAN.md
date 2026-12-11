# qqman 2.0.0 — scientific/API revision plan

**Status: 2.0.0 released.** The exact 2.0.0 artifacts passed all 17 CI jobs ([run 48706979346](https://github.com/satchellhong/qqman/actions/runs/48706979346)) and public PyPI digest verification ([publication run 48707458560](https://github.com/satchellhong/qqman/actions/runs/48707458560)). This document records the scientific design and acceptance criteria. The 2.0.1 documentation patch preserves the scientific implementation and adds gallery and legacy usage documentation with independent release verification.

## Scope and version policy

- Release and retain 1.1.1 as the compatibility-focused 1.x line. Do not remove or overwrite historical PyPI releases.
- Develop 2.0.0 separately. Preserve the package/import names where possible; any intentional breaking defaults or signatures require a migration guide.
- Keep Python/dependency support unless a technical requirement and validation justify a change. Document supported versions precisely.
- Document all scientific behavior in the version-specific README used as PyPI's long description. Include runnable examples, explicit limitations, citations, and upgrade/pinning instructions.

## Scientific design targets (implemented in the candidate)

| Area | 1.x | 2.x design |
| --- | --- | --- |
| Manhattan x-axis | Marker rank within chromosome | Physical BP-based layout by default, independently compared against R qqman; explicit legacy rank mode |
| P-value inputs | Raw finite binary64 probabilities in (0,1] | Explicit raw/log-p representation, preserving extreme representable input and validating scale |
| Stored zero | Report and omit | Explicit unknown/censored handling, requiring justified precision/bound for any finite marker display |
| QQ sample size | Valid plotted raw p-values | Scientifically defined sample and censoring/ranking policy with visible disclosure |

### Manhattan plot

Use actual intra-chromosome BP differences, with transparent cumulative offsets and gap units. Define chromosome ordering, nonnumeric contigs, duplicate BP positions, missing positions and genome build assumptions. Independently compare the core BP transformation and plot coordinates to the R qqman reference on deterministic datasets, including uneven distances and multiple chromosomes. Retain the historical 1.x rank layout as an explicit compatibility option. Do not imply that physical distance determines LD block boundaries.

### P-values and QQ plot

Follow the input provenance: raw probabilities, precomputed negative base-10 log probabilities, and textual/high-precision probabilities are different representations. Do not silently interpret one as another or convert an extreme value to binary64 before taking its logarithm if that would lose the association signal. P=1 is valid; negative, complex, non-finite or out-of-domain inputs require explicit policy.

A stored raw P=0 does not reveal its exact magnitude. Use an explicit policy for unknown precision. Where the generating analysis supplies a meaningful upper bound on P, represent it as censored (a lower bound on -log10(P)), distinguish its marker visually and explain its meaning. Never substitute an arbitrary constant as if it were the measured p-value. For QQ plots, specify the number of exact/censored/invalid values, rank uncertainty and denominator; validate any censored-quantile method before offering it. If a scientifically meaningful censored QQ representation cannot be determined from the inputs, state that limitation and require an explicit user choice rather than making up values.

Reference inputs: [R qqman](https://github.com/stephenturner/qqman), [R ppoints](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ppoints.html), [PLINK 2](https://www.cog-genomics.org/plink/2.0/), [GWAS Catalog summary statistics](https://www.ebi.ac.uk/gwas/docs/summary-statistics).

## Release acceptance criteria

1. Independently verified BP-coordinate reference fixtures, high-precision/log-p reference results and explicit zero/censoring behavior.
2. Re-run the 1.x scientific regression suite; adapt expected results only for documented intentional changes, and verify legacy rank mode against 1.1.1.
3. Test real PyPI 1.1.1 installation, upgrade, rollback and dependency compatibility on Linux, Windows and macOS. Separate intentional v2 changes from regressions; update the existing 1.x comparison harness instead of blindly requiring default plot equality.
4. Build and test the exact release wheel and sdist, verify the packaged README, run every documented Python example, and require all CI checks before publishing.
5. Update version metadata to 2.0.0 only for the approved release; publish a user-facing migration guide, release notes and stable 1.x version-pinning instructions.

## Migration notice

Users who need the historical layout and API should pin the latest validated 1.x release (for example `qqman==1.1.1`, or `qqman>=1.1.1,<2`). The unpinned install command will select 2.x when it becomes the newest compatible stable PyPI release. The 2.x README must clearly identify all intentional changes and show how to request legacy behavior using the final verified API.
