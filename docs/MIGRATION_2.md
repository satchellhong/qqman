# Migration from qqman 1.x to 2.x

**Status: development draft for 2.0.0.dev0.** The new defaults intentionally change some plots. Review the release-specific README and validated changelog before adopting 2.0.0.

| Concern | 1.1.1 | 2.x |
| --- | --- | --- |
| Import | `from qqman import qqman` | Unchanged |
| Manhattan x-axis | Rank | BP default; use `position_mode='rank'` to retain historical layout |
| Gap | 10 count-scaled units | `None` resolves to 0 in BP mode, 10 in rank mode; explicit gaps now use the selected mode's units |
| Single chromosome | One chromosome tick | Numeric BP axis in BP mode |
| Raw P=0 | Warn and omit | Raise unless explicit omission or justified censoring requested |
| Log input | Not supported | `p_scale='neg_log10'` |
| Exact legacy API | Native | `from qqman import legacy` |

For reproducibility, prefer pinning `qqman==1.1.1` (or your exact original version) and its dependencies. To allow maintenance versions without automatically crossing major versions, constrain `qqman>=1.1.1,<2`. The frozen `qqman.legacy` module is the validated 1.1.1 source, but future third-party dependency versions can still affect rendering.

To migrate while retaining historical rank coordinates, specify `position_mode='rank'`. For datasets containing raw zero and an intentional legacy omission policy, specify `zero_policy='omit'`. When the full previous behavior and signature are required, use `qqman.legacy.manhattan` or `qqman.legacy.qqplot` instead.

Use explicit `p_scale='neg_log10'` for PLINK 2's `NEG_LOG10_P` and equivalent columns. Preserve original raw p-value strings when they may be smaller than binary64. Never convert a precomputed log p-value as if it were a raw probability. If only a raw zero remains, consult the original software precision: use `zero_policy='censor'` with a known `zero_upper_bound_log10` only when justified. Ambiguous censored QQ ranks are deliberately rejected.

BP-based plots use observed-span cumulative coordinates, not complete reference chromosome lengths. These plots are not LD estimates. Document coordinate mode, significance representation, censoring, thresholds, package/dependency versions and genome assembly in research outputs.

All new options are keyword-only; existing positional arguments keep their meaning except the intentional change in `gap` units/default. The CLI now exposes scale, coordinate mode, column names and zero policy, and returns nonzero on failure.

See the [development README](https://github.com/satchellhong/qqman/blob/development/v2.0.0/README.md) for the exact API and executable examples.
