# Migration from qqman 1.x to 2.x

**Applies to versions 2.0.0 and 2.0.1.** The new defaults intentionally change some plots. Review the release-specific README and changelog before adopting 2.0.0.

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

### Option A — keep the frozen 1.1.1 API inside 2.x

Change only the import in an existing 1.1.1 script:

```python
from qqman import legacy as qqman

qqman.manhattan('results.assoc', out='legacy-manhattan.png')
qqman.qqplot('results.assoc', out='legacy-qqplot.png')
```

The legacy module expects raw p-values and does not accept the new scale/censoring parameters. It preserves the previous rank layout, signatures and invalid-p omission policy. If exact historical reproducibility is essential, install the original pinned package and dependencies instead.

### Option B — use the v2 API with the historical rank layout

```python
from qqman import qqman

qqman.manhattan('results.assoc', position_mode='rank', out='rank.png')
qqman.qqplot('results.assoc', out='qqplot.png')
```

Rank mode only changes the Manhattan coordinate system. The v2 significance rules remain active in both functions. For datasets containing raw zero and an intentional legacy omission policy, specify `zero_policy='omit'` explicitly; omission can change the QQ sample size and interpretation.

Use explicit `p_scale='neg_log10'` for PLINK 2's `NEG_LOG10_P` and equivalent columns. Preserve original raw p-value strings when they may be smaller than binary64. Never convert a precomputed log p-value as if it were a raw probability. If only a raw zero remains, consult the original software precision: use `zero_policy='censor'` with a known `zero_upper_bound_log10` only when justified. Ambiguous censored QQ ranks are deliberately rejected.

BP-based plots use observed-span cumulative coordinates, not complete reference chromosome lengths. These plots are not LD estimates. Document coordinate mode, significance representation, censoring, thresholds, package/dependency versions and genome assembly in research outputs.

All new options are keyword-only; existing positional arguments keep their meaning except the intentional change in `gap` units/default. The CLI now exposes scale, coordinate mode, column names and zero policy, and returns nonzero on failure.

See the [current README](https://github.com/satchellhong/qqman/blob/master/README.md) for the complete API, executable examples, and plot gallery. The 2.0.1 documentation patch does not change any scientific code or dependency requirements from 2.0.0.
