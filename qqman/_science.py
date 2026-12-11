"""Numerical preparation for GWAS plots. No plotting or global state."""
from decimal import Decimal, InvalidOperation, localcontext
import math
import numbers

import numpy as np
import pandas as pd


def _decimal_log(p):
    # Normal floating-point values are fast; Decimal retains underflowed
    # and near-one textual probabilities before the final log conversion.
    f = float(p)
    if p >= Decimal("0.5"):
        with localcontext() as ctx:
            ctx.prec = 40
            return -math.log1p(-float(Decimal(1) - p)) / math.log(10)
    if f >= np.finfo(float).tiny:
        return -math.log10(f)
    with localcontext() as ctx:
        ctx.prec = 40
        ctx.Emax = max(ctx.Emax, abs(p.adjusted()) + 100)
        ctx.Emin = min(ctx.Emin, -abs(p.adjusted()) - 100)
        return float(-p.log10())


def require_explicit_scale(column, p_scale):
    known_log_columns = {"neg_log10_p", "neg_log_10_p_value", "mlog10p"}
    if isinstance(column, str) and column.lower() in known_log_columns and p_scale != "neg_log10":
        raise ValueError("Column {!r} is a known log-p header; explicitly use p_scale='neg_log10'.".format(column))


def significance(series, p_scale, zero_policy, zero_upper_bound_log10):
    """Return log coordinates and a mask of explicitly censored raw zeros."""
    if p_scale not in ("raw", "neg_log10"):
        raise ValueError("p_scale must be 'raw' or 'neg_log10'.")
    if zero_policy not in ("raise", "omit", "censor"):
        raise ValueError("zero_policy must be 'raise', 'omit' or 'censor'.")
    if zero_policy == "censor":
        if p_scale != "raw":
            raise ValueError("Censoring raw zeros requires p_scale='raw'.")
        try:
            bound = float(zero_upper_bound_log10)
        except (TypeError, ValueError, OverflowError):
            raise ValueError("Provide a finite positive zero_upper_bound_log10 from the analysis precision.") from None
        if not math.isfinite(bound) or bound <= 0:
            raise ValueError("zero_upper_bound_log10 must be finite and positive.")
    elif zero_upper_bound_log10 is not None:
        raise ValueError("zero_upper_bound_log10 requires zero_policy='censor'.")
    if pd.api.types.is_complex_dtype(series.dtype):
        raise ValueError("P-values must contain real numbers.")

    n = len(series)
    logs = np.full(n, np.nan, dtype=float)
    zeros = np.zeros(n, dtype=bool)
    # Fast path for ordinary numeric GWAS arrays; object/string/extended
    # precision inputs are handled before lossy binary64 conversion.
    if (pd.api.types.is_numeric_dtype(series.dtype)
            and getattr(series.dtype, "itemsize", 8) <= 8):
        values = series.to_numpy(dtype=float, na_value=np.nan)
        finite = np.isfinite(values)
        if p_scale == "raw":
            valid = finite & (values > 0) & (values <= 1)
            zeros = finite & (values == 0)
            logs[valid] = -np.log10(values[valid])
        else:
            valid = finite & (values >= 0)
            logs[valid] = values[valid]
    else:
        for i, value in enumerate(series):
            if value is None or value is pd.NA:
                continue
            if isinstance(value, (str, Decimal)):
                try:
                    p = Decimal(value)
                except InvalidOperation:
                    raise ValueError("Non-numeric p-value at row {}.".format(i)) from None
                if not p.is_finite():
                    continue
                if p_scale == "raw":
                    if p.is_zero():
                        zeros[i] = True
                    elif 0 < p <= 1:
                        logs[i] = _decimal_log(p)
                elif p >= 0:
                    logs[i] = float(p)
            elif isinstance(value, numbers.Real):
                if not np.isfinite(value):
                    continue
                if p_scale == "raw":
                    if value == 0:
                        zeros[i] = True
                    elif 0 < value <= 1:
                        logs[i] = float(-np.log10(value))
                elif value >= 0:
                    logs[i] = float(value)
            else:
                raise ValueError("P-values must contain real numbers (row {}).".format(i))
    if np.isinf(logs).any():
        raise ValueError("A finite log coordinate is outside binary64 plotting range.")
    censored = np.zeros(n, dtype=bool)
    if zeros.any():
        if zero_policy == "raise":
            raise ValueError("Raw P=0 has unknown magnitude. Supply original positive/text or neg_log10 values, or explicitly choose zero_policy='omit' or 'censor' with a known upper bound.")
        if zero_policy == "censor":
            censored = zeros.copy()
            logs[zeros] = bound
            print("[WARNING]: {} raw P=0 values shown as censored lower bounds on -log10(P), not exact values.".format(int(zeros.sum())))
        else:
            print("[WARNING]: {} values with P=0 omitted (possible numerical underflow).".format(int(zeros.sum())))
    invalid = ~np.isfinite(logs) & ~zeros
    if invalid.any():
        print("[WARNING]: {} missing, non-finite or out-of-domain significance values omitted.".format(int(invalid.sum())))
    if not np.isfinite(logs).any():
        raise ValueError("No valid p-values or censored bounds to plot.")
    return logs, censored


def qq_coordinates(logs, censored):
    """Rank censored values only when the supplied bound makes ranks identifiable."""
    exact = np.sort(logs[np.isfinite(logs) & ~censored])[::-1]
    bounds = logs[censored]
    if len(bounds) and len(exact) and bounds[0] < exact[0]:
        raise ValueError("Censored QQ ranks are ambiguous: the lower log bound is below an exact observed log-p. Supply original log-p values or explicitly omit the zeros.")
    observed = np.concatenate((bounds, exact))
    flags = np.arange(len(observed)) < len(bounds)
    return observed, flags


def bp_positions(groups, gap):
    """R qqman cumulative observed-span coordinates, with optional extra BP gap.

    Input groups are already sorted by numeric BP; Python integers avoid
    unsigned overflow. A single chromosome uses its original BP positions.
    """
    result = []
    last = None
    for group in groups:
        values = [x.item() if isinstance(x, np.generic) else x for x in group]
        if last is None:
            positions = values
        else:
            positions = [last + 1 + gap + (x - values[0]) for x in values]
        floats = np.asarray(positions, dtype=float)
        if not np.isfinite(floats).all():
            raise ValueError("BP coordinates exceed finite plotting range.")
        if any(a < b and not fa < fb for a, b, fa, fb in zip(values, values[1:], floats, floats[1:])):
            raise ValueError("Distinct BP coordinates collapse at binary64 precision; use rank mode or rebase the coordinates.")
        if result and not floats[0] > result[-1][-1]:
            raise ValueError("Chromosome offsets collapse at binary64 precision; use rank mode or rebase the coordinates.")
        result.append(floats)
        last = positions[-1]
    return np.concatenate(result)
