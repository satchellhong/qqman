# -*- coding: utf-8 -*-

import argparse
import os
import traceback
import logging
import numbers

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from matplotlib import colors
from .biostats import ppoints


def _chromosome_sort_key(label):
    """Order numeric chromosomes by value, then the rest (X, Y, MT) by name."""
    name = str(label)
    if name.lower().startswith("chr"):
        name = name[3:]
    try:
        value = float(name)
        if np.isfinite(value):
            return (0, value, "")
        return (1, 0.0, name)
    except ValueError:
        return (1, 0.0, name)


def _real_numeric(series, label):
    """Reject complex values instead of silently discarding imaginary parts."""
    numeric = pd.to_numeric(series, errors="raise")
    if pd.api.types.is_complex_dtype(numeric.dtype):
        raise ValueError("[ERROR]: {0} must contain real numbers.".format(label))
    return numeric


def _valid_p_values(values, label):
    """Keep finite 0 < p <= 1; never fabricate a p-value for zero."""
    finite = np.isfinite(values)
    nonpositive = finite & (values <= 0)
    other_invalid = ~finite | (values > 1)
    if nonpositive.any():
        print(
            "[WARNING]: {0} {1} with P <= 0 can't be shown on a -log10 scale "
            "and are left out of the plot. P=0 may indicate numerical underflow; "
            "use original higher-precision p-values if available.".format(
                int(nonpositive.sum()), label
            )
        )
    if other_invalid.any():
        print(
            "[WARNING]: {0} {1} with non-finite P or P > 1 are left out of the "
            "plot.".format(int(other_invalid.sum()), label)
        )
    return finite & (values > 0) & (values <= 1)


def manhattan(
    assoc,
    out=False,
    gap=10,
    ax=False,
    cmap=False,
    cmap_var=2,
    col_chr="CHR",
    col_bp="BP",
    col_p="P",
    col_snp="SNP",
    point_size=8,
    show=False,
    title=False,
    xtick_size=10,
    ytick_size=10,
    xrotation=0,
    yrotation=0,
    label_size=15,
    title_size=20,
    suggestiveline=-np.log10(1e-5),
    genomewideline=-np.log10(5e-8),
    **kwargs,
):

    if isinstance(cmap_var, list):
        if not cmap_var:
            raise ValueError("[ERROR]: cmap_var must not be an empty list.")
    elif not isinstance(cmap_var, numbers.Real) or not np.isfinite(cmap_var) or cmap_var <= 0:
        raise ValueError("[ERROR]: cmap_var must be a finite positive number or nonempty list.")

    if not isinstance(gap, numbers.Real) or not np.isfinite(gap) or gap < 0:
        raise ValueError("[ERROR]: gap must be finite and nonnegative.")

    list_color = []
    if cmap:
        try:
            if isinstance(cmap_var, numbers.Number):
                step = max(1, int(len(cmap.colors) / cmap_var))

                for i, color in enumerate(cmap.colors):
                    if i % step == 0:
                        list_color.append(colors.to_hex(color))
            else:
                list_color = cmap_var

        except AttributeError:
            if isinstance(cmap_var, numbers.Number):
                step = max(1, int(256 / cmap_var))

                for i in range(256):
                    if i % step == 0:
                        list_color.append(colors.to_hex(cmap(i)[:3]))
            else:
                list_color = cmap_var
    else:
        cmap = plt.get_cmap("Greys_r")
        if isinstance(cmap_var, numbers.Number):
            if cmap_var == 2:
                list_color = [colors.to_hex(cmap(0)[:3]), colors.to_hex(cmap(80)[:3])]
            else:
                step = max(1, int(256 / cmap_var))

                for i in range(256):
                    if i % step == 0:
                        list_color.append(colors.to_hex(cmap(i)[:3]))
        else:
            list_color = cmap_var

    if (ax is False or ax is None) and not show and not out:
        raise Exception("[ERROR]: Either of the ax, show, and out must have a value.")
    is_ax = ax is False or ax is None
    if isinstance(assoc, str):
        df_assoc = pd.read_csv(assoc, header=0, sep=r"\s+")
    elif isinstance(assoc, pd.DataFrame):
        df_assoc = assoc.copy()
    else:
        raise Exception(
            "[ERROR]: assoc must be either string(path) or pandas.DataFrame."
        )

    if col_chr not in df_assoc.columns:
        raise Exception("[ERROR]: Column '{0}' not found!".format(col_chr))
    if col_bp not in df_assoc.columns:
        raise Exception("[ERROR]: Column '{0}' not found!".format(col_bp))
    if col_p not in df_assoc.columns:
        raise Exception("[ERROR]: Column '{0}' not found!".format(col_p))
    if col_snp not in df_assoc.columns:
        print("[WARNING]: Column '{0}' not found!".format(col_snp))

    if df_assoc.empty:
        raise ValueError("[ERROR]: assoc is empty.")
    if df_assoc[col_chr].isna().any():
        raise ValueError("[ERROR]: Missing chromosome labels; check the chromosome column.")

    if not isinstance(df_assoc[col_chr].dtype, pd.CategoricalDtype):
        chroms = sorted(df_assoc[col_chr].dropna().unique(), key=_chromosome_sort_key)
        df_assoc[col_chr] = pd.Categorical(df_assoc[col_chr], categories=chroms)
    # Sort numeric coordinates without truncating fractional positions or
    # casting large unsigned coordinates to a platform-dependent integer.
    bp = _real_numeric(df_assoc[col_bp], col_bp)
    bp_values = bp.to_numpy(dtype=float, na_value=np.nan)
    if not np.isfinite(bp_values).all() or (bp_values < 0).any():
        raise ValueError("[ERROR]: Positions must be finite and nonnegative.")
    df_assoc[col_bp] = bp
    p_vals = _real_numeric(df_assoc[col_p], col_p).to_numpy(
        dtype=float, na_value=np.nan
    )
    valid = _valid_p_values(p_vals, "SNPs")
    if not valid.any():
        raise ValueError("[ERROR]: No valid p-values to plot (0 < P <= 1 required).")
    # Preserve original SNP positions, including those with invalid p-values.
    df_assoc[col_p] = np.where(valid, p_vals, np.nan)
    df_assoc = df_assoc.sort_values([col_chr, col_bp])

    chr_len = [
        len(df_assoc[df_assoc[col_chr] == cChr]) for cChr in df_assoc[col_chr].unique()
    ]

    weight_gap = max(1, int(min(chr_len) / 100))

    list_ind = []
    for cChr in df_assoc[col_chr].unique():
        last_ind = 0 if len(list_ind) == 0 else (list_ind[-1] + 1) + (gap * weight_gap)
        list_ind += [
            last_ind + num for num in range(len(df_assoc[df_assoc[col_chr] == cChr]))
        ]

    # Use separate arrays so valid custom column names (IND, LOG_P, etc.)
    # cannot collide with internal plotting coordinates.
    positions = np.asarray(list_ind)
    log_p_values = -np.log10(df_assoc[col_p].to_numpy(dtype=float))

    if is_ax:
        fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(12, 12))
    else:
        fig = ax.figure

    x_ticks, x_labels = [], []

    for i, cChr in enumerate(df_assoc[col_chr].unique()):
        mask = (df_assoc[col_chr] == cChr).to_numpy(dtype=bool)
        ind = positions[mask]
        log_p = log_p_values[mask]

        ax.scatter(
            ind, log_p, marker=".", s=point_size, color=list_color[i % len(list_color)], **kwargs
        )
        x_ticks.append(ind[0] + (ind[-1] - ind[0]) / 2)
        x_labels.append(cChr)

    # x_padding = len(list_ind) / 63
    x_padding = 0.1
    xlim_min = list_ind[0] - x_padding
    xlim_max = list_ind[-1] + x_padding

    if suggestiveline:
        ax.plot([xlim_min, xlim_max], [suggestiveline, suggestiveline], "b-")
    if genomewideline:
        ax.plot([xlim_min, xlim_max], [genomewideline, genomewideline], "r-")
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    ax.spines["bottom"].set_visible(False)

    ax.set_xticks(x_ticks)
    ax.set_xticklabels(x_labels)
    # ax.set_ylim(bottom=0,top=math.floor(1+max(df_assoc["LOG_P"])+(max(df_assoc["LOG_P"])/100)))
    # ax.set_ylim(bottom=0,top=max(df_assoc["LOG_P"]))
    ax.set_ylim(bottom=0)
    ax.set_xlim([xlim_min, xlim_max])

    ax.tick_params(axis="x", labelsize=xtick_size, labelrotation=xrotation)
    ax.tick_params(axis="y", labelsize=ytick_size, labelrotation=yrotation)

    ax.set_xlabel("Chromosomes", fontsize=label_size)
    ax.set_ylabel(r"$-log_{10}(p)$", fontsize=label_size)

    if title:
        ax.set_title(title, fontsize=title_size)

    if is_ax:
        fig.tight_layout()

    try:
        if out:
            out_str = os.fspath(out)
            fmt = os.path.splitext(out_str)[1][1:] or "png"
            fig.savefig(out, format=fmt)
        if show:
            plt.show()
    finally:
        if is_ax:
            plt.close(fig)


def qqplot(
    assoc,
    out=False,
    col_p="P",
    show=False,
    ax=False,
    title=False,
    xtick_size=10,
    ytick_size=10,
    xrotation=0,
    yrotation=0,
    label_size=15,
    title_size=20,
    **kwargs,
):
    if (ax is False or ax is None) and not show and not out:
        raise Exception("[ERROR]: Either of the ax, show, and out must have a value.")

    is_ax = ax is False or ax is None
    if isinstance(assoc, str):
        df_assoc = pd.read_csv(assoc, header=0, sep=r"\s+")
        raw_p = df_assoc[col_p]
    elif isinstance(assoc, pd.DataFrame):
        raw_p = assoc[col_p]
    elif isinstance(assoc, pd.Series):
        raw_p = assoc
    else:
        raw_p = pd.Series(assoc, dtype=object)

    values = _real_numeric(raw_p, col_p).to_numpy(dtype=float, na_value=np.nan)
    p_vals = values[_valid_p_values(values, "p-values")]
    if len(p_vals) == 0:
        raise ValueError("[ERROR]: No p-values between 0 and 1 to plot (1 inclusive).")

    observed = -np.log10(np.sort(np.array(p_vals)))
    expected = -np.log10(ppoints(len(p_vals)))

    x_padding = (np.nanmax(expected) - np.nanmin(expected)) / 12
    y_padding = (np.nanmax(observed) - np.nanmin(observed)) / 12
    # A singleton or constant series has zero span; avoid singular limits.
    if x_padding == 0:
        x_padding = max(0.1, abs(float(expected[0])) / 12)
    if y_padding == 0:
        y_padding = max(0.1, abs(float(observed[0])) / 12)

    if is_ax:
        fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(12, 12))
    else:
        fig = ax.figure

    if "color" not in kwargs:
        kwargs.setdefault("c", "k")
    ax.scatter(expected, observed, **kwargs)

    xlim_min = np.nanmin(expected) - x_padding
    xlim_max = np.nanmax(expected) + x_padding
    ylim_min = np.nanmin(observed) - y_padding
    ylim_max = np.nanmax(observed) + y_padding

    ref_min = min(xlim_min, ylim_min)
    ref_max = max(xlim_max, ylim_max)
    ax.plot([ref_min, ref_max], [ref_min, ref_max], "r-")

    ax.set_xlim([xlim_min, xlim_max])
    ax.set_ylim([ylim_min, ylim_max])
    ax.set_xlabel("Expected $-log_{10}(p)$", fontsize=label_size)
    ax.set_ylabel("Observed $-log_{10}(p)$", fontsize=label_size)

    ax.tick_params(axis="x", labelsize=xtick_size, labelrotation=xrotation)
    ax.tick_params(axis="y", labelsize=ytick_size, labelrotation=yrotation)

    if title:
        ax.set_title(title, fontsize=title_size)

    if is_ax:
        fig.tight_layout()

    try:
        if out:
            out_str = os.fspath(out)
            fmt = os.path.splitext(out_str)[1][1:] or "png"
            fig.savefig(out, format=fmt)
        if show:
            plt.show()
    finally:
        if is_ax:
            plt.close(fig)


if __name__ == "__main__":
    FORMAT = "%(levelname)s %(asctime)-15s %(name)-20s %(message)s"
    logging.basicConfig(level=logging.INFO, format=FORMAT)
    logger = logging.getLogger(__name__)

    parser = argparse.ArgumentParser(description="PGMplatform")

    parser.add_argument("--assoc", type=str, help=" ", default="./", required=True)
    parser.add_argument("--out", type=str, help=" ", default=None, required=False)
    parser.add_argument("--gap", type=int, help=" ", default=10, required=False)
    parser.add_argument("--plot", type=str, help="[manhattan/qqplot]", required=True)
    parser.add_argument("--show", action="store_true", required=False)

    args = parser.parse_args()

    logger.info(args)

    try:
        if args.plot in ["Manhattan", "manhattan"]:
            if args.out is None:
                manhattan(args.assoc, "./Manhattan.png", args.gap, show=args.show)
            else:
                manhattan(args.assoc, args.out, args.gap, show=args.show)
        elif args.plot in ["QQplot", "qqplot", "qq", "QQ", "QQPlot"]:
            if args.out is None:
                qqplot(args.assoc, "./QQplot.png")
            else:
                qqplot(args.assoc, args.out)

    except Exception:
        logger.error(traceback.format_exc())
        logger.error(f"qqman.py failure on arguments: {args}")
