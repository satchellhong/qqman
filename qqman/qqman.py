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
from ._science import significance, qq_coordinates, bp_positions, require_explicit_scale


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


def manhattan(
    assoc,
    out=False,
    gap=None,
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
    *,
    position_mode="bp",
    p_scale="raw",
    zero_policy="raise",
    zero_upper_bound_log10=None,
    **kwargs,
):

    if isinstance(cmap_var, list):
        if not cmap_var:
            raise ValueError("[ERROR]: cmap_var must not be an empty list.")
    elif not isinstance(cmap_var, numbers.Real) or not np.isfinite(cmap_var) or cmap_var <= 0:
        raise ValueError("[ERROR]: cmap_var must be a finite positive number or nonempty list.")

    if position_mode not in ("bp", "rank"):
        raise ValueError("position_mode must be 'bp' or 'rank'.")
    if gap is None:
        gap = 0 if position_mode == "bp" else 10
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
    if isinstance(assoc, (str, os.PathLike)):
        df_assoc = pd.read_csv(assoc, header=0, sep=r"\s+", dtype={col_p: str})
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
    # Sort before computing aligned significance arrays, preserving input precision.
    df_assoc = df_assoc.sort_values([col_chr, col_bp])
    require_explicit_scale(col_p, p_scale)
    log_p_values, censored = significance(df_assoc[col_p], p_scale, zero_policy, zero_upper_bound_log10)
    chroms = df_assoc[col_chr].unique()
    groups = [df_assoc.loc[df_assoc[col_chr] == c, col_bp].to_numpy() for c in chroms]
    if position_mode == "bp":
        positions = bp_positions(groups, gap)
    else:
        weight_gap = max(1, min(map(len, groups)) // 100)
        ranks = []
        for group in groups:
            first = 0 if not ranks else ranks[-1] + 1 + gap * weight_gap
            ranks.extend(first + i for i in range(len(group)))
        positions = np.asarray(ranks)

    if is_ax:
        fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(12, 12))
    else:
        fig = ax.figure

    x_ticks, x_labels = [], []

    for i, cChr in enumerate(chroms):
        mask = (df_assoc[col_chr] == cChr).to_numpy(dtype=bool)
        ind = positions[mask]
        log_p = log_p_values[mask]
        cens = censored[mask]
        color = list_color[i % len(list_color)]
        ax.scatter(ind, np.where(cens, np.nan, log_p), marker=".", s=point_size, color=color, **kwargs)
        if cens.any():
            _plot_censored(ax, ind[cens], log_p[cens])
        x_ticks.append(np.median(ind) if position_mode == "bp" else ind[0] + (ind[-1] - ind[0]) / 2)
        x_labels.append(cChr)

    if position_mode == "bp":
        maximum = float(positions[-1])
        padding = max(0.1, maximum * 0.03)
        xlim_min, xlim_max = -padding, maximum + padding
    else:
        xlim_min, xlim_max = positions[0] - 0.1, positions[-1] + 0.1

    if suggestiveline:
        ax.plot([xlim_min, xlim_max], [suggestiveline, suggestiveline], "b-")
    if genomewideline:
        ax.plot([xlim_min, xlim_max], [genomewideline, genomewideline], "r-")
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    ax.spines["bottom"].set_visible(False)

    single_bp = position_mode == "bp" and len(chroms) == 1
    if not single_bp:
        ax.set_xticks(x_ticks)
        ax.set_xticklabels(x_labels)
    # ax.set_ylim(bottom=0,top=math.floor(1+max(df_assoc["LOG_P"])+(max(df_assoc["LOG_P"])/100)))
    # ax.set_ylim(bottom=0,top=max(df_assoc["LOG_P"]))
    ax.set_ylim(bottom=0)
    ax.set_xlim([xlim_min, xlim_max])

    ax.tick_params(axis="x", labelsize=xtick_size, labelrotation=xrotation)
    ax.tick_params(axis="y", labelsize=ytick_size, labelrotation=yrotation)

    xlabel = "Chromosome {} position (bp)".format(chroms[0]) if single_bp else "Chromosomes"
    ax.set_xlabel(xlabel, fontsize=label_size)
    if censored.any():
        ax.legend()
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


def _plot_censored(ax, x, y):
    label = "Censored: true -log10(P) at or above marker"
    if label in ax.get_legend_handles_labels()[1]:
        label = "_nolegend_"
    ax.scatter(x, y, marker="^", s=36, facecolors="none", edgecolors="black", label=label, zorder=4)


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
    *,
    p_scale="raw",
    zero_policy="raise",
    zero_upper_bound_log10=None,
    **kwargs,
):
    if (ax is False or ax is None) and not show and not out:
        raise Exception("[ERROR]: Either of the ax, show, and out must have a value.")

    is_ax = ax is False or ax is None
    if isinstance(assoc, (str, os.PathLike)):
        df_assoc = pd.read_csv(assoc, header=0, sep=r"\s+", dtype={col_p: str})
        raw_p = df_assoc[col_p]
    elif isinstance(assoc, pd.DataFrame):
        raw_p = assoc[col_p]
    elif isinstance(assoc, pd.Series):
        raw_p = assoc
    else:
        raw_p = pd.Series(assoc, dtype=object)

    require_explicit_scale(raw_p.name, p_scale)
    logs, censored = significance(raw_p, p_scale, zero_policy, zero_upper_bound_log10)
    observed, flags = qq_coordinates(logs, censored)
    expected = -np.log10(ppoints(len(observed)))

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
    ax.scatter(expected, np.where(flags, np.nan, observed), **kwargs)
    if flags.any():
        _plot_censored(ax, expected[flags], observed[flags])
        ax.legend()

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

    parser = argparse.ArgumentParser(description="qqman GWAS visualization")

    parser.add_argument("--assoc", type=str, help=" ", default="./", required=True)
    parser.add_argument("--out", type=str, help=" ", default=None, required=False)
    parser.add_argument("--gap", type=float, default=None)
    parser.add_argument("--position-mode", choices=["bp", "rank"], default="bp")
    parser.add_argument("--p-scale", choices=["raw", "neg_log10"], default="raw")
    parser.add_argument("--col-p", default="P")
    parser.add_argument("--col-chr", default="CHR")
    parser.add_argument("--col-bp", default="BP")
    parser.add_argument("--col-snp", default="SNP")
    parser.add_argument("--zero-policy", choices=["raise", "omit", "censor"], default="raise")
    parser.add_argument("--zero-upper-bound-log10", type=float, default=None)
    parser.add_argument("--plot", type=str, help="[manhattan/qqplot]", required=True)
    parser.add_argument("--show", action="store_true", required=False)

    args = parser.parse_args()

    logger.info(args)

    common = dict(col_p=args.col_p, show=args.show, p_scale=args.p_scale,
                  zero_policy=args.zero_policy, zero_upper_bound_log10=args.zero_upper_bound_log10)
    try:
        if args.plot.lower() == "manhattan":
            manhattan(args.assoc, args.out or "./Manhattan.png", args.gap,
                      position_mode=args.position_mode, col_chr=args.col_chr,
                      col_bp=args.col_bp, col_snp=args.col_snp, **common)
        elif args.plot.lower() in ("qqplot", "qq"):
            qqplot(args.assoc, args.out or "./QQplot.png", **common)
        else:
            parser.error("Unknown plot type: " + args.plot)
    except Exception:
        logger.error(traceback.format_exc())
        raise SystemExit(1)
