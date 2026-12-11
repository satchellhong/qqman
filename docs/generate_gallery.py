"""Generate the qqman README gallery using synthetic, deterministic data.

Run: python docs/generate_gallery.py OUTPUT_DIRECTORY
Requires qqman 2.x and its usual dependencies. No real GWAS records are used.
"""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from qqman import qqman, legacy

COLORS = ["#234b73", "#7298b6"]


def save(fig, directory, name):
    fig.tight_layout(pad=1.4)
    fig.savefig(directory / name, dpi=120, facecolor="white")
    plt.close(fig)


def main(directory):
    directory.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261211)
    n = 320
    chrom = np.repeat(np.arange(1, 23), n)
    bp = np.concatenate([np.sort(rng.integers(1, 180000000 - k * 4000000, n))
                         for k in range(22)])
    p = rng.uniform(np.finfo(float).eps, 1, len(chrom))
    for c, center in [(3, 66000000), (9, 82000000), (17, 32000000)]:
        idx = np.flatnonzero(chrom == c)
        nearest = idx[np.argsort(np.abs(bp[idx] - center))[:16]]
        p[nearest] = 10.0 ** (-rng.uniform(5.2, 12.0, len(nearest)))
    df = pd.DataFrame({"CHR": chrom, "BP": bp, "P": p,
                       "SNP": ["synthetic%d" % i for i in range(len(p))]})

    fig, ax = plt.subplots(figsize=(10, 3.7))
    qqman.manhattan(df, ax=ax, cmap_var=COLORS, point_size=12,
                    title="BP-based Manhattan plot", title_size=15, label_size=12)
    save(fig, directory, "manhattan-bp.png")
    fig, ax = plt.subplots(figsize=(5.4, 4.8))
    qqman.qqplot(df, ax=ax, s=10, color=COLORS[0],
                 title="Quantile-quantile plot", title_size=15, label_size=12)
    save(fig, directory, "qqplot.png")

    groups = []
    for c in [1, 2, 3]:
        locations = np.sort(np.concatenate((rng.integers(1, 9000000, 90),
                                           rng.integers(70000000, 80000000, 30))))
        vals = rng.uniform(1e-5, 1, len(locations))
        vals[::19] = 10.0 ** (-rng.uniform(5, 9, len(vals[::19])))
        groups.append(pd.DataFrame({"CHR": c, "BP": locations, "P": vals,
                                    "SNP": ["chr%d_%d" % (c, i) for i in range(len(vals))]}))
    uneven = pd.concat(groups, ignore_index=True)
    fig, axes = plt.subplots(2, 1, figsize=(9, 5.6))
    qqman.manhattan(uneven, ax=axes[0], cmap_var=COLORS, point_size=15,
                    title="v2: BP spacing (default)", title_size=14, label_size=11)
    qqman.manhattan(uneven, ax=axes[1], position_mode="rank", cmap_var=COLORS,
                    point_size=15, title="v2: rank spacing (historical layout)",
                    title_size=14, label_size=11)
    save(fig, directory, "bp-vs-rank.png")

    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.1))
    qqman.qqplot(["1e-7890", "1.23456e-400", "1e-100", "1e-20", "0.5", "1"],
                 ax=axes[0], color=COLORS[0], s=24, title="Exact extreme p-values",
                 title_size=13, label_size=11)
    qqman.qqplot([0, 0, "1e-12", 0.1, 1], ax=axes[1], color=COLORS[0], s=24,
                 zero_policy="censor", zero_upper_bound_log10=300,
                 title="Censored raw zeros (example bound)", title_size=13, label_size=11)
    axes[1].legend(loc="center right", fontsize=7)
    save(fig, directory, "extreme-and-censored.png")

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.2))
    legacy.manhattan(uneven, ax=axes[0, 0], cmap_var=COLORS, point_size=12,
                     title="Legacy Manhattan (1.1.1)", title_size=12, label_size=10)
    legacy.qqplot(df["P"], ax=axes[0, 1], s=8, color=COLORS[0],
                  title="Legacy QQ (1.1.1)", title_size=12, label_size=10)
    qqman.manhattan(uneven, ax=axes[1, 0], cmap_var=["#3a7167", "#a5bdb6"],
                    suggestiveline=False, genomewideline=False, point_size=16,
                    title="Custom colors; no reference lines", title_size=12, label_size=10)
    qqman.qqplot(df, ax=axes[1, 1], s=8, color="#3a7167", title="Custom QQ styling",
                 title_size=12, label_size=10)
    save(fig, directory, "subplot-gallery.png")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
