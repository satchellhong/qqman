"""Verify real PyPI upgrade/downgrade against the exact release artifacts.

Run in an isolated CI Python environment with public qqman 1.1.1 (or 1.1.0 if 1.1.1 is not yet published) installed.
All plotting comparisons use valid inputs unaffected by intentional bug fixes.
"""
import importlib.metadata as metadata
import inspect
import json
import os
from pathlib import Path
import subprocess
import sys


def snapshot():
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    if metadata.version('qqman').split('.')[0] == '2':
        from qqman import legacy as qqman
    else:
        from qqman import qqman

    def extract(ax):
        return {
            "offsets": [c.get_offsets().tolist() for c in ax.collections],
            "facecolors": [c.get_facecolors().tolist() for c in ax.collections],
            "sizes": [c.get_sizes().tolist() for c in ax.collections],
            "lines": [
                [line.get_xdata().tolist(), line.get_ydata().tolist()]
                for line in ax.lines
            ],
            "xlim": list(ax.get_xlim()),
            "ylim": list(ax.get_ylim()),
            "labels": [t.get_text() for t in ax.get_xticklabels()],
        }

    rng = np.random.default_rng(177)
    out = {
        "manhattan_signature": str(inspect.signature(qqman.manhattan)),
        "qqplot_signature": str(inspect.signature(qqman.qqplot)),
        "plots": [],
    }
    for chroms in ([1, 2, 3], [3, 1, 2], ["3", "1", "2"]):
        for gap in (0, 10, 30):
            for size in (8, 12):
                count = 200
                chrom = np.repeat(chroms, count)
                n = len(chrom)
                df = pd.DataFrame({
                    "CHR": chrom,
                    "BP": np.tile(np.arange(1, count + 1) * 100, len(chroms)),
                    "P": rng.uniform(1e-9, 0.99, n),
                    "SNP": ["rs" + str(i) for i in range(n)],
                })
                fig, ax = plt.subplots()
                qqman.manhattan(df.copy(), ax=ax, gap=gap, point_size=size)
                out["plots"].append(extract(ax))
                plt.close(fig)
                fig, ax = plt.subplots()
                qqman.qqplot(df["P"].to_numpy(), ax=ax, s=size)
                out["plots"].append(extract(ax))
                plt.close(fig)
    print(json.dumps(out, allow_nan=False, sort_keys=True))


def dep_versions():
    return {
        d.metadata["Name"].lower(): d.version
        for d in metadata.distributions()
        if d.metadata["Name"].lower() != "qqman"
    }


def subprocess_snapshot():
    return json.loads(subprocess.check_output(
        [sys.executable, str(Path(__file__).resolve()), "--snapshot"],
        text=True, cwd=Path(__file__).resolve().parent,
    ))


def pip(*args):
    subprocess.check_call([sys.executable, "-m", "pip", *args])


def main():
    artifacts = Path(sys.argv[1]).resolve()
    wheel, = artifacts.glob("qqman-*.whl")
    sdist, = artifacts.glob("qqman-*.tar.gz")
    version = wheel.name.split("-")[1]
    baseline_version = metadata.version("qqman")
    assert baseline_version in ("1.1.0", "1.1.1")
    assert version.split(".")[0] == "2"
    baseline = subprocess_snapshot()
    before = dep_versions()
    print("Previous release installed with:", {k: before[k] for k in (
        "numpy", "pandas", "matplotlib"
    )}, flush=True)

    for artifact in (wheel, sdist):
        pip("install", "--upgrade", str(artifact))
        pip("check")
        assert metadata.version("qqman") == version
        assert dep_versions() == before, "Upgrade changed existing dependencies"
        assert subprocess_snapshot() == baseline, "Normal plotting behavior changed"
        print("Upgrade and 36 plot/API comparisons PASS:", artifact.name, flush=True)
        subprocess.check_call([sys.executable, "-c", "from qqman import qqman; import matplotlib.pyplot as plt; ax=plt.subplots()[1]; qqman.qqplot(['1e-7890', '1'], ax=ax); assert ax.collections[0].get_offsets()[0,1] == 7890"], cwd=Path(__file__).resolve().parent)
        pip("install", "qqman==" + baseline_version)
        pip("check")
        assert metadata.version("qqman") == baseline_version
        assert dep_versions() == before, "Downgrade changed existing dependencies"
        assert subprocess_snapshot() == baseline, "Previous release no longer matches"
        print("Downgrade to original PyPI release PASS", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "--snapshot":
        snapshot()
    else:
        main()
