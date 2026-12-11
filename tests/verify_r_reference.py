"""Differential test against actual pinned R qqman, not a Python reimplementation."""
from pathlib import Path
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from qqman import qqman


def main():
    upstream = Path(sys.argv[1]).resolve()
    runner = Path(__file__).with_name("capture_r_reference.R").resolve()
    rng = np.random.default_rng(802)
    cases = [
        ([1], [100]),
        ([4,4,4], [9000,100,101]),
        ([3,1,2,1,2,3,1,2], [100,100,900,200,100,300,10000,100]),
        ([1,22,5,22,1,5], [10,50000,3,80000,10,3]),
    ]
    for _ in range(6):
        cases.append((rng.choice([1,3,5,22],100),rng.integers(1,250000000,100)))
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for i, (chrom, bp) in enumerate(cases):
            n = len(chrom)
            # Stable unique probabilities; round-trip decimal input to R.
            df = pd.DataFrame({"CHR":chrom,"BP":bp,"P":10**(-rng.uniform(.01,50,n)),
                               "SNP":["rs%d"%j for j in range(n)]})
            input_, output_, ticks_, qq_ = [root/(s+".csv") for s in ("input","output","ticks","qq")]
            df.to_csv(input_, index=False)
            subprocess.check_call(["Rscript","--vanilla",str(runner),str(upstream),
                                   str(input_),str(output_),str(ticks_),str(qq_)])
            fig, ax = plt.subplots()
            qqman.manhattan(df, ax=ax)
            actual = np.concatenate([c.get_offsets() for c in ax.collections])
            ref = pd.read_csv(output_).to_numpy()
            np.testing.assert_array_equal(actual[:,0], ref[:,0])
            np.testing.assert_allclose(actual[:,1], ref[:,1], rtol=2e-14, atol=1e-14)
            if len(set(chrom)) > 1:
                np.testing.assert_array_equal(ax.get_xticks(), pd.read_csv(ticks_)["tick"].to_numpy())
            plt.close(fig)
            fig, ax = plt.subplots()
            qqman.qqplot(df, ax=ax)
            np.testing.assert_allclose(ax.collections[0].get_offsets(), pd.read_csv(qq_).to_numpy(),
                                       rtol=2e-14, atol=1e-14)
            plt.close(fig)
            print("R differential fixture", i+1, "PASS")
    print("Actual R qqman + stats::ppoints comparison: 10/10 PASS")


if __name__ == "__main__":
    main()
