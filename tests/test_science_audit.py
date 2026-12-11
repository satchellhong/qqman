"""Scientific edge-case and backward-compatibility checks."""
import math
from decimal import Decimal, localcontext

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from qqman import legacy as qqman
from qqman.biostats import ppoints


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def assoc(p, bp=None, chrom=None):
    return pd.DataFrame({"CHR": [1]*len(p) if chrom is None else chrom,
                         "BP": list(range(len(p))) if bp is None else bp,
                         "P": p, "SNP": ["rs%d" % i for i in range(len(p))]})


@pytest.mark.parametrize("n", [1, 2, 3, 9, 10, 11, 100, 1000])
def test_reference_probabilities(n):
    a = Decimal(3)/8 if n <= 10 else Decimal(1)/2
    with localcontext() as ctx:
        ctx.prec = 60
        oracle = [float((Decimal(i)-a)/(Decimal(n)+1-2*a)) for i in range(1, n+1)]
    actual = ppoints(n)
    np.testing.assert_allclose(actual, oracle, rtol=1e-14, atol=0)
    np.testing.assert_allclose(actual + actual[::-1], 1, rtol=1e-14, atol=0)
    assert np.all(np.diff(actual) > 0)
    assert np.all((actual > 0) & (actual < 1))


@pytest.mark.parametrize("kind", ["list", "array", "series", "dataframe", "file"])
def test_qq_extreme_finite_p_values(kind, tmp_path):
    # Binary64 subnormal values are valid; do not clip them to normal tiny.
    values = [1., 1e-300, 1e-100, 0.1, float.fromhex("0x0.0000000000001p-1022"), 1e-20]
    df = assoc(values)
    path = tmp_path / "assoc.txt"
    df.to_csv(path, sep=" ", index=False)
    source = {"list": values, "array": np.array(values), "series": df.P,
              "dataframe": df, "file": str(path)}[kind]
    fig, ax = plt.subplots()
    qqman.qqplot(source, ax=ax)
    data = np.asarray(ax.collections[0].get_offsets())
    expected_y = [-math.log10(p) for p in sorted(values)]
    np.testing.assert_allclose(data[:, 1], expected_y, rtol=1e-14, atol=1e-14)
    assert np.isfinite(data).all()
    assert np.all(np.diff(data[:, 0]) < 0)
    assert np.all(np.diff(data[:, 1]) <= 0)
    ref = ax.lines[0]
    np.testing.assert_array_equal(ref.get_xdata(), ref.get_ydata())


@pytest.mark.parametrize("kind", ["dataframe", "file"])
def test_manhattan_extreme_values_and_thresholds(kind, tmp_path):
    values = [1e-300, 1., 5e-8, 1e-5, float.fromhex("0x0.0000000000001p-1022")]
    df = assoc(values, [20, 10, 40, 30, 50], [2, 1, 1, 2, 2])
    path = tmp_path / "assoc.txt"
    df.to_csv(path, sep=" ", index=False)
    fig, ax = plt.subplots()
    qqman.manhattan(df if kind == "dataframe" else str(path), ax=ax)
    expected = [1., 5e-8, 1e-300, 1e-5, values[-1]]
    data = np.concatenate([c.get_offsets() for c in ax.collections])
    np.testing.assert_allclose(data[:,1], [-math.log10(p) for p in expected], rtol=1e-14, atol=1e-14)
    assert np.all(np.diff(data[:,0]) > 0)
    np.testing.assert_allclose([line.get_ydata()[0] for line in ax.lines], [5., -math.log10(5e-8)])
    assert ax.get_ylim()[1] >= max(data[:,1])


@pytest.mark.parametrize("names", [("IND", "BP", "P"), ("LOG_P", "BP", "P"),
                                   ("CHR", "IND", "LOG_P"), ("LOG_P", "IND", "P")])
def test_custom_column_names_do_not_collide(names):
    df = assoc([.01, .1, .001], [2,1,3], [2,1,1])
    df = df.rename(columns=dict(zip(["CHR","BP","P"], names)))
    before = df.copy(deep=True)
    fig, ax = plt.subplots()
    qqman.manhattan(df, ax=ax, col_chr=names[0], col_bp=names[1], col_p=names[2])
    assert [t.get_text() for t in ax.get_xticklabels()] == ["1", "2"]
    np.testing.assert_allclose(np.concatenate([c.get_offsets()[:,1] for c in ax.collections]), [1,3,2])
    pd.testing.assert_frame_equal(df, before)


@pytest.mark.parametrize("bp", [[2.9,2.1,2.5], np.array([2**63+2,2**63,2**63+1], dtype=np.uint64)])
def test_position_order_without_truncation_or_overflow(bp):
    fig, ax = plt.subplots()
    qqman.manhattan(assoc([.001,.1,.01], bp), ax=ax)
    np.testing.assert_allclose(ax.collections[0].get_offsets()[:,1], [1,2,3])


@pytest.mark.parametrize("bp", [[-1, 1], [np.nan,1], [np.inf,1], [1+1j,2]])
def test_bad_positions_fail_explicitly(bp):
    fig, ax = plt.subplots()
    with pytest.raises(ValueError, match="Positions|real numbers"):
        qqman.manhattan(assoc([.1,.2], bp), ax=ax)


@pytest.mark.parametrize("gap", [-1, np.nan, np.inf])
def test_bad_gaps_rejected(gap):
    fig, ax = plt.subplots()
    with pytest.raises(ValueError, match="gap"):
        qqman.manhattan(assoc([.1,.2], chrom=[1,2]), ax=ax, gap=gap)


@pytest.mark.parametrize("plot", [qqman.manhattan, qqman.qqplot])
def test_complex_p_values_rejected(plot):
    fig, ax = plt.subplots()
    with pytest.raises(ValueError, match="real numbers"):
        plot(assoc([0.1+0.2j, 0.1]), ax=ax)


def test_nullable_p_and_custom_order():
    df = assoc([.1, .2, .3, .4], chrom=["X", "10", "2", "X"])
    df["CHR"] = pd.Categorical(df.CHR, categories=["X", "2", "10", "MT"])
    df["P"] = pd.Series([.1, pd.NA, .3, .4], dtype="Float64")
    fig, ax = plt.subplots()
    qqman.manhattan(df, ax=ax)
    assert [t.get_text() for t in ax.get_xticklabels()] == ["X", "2", "10"]
    fig, ax = plt.subplots()
    qqman.qqplot(df, ax=ax)
    np.testing.assert_allclose(ax.collections[0].get_offsets()[:,1], -np.log10([.1,.3,.4]))


def test_large_association_dataset():
    n = 100000
    rng = np.random.default_rng(82)
    p = np.power(10., -rng.uniform(0.01, 40., n))
    chrom = rng.integers(1, 23, n)
    bp = rng.integers(0, 250000000, n)
    df = assoc(p, bp, chrom)
    fig, ax = plt.subplots()
    qqman.manhattan(df, ax=ax)
    assert sum(len(c.get_offsets()) for c in ax.collections) == n
    expected = -np.log10(df.sort_values(["CHR","BP"])["P"].to_numpy())
    np.testing.assert_allclose(np.concatenate([c.get_offsets()[:,1] for c in ax.collections]), expected, rtol=1e-14, atol=0)
    fig, ax = plt.subplots()
    qqman.qqplot(df, ax=ax)
    np.testing.assert_allclose(ax.collections[0].get_offsets()[:,1], -np.log10(np.sort(p)), rtol=1e-14, atol=0)
