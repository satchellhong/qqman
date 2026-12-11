"""Independent scientific and compatibility checks (not contributor tests)."""
import math
from pathlib import Path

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


def assoc(p, chroms=None):
    return pd.DataFrame({"CHR": [1]*len(p) if chroms is None else chroms,
                         "BP": list(range(len(p))), "P": p,
                         "SNP": ["rs%d" % i for i in range(len(p))]})


@pytest.mark.parametrize("n", [1, 2, 10, 11, 100, 1000])
def test_ppoints_reference(n):
    a = 0.375 if n <= 10 else 0.5
    np.testing.assert_allclose(ppoints(n), [(i-a)/(n+1-2*a) for i in range(1,n+1)], rtol=1e-14)


@pytest.mark.parametrize("kind", ["list", "array", "series", "dataframe", "file"])
def test_qq_valid_one_and_expected_quantiles(kind, tmp_path):
    p = [0.5, 1.0, 0.01, 0.0, -0.1, np.nan, 1.5, np.inf]
    df = assoc(p)
    path = tmp_path / "assoc.txt"
    df.to_csv(path, sep=" ", index=False, na_rep="NaN")
    inputs = {"list": p, "array": np.array(p), "series": df.P, "dataframe": df, "file": str(path)}
    fig, ax = plt.subplots()
    qqman.qqplot(inputs[kind], ax=ax)
    expected = [-math.log10((i-.375)/(3+1-.75)) for i in range(1,4)]
    observed = [2., -math.log10(.5), 0.]
    np.testing.assert_allclose(ax.collections[0].get_offsets(), np.column_stack((expected, observed)))


@pytest.mark.parametrize("p", [[.5], [1.], [.1,.1,.1]])
def test_qq_degenerate_axis(p):
    fig, ax = plt.subplots()
    qqman.qqplot(p, ax=ax)
    assert ax.get_xlim()[1] > ax.get_xlim()[0]
    assert ax.get_ylim()[1] > ax.get_ylim()[0]
    np.testing.assert_allclose(ax.collections[0].get_offsets()[:,1], -np.log10(np.sort(p)))


@pytest.mark.parametrize("p", [[], [0.0, -1, 2, np.nan, np.inf]])
def test_qq_no_valid_input(p):
    fig, ax = plt.subplots()
    with pytest.raises(ValueError, match="No p-values"):
        qqman.qqplot(p, ax=ax)


def test_qq_warns_about_zero_without_inventing_p(capsys):
    fig, ax = plt.subplots()
    qqman.qqplot([0., .000001, 1.], ax=ax)
    assert "underflow" in capsys.readouterr().out
    np.testing.assert_allclose(ax.collections[0].get_offsets()[:,1], [6., 0.])


def test_manhattan_invalid_p_preserves_valid_points(capsys):
    fig, ax = plt.subplots()
    qqman.manhattan(assoc([1., 0., .000001, -1., 2., np.nan, np.inf]), ax=ax)
    data = ax.collections[0].get_offsets()
    np.testing.assert_allclose(data.compressed(), [0., 0., 2., 6.])
    assert "underflow" in capsys.readouterr().out


@pytest.mark.parametrize("df,match", [(assoc([]), "empty"), (assoc([.1,.2],[1,None]), "chromosome"), (assoc([0.,2.]), "No valid p-values")])
def test_manhattan_invalid_input(df, match):
    fig, ax = plt.subplots()
    with pytest.raises(ValueError, match=match):
        qqman.manhattan(df, ax=ax)


@pytest.mark.parametrize("v", [0, -1, [], np.nan, np.inf, 1+2j])
def test_invalid_cmap_var(v):
    fig, ax = plt.subplots()
    with pytest.raises(ValueError, match="cmap_var"):
        qqman.manhattan(assoc([.1]), ax=ax, cmap_var=v)


@pytest.mark.parametrize("plot", [qqman.manhattan, qqman.qqplot])
def test_show_and_out_saves_first_and_closes_own_fig(plot, tmp_path, monkeypatch):
    other = plt.figure()
    path = tmp_path / "plot.png"
    def show():
        assert path.exists()
        plt.figure(other.number)
    monkeypatch.setattr(plt, "show", show)
    plot(assoc([.1,.01]), show=True, out=path)
    assert plt.get_fignums() == [other.number]
    assert path.read_bytes().startswith(b"\x89PNG")


@pytest.mark.parametrize("plot", [qqman.manhattan, qqman.qqplot])
@pytest.mark.parametrize("ext", ["png", "svg", "pdf"])
def test_formats(plot, ext, tmp_path):
    path = tmp_path / ("test." + ext)
    plot(assoc([.1,.01]), out=path)
    sig = {"png": b"\x89PNG", "svg": b"<?xml", "pdf": b"%PDF"}[ext]
    assert path.read_bytes().startswith(sig)


def test_original_issue_1():
    fig, ax = plt.subplots()
    labels = ["23", "24", "1", "10", "19", "2", "20", "21", "22", "3"]
    qqman.manhattan(assoc([.1]*len(labels), labels), ax=ax)
    assert [t.get_text() for t in ax.get_xticklabels()] == sorted(labels, key=int)
