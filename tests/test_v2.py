"""Independent checks for the new v2 public API and scientific semantics."""
from decimal import Decimal, localcontext
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from qqman import qqman, legacy
from qqman._science import bp_positions, significance, qq_coordinates


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def assoc(p, chr_=None, bp=None):
    return pd.DataFrame({"CHR": [1]*len(p) if chr_ is None else chr_,
                         "BP": list(range(1, len(p)+1)) if bp is None else bp,
                         "P": p, "SNP": ["rs%d" % i for i in range(len(p))]})


def points(ax):
    return np.concatenate([c.get_offsets() for c in ax.collections])


def test_r_reference_coordinates_and_median():
    df = assoc([.1,.01,.001,.0001,.00001,.2,.3,.4],
               [3,1,2,1,2,3,1,2], [100,100,900,200,100,300,10000,100])
    fig, ax = plt.subplots()
    qqman.manhattan(df, ax=ax)
    # Independent hand calculation from R qqman: previous normalized max,
    # then BP-min(BP)+1. Duplicate positions intentionally coincide.
    np.testing.assert_array_equal(points(ax)[:,0], [100,200,10000,10001,10001,10801,10802,11002])
    np.testing.assert_allclose(points(ax)[:,1], -np.log10([.01,.0001,.3,.00001,.4,.001,.1,.2]))
    np.testing.assert_array_equal(ax.get_xticks(), [200,10001,10902])
    assert [t.get_text() for t in ax.get_xticklabels()] == ['1','2','3']


def test_single_chromosome_bp_and_axis():
    fig, ax = plt.subplots()
    qqman.manhattan(assoc([.1,.01,.001], ['X']*3, [10000,100,200]), ax=ax)
    np.testing.assert_array_equal(points(ax)[:,0], [100,200,10000])
    assert ax.get_xlabel() == 'Chromosome X position (bp)'


def test_bp_extra_gap_and_categorical_order():
    df = assoc([.1,.2,.3,.4], ['2','X','2','X'], [100,90,150,100])
    df.CHR = pd.Categorical(df.CHR, categories=['X','2','1'])
    fig, ax = plt.subplots()
    qqman.manhattan(df, ax=ax, gap=50)
    np.testing.assert_array_equal(points(ax)[:,0], [90,100,151,201])
    assert [t.get_text() for t in ax.get_xticklabels()] == ['X','2']


@pytest.mark.parametrize('gap', [None,0,10,25])
def test_rank_mode_matches_legacy(gap):
    df = assoc([.1,.2,.3,.4,.5,.6], ['2','1','1','X','2','X'], [9,90,1,19,150,10])
    fig, (a,b) = plt.subplots(1,2)
    legacy.manhattan(df, ax=a, gap=10 if gap is None else gap)
    qqman.manhattan(df, ax=b, position_mode='rank', gap=gap)
    np.testing.assert_array_equal(points(a), points(b))
    np.testing.assert_array_equal(a.get_xticks(), b.get_xticks())
    assert a.get_xlim() == b.get_xlim()
    assert a.get_ylim() == b.get_ylim()


@pytest.mark.parametrize('kind', ['list','array','series','dataframe','file'])
def test_extreme_raw_p_values(kind, tmp_path):
    vals = ['1e-7890','1.23456e-400','5e-324','1e-100','0.999999999999999999','1']
    with localcontext() as ctx:
        ctx.prec = 60
        expected = [float(-Decimal(x).log10()) for x in vals]
    df = assoc(vals)
    path = tmp_path/'raw.assoc'
    df.to_csv(path, sep=' ', index=False)
    src = {'list':vals,'array':np.array(vals),'series':df.P,'dataframe':df,'file':path}[kind]
    fig, ax = plt.subplots()
    qqman.qqplot(src, ax=ax)
    np.testing.assert_allclose(points(ax)[:,1], expected, rtol=2e-14, atol=0)
    assert len(points(ax)) == len(vals)


@pytest.mark.parametrize('kind', ['dataframe','file'])
def test_extreme_manhattan(kind, tmp_path):
    vals = [Decimal('1e-7890'),Decimal('1.23456e-400'),Decimal('1')]
    df = assoc(vals)
    path = tmp_path/'extreme.assoc'
    df.to_csv(path, sep=' ', index=False)
    fig, ax = plt.subplots()
    qqman.manhattan(df if kind=='dataframe' else path, ax=ax)
    np.testing.assert_allclose(points(ax)[:,1], [7890,400-math.log10(1.23456),0], rtol=1e-14, atol=0)


@pytest.mark.parametrize('plot', [qqman.manhattan,qqman.qqplot])
def test_explicit_log_scale_and_zero_is_exact(plot):
    df = assoc([0,1000,8,4]).rename(columns={'P':'NEG_LOG10_P'})
    fig, ax = plt.subplots()
    plot(df, ax=ax, col_p='NEG_LOG10_P', p_scale='neg_log10')
    expected = [0,1000,8,4] if plot==qqman.manhattan else [1000,8,4,0]
    np.testing.assert_array_equal(points(ax)[:,1], expected)


@pytest.mark.parametrize('plot', [qqman.manhattan,qqman.qqplot])
def test_unknown_zero_fails_by_default(plot):
    fig, ax = plt.subplots()
    with pytest.raises(ValueError, match='unknown magnitude'):
        plot(assoc([.1,0]), ax=ax)
    assert len(ax.collections) == 0


@pytest.mark.parametrize('plot', [qqman.manhattan,qqman.qqplot])
def test_explicit_omit(plot,capsys):
    fig, ax = plt.subplots()
    plot(assoc([.1,0,.01]), ax=ax, zero_policy='omit')
    data = np.ma.asarray(ax.collections[0].get_offsets())
    assert 'underflow' in capsys.readouterr().out
    np.testing.assert_allclose(np.sort(data[:,1].compressed()),[1,2])


@pytest.mark.parametrize('bound', [None,0,-1,np.inf,np.nan,'bad'])
def test_censor_requires_known_bound(bound):
    with pytest.raises(ValueError, match='zero_upper_bound_log10'):
        significance(pd.Series([0.,.1]),'raw','censor',bound)


def test_censored_manhattan_preserves_positions():
    fig, ax = plt.subplots()
    qqman.manhattan(assoc([.01,0,.1],bp=[100,200,1000]),ax=ax,zero_policy='censor',zero_upper_bound_log10=300)
    assert ax.collections[0].get_offsets().mask[1].all()
    np.testing.assert_array_equal(ax.collections[1].get_offsets(),[[200,300]])
    assert 'Censored' in ax.get_legend().get_texts()[0].get_text()


def test_censored_qq_includes_censored_ranks():
    fig, ax = plt.subplots()
    qqman.qqplot([0,1e-10,0,.1,1],ax=ax,zero_policy='censor',zero_upper_bound_log10=300)
    expected = [-math.log10((i-.375)/(5+.25)) for i in range(1,6)]
    masked = ax.collections[0].get_offsets()
    assert masked.mask[:2].all()
    np.testing.assert_allclose(masked[2:],np.column_stack([expected[2:],[10,1,0]]))
    np.testing.assert_allclose(ax.collections[1].get_offsets(),np.column_stack([expected[:2],[300,300]]))


def test_censored_qq_unknown_rank_rejected():
    fig, ax = plt.subplots()
    with pytest.raises(ValueError,match='ranks are ambiguous'):
        qqman.qqplot(['1e-400',0,.1],ax=ax,zero_policy='censor',zero_upper_bound_log10=300)
    assert len(ax.collections)==0


@pytest.mark.parametrize('plot',[qqman.manhattan,qqman.qqplot])
def test_all_censored_supported(plot):
    fig, ax = plt.subplots()
    plot(assoc([0.,0.]),ax=ax,zero_policy='censor',zero_upper_bound_log10=1000)
    np.testing.assert_array_equal(ax.collections[1].get_offsets()[:,1],[1000,1000])
    assert ax.get_ylim()[1]>=1000


@pytest.mark.parametrize('scale,values',[('raw',[np.nan,np.inf,-.1,2]),('neg_log10',[np.nan,np.inf,-.1])])
def test_no_usable_values(scale,values):
    with pytest.raises(ValueError,match='No valid'):
        significance(pd.Series(values),scale,'raise',None)


@pytest.mark.parametrize('values', [[1+2j], ['oops']])
def test_invalid_non_numeric(values):
    with pytest.raises(ValueError):
        significance(pd.Series(values),'raw','raise',None)


def test_log_scale_censor_not_allowed():
    with pytest.raises(ValueError,match='raw'):
        significance(pd.Series([0,2]),'neg_log10','censor',300)


def test_bound_without_policy_rejected():
    with pytest.raises(ValueError,match='requires'):
        significance(pd.Series([0,2]),'raw','omit',300)


def test_bp_precision_failure_is_not_silent():
    with pytest.raises(ValueError,match='collapse'):
        bp_positions([np.array([2**63,2**63+1],dtype=np.uint64)],0)


def test_bp_coordinate_properties():
    rng=np.random.default_rng(77)
    for _ in range(30):
        groups=[np.sort(rng.integers(1,250000000,100)) for _ in range(5)]
        pos=bp_positions(groups,0).reshape(5,100)
        for i,group in enumerate(groups):
            np.testing.assert_array_equal(np.diff(pos[i]),np.diff(group))
            if i:
                assert pos[i,0]==pos[i-1,-1]+1


def test_large_data():
    rng=np.random.default_rng(90)
    n=100000
    df=assoc(10**(-rng.uniform(.01,50,n)),rng.integers(1,23,n),rng.integers(0,250000000,n))
    before=df.copy()
    fig,ax=plt.subplots()
    qqman.manhattan(df,ax=ax)
    np.testing.assert_allclose(points(ax)[:,1],-np.log10(df.sort_values(['CHR','BP']).P.to_numpy()))
    pd.testing.assert_frame_equal(df,before)
    fig,ax=plt.subplots()
    qqman.qqplot(df,ax=ax)
    np.testing.assert_allclose(points(ax)[:,1],-np.log10(np.sort(df.P.to_numpy())))


@pytest.mark.parametrize('header',['NEG_LOG10_P','neg_log_10_p_value','MLOG10P'])
@pytest.mark.parametrize('plot',[qqman.manhattan,qqman.qqplot])
def test_known_log_header_cannot_be_misread(header,plot):
    df=assoc([.1,.2]).rename(columns={'P':header})
    fig,ax=plt.subplots()
    with pytest.raises(ValueError,match='known log-p header'):
        plot(df,ax=ax,col_p=header)
    assert len(ax.collections)==0


def test_named_log_series_guard():
    fig,ax=plt.subplots()
    with pytest.raises(ValueError,match='known log-p header'):
        qqman.qqplot(pd.Series([.1,.2],name='NEG_LOG10_P'),ax=ax)


def test_decimal_near_one_precision():
    raw=['0.9999999','0.9999999999999999999999','1']
    log,_=significance(pd.Series(raw),'raw','raise',None)
    with localcontext() as ctx:
        ctx.prec=60
        expected=[float(-Decimal(p).log10()) for p in raw]
    np.testing.assert_allclose(log,expected,rtol=1e-14,atol=0)


def test_float_gap_cannot_hide_distinct_positions():
    with pytest.raises(ValueError,match='collapse'):
        bp_positions([np.array([2**53]),np.array([1,2,3])],0.0)


@pytest.mark.parametrize('plot',[qqman.manhattan,qqman.qqplot])
@pytest.mark.parametrize('ext,magic',[('png',b'\x89PNG'),('svg',b'<?xml'),('pdf',b'%PDF')])
def test_v2_save_correct_figure_and_format(plot,ext,magic,tmp_path):
    a,ax=plt.subplots()
    b,bx=plt.subplots()
    path=tmp_path/('figure.'+ext)
    plot(assoc([.1,.001]),ax=ax,out=path)
    assert path.read_bytes().startswith(magic)
    assert a.number in plt.get_fignums() and b.number in plt.get_fignums()
    assert len(ax.collections)==1 and not bx.collections


@pytest.mark.parametrize('plot',[qqman.manhattan,qqman.qqplot])
def test_v2_show_save_and_figure_ownership(plot,tmp_path,monkeypatch):
    other=plt.figure()
    path=tmp_path/'figure.png'
    def show():
        assert path.exists()
        plt.figure(other.number)
    monkeypatch.setattr(plt,'show',show)
    plot(assoc([.1,.01]),show=True,out=path)
    assert plt.get_fignums()==[other.number]


def test_v2_custom_columns_and_input_preserved():
    df=assoc([.01,.1,.001],[2,1,1],[10,1,3]).rename(columns={'CHR':'IND','BP':'LOG_P','P':'pv'})
    before=df.copy(deep=True)
    fig,ax=plt.subplots()
    qqman.manhattan(df,ax=ax,col_chr='IND',col_bp='LOG_P',col_p='pv')
    np.testing.assert_allclose(points(ax),[[1,1],[3,3],[4,2]])
    pd.testing.assert_frame_equal(df,before)


def test_v2_cli(tmp_path):
    import os
    import subprocess
    import sys
    path=tmp_path/'plink.glm.linear'
    assoc(['0','8','7890'],[1,1,2],[10,50,3]).rename(columns={'P':'NEG_LOG10_P'}).to_csv(path,sep=' ',index=False)
    env=os.environ.copy()
    env['MPLBACKEND']='Agg'
    output=tmp_path/'output.png'
    result=subprocess.run([sys.executable,'-m','qqman.qqman','--assoc',str(path),'--plot','manhattan','--out',str(output),'--col-p','NEG_LOG10_P','--p-scale','neg_log10'],env=env,capture_output=True,text=True)
    assert result.returncode==0,result.stderr
    assert output.read_bytes().startswith(b'\x89PNG')
    bad=subprocess.run([sys.executable,'-m','qqman.qqman','--assoc',str(path),'--plot','qqplot','--col-p','NEG_LOG10_P'],env=env,capture_output=True,text=True)
    assert bad.returncode!=0 and 'known log-p header' in bad.stderr
