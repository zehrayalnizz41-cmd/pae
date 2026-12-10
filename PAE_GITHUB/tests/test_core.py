import numpy as np
import pytest
from pae import combine, backtest, local_whittle

def test_prior():
    _,w=combine([1,2],[1,0],1,36)
    np.testing.assert_allclose(w,[np.e/(np.e+1),1/(np.e+1)])

def test_dynamic():
    e=np.tile([1.,2.],(24,1)); _,w=combine([1,2],[1,0],0,12,e)
    v=1/(np.array([1.,4.])+2.5e-6); v/=v.sum()
    np.testing.assert_allclose(w,.9*v+.05)

def test_no_leakage():
    o=np.arange(40); f=np.column_stack([o,o+1]); y=o.astype(float)
    a,w=backtest(o,o+3,y,f,[1,0],.5,3)
    y[20:]+=100
    b,z=backtest(o,o+3,y,f,[1,0],.5,3)
    np.testing.assert_allclose(a[:23],b[:23]); np.testing.assert_allclose(w.sum(axis=1),1)
    assert (w>=0).all()

def test_window():
    e=np.ones((30,2)); e[:6,0]=100
    np.testing.assert_allclose(combine([1,2],[1,0],0,1,e)[1],[.5,.5])

def test_lw():
    y=np.random.default_rng(42).normal(size=2048)
    assert abs(local_whittle(y))<.3

def test_invalid():
    with pytest.raises(ValueError): combine([1,2],[1],.5,1)
