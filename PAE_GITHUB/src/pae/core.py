"""Forecast combination with explicit information availability."""
import numpy as np


def local_whittle(y, *, lower=-0.45, upper=0.95, step=0.01, bandwidth=None):
    """Grid-based LW estimate; supply only observations available at calibration."""
    y = np.asarray(y, dtype=float)
    if y.ndim != 1 or len(y) < 16 or not np.isfinite(y).all() or np.ptp(y) == 0:
        raise ValueError("Require a finite nonconstant series of at least 16 observations")
    n = len(y)
    m = int(np.sqrt(n)) if bandwidth is None else bandwidth
    if not isinstance(m, (int, np.integer)) or not 2 <= m < n/2:
        raise ValueError("Invalid bandwidth")
    if not np.isfinite([lower, upper, step]).all() or step <= 0 or lower >= upper:
        raise ValueError("Invalid search grid")
    freq = 2*np.pi*np.arange(1,m+1)/n
    period = abs(np.fft.fft(y-y.mean())[1:m+1])**2/(2*np.pi*n)
    grid = np.arange(lower, upper+step*1e-8, step)
    power = np.mean(period[None,:]*freq[None,:]**(2*grid[:,None]),axis=1)
    if np.any(power <= 0):
        raise ValueError("Degenerate low-frequency spectrum")
    return float(grid[np.argmin(np.log(power)-2*grid*np.log(freq).mean())])


def combine(forecasts, fractional, d, h, errors=None, *, alpha=1., window=24, min_history=10, shrinkage=.1, reference_horizon=36):
    """Return (combined forecast, weights). Errors must be realized, matched,
    chronological rows, oldest first, for the same series and horizon.
    """
    f = np.asarray(forecasts, dtype=float)
    mask = np.asarray(fractional)
    if f.ndim != 1 or not f.size or not np.isfinite(f).all() or mask.shape != f.shape or not np.isin(mask,[0,1]).all():
        raise ValueError("Invalid forecasts or fractional mask")
    if not np.isfinite([d,h,alpha,shrinkage,reference_horizon]).all() or h<=0 or reference_horizon<=0 or alpha<0 or not 0<=shrinkage<=1:
        raise ValueError("Invalid parameters")
    if not isinstance(window,int) or not isinstance(min_history,int) or not 1<=min_history<=window:
        raise ValueError("Invalid history settings")
    logits = alpha*mask.astype(float)*np.clip(d,0,1)*np.log1p(h)/np.log1p(reference_horizon)
    q = np.exp(logits-logits.max()); p=q/q.sum(); w=p.copy()
    if errors is not None:
        e=np.asarray(errors,dtype=float)
        if e.ndim!=2 or e.shape[1]!=f.size or not np.isfinite(e).all():
            raise ValueError("Errors must be a finite matched matrix")
        if len(e)>=min_history:
            mse=np.mean(e[-window:]**2,axis=0)
            if not np.isfinite(mse).all(): raise ValueError("MSE overflow")
            floor=max(1e-6*mse.mean(),1e-10)
            v=p/(mse+floor); v/=v.sum()
            w=(1-shrinkage)*v+shrinkage*p
    return float(w@f), w


def backtest(origins, targets, actual, forecasts, fractional, d, h, **kwargs):
    """Combine one series/horizon in increasing origin order. Integer period
    indices; targets must equal origins+h. NaN actuals are not yet observed.
    """
    o,t,y,f=map(np.asarray,(origins,targets,actual,forecasts))
    if o.ndim!=1 or t.shape!=o.shape or y.shape!=o.shape or f.ndim!=2 or len(f)!=len(o) or not len(o) or not np.isfinite(o).all() or not np.isfinite(t).all() or not np.all(o==np.floor(o)) or not np.all(t==o+h) or np.any(np.diff(o)<=0) or np.isinf(y).any():
        raise ValueError("Invalid chronological panel for a single series/horizon")
    predictions=[]; weights=[]
    for i, origin in enumerate(o):
        known=(t<=origin)&np.isfinite(y)
        errors=y[known,None]-f[known]
        pred,w=combine(f[i],fractional,d,h,errors,**kwargs)
        predictions.append(pred); weights.append(w)
    return np.asarray(predictions),np.asarray(weights)
