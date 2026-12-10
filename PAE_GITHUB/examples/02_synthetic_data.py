import numpy as np
from pae import backtest, local_whittle
rng=np.random.default_rng(42)
y=np.cumsum(rng.normal(size=300)); o=np.arange(100,299); t=o+1
f=np.column_stack([y[o], .8*y[o]+.2*y[:100].mean()]); d=local_whittle(y[:100]); pred,w=backtest(o,t,y[t],f,[1,0],d,1)
print('d:',d,'RMSE:',np.sqrt(np.mean((y[t]-pred)**2)), 'last weights:',w[-1])
