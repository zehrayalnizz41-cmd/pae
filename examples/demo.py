import numpy as np
from pae import backtest
rng = np.random.default_rng(42)
o = np.arange(60)
y = rng.normal(size=60)
f = rng.normal(size=(60, 3))
pred, weights = backtest(o, o+3, y, f, [True, False, True], .6, 3)
print('Last forecast:', pred[-1], 'Weights:', weights[-1])
