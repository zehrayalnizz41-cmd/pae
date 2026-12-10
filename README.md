# Persistence-Adaptive Ensemble (PAE)

**Author:** Zehra Yalnız · **Version:** 0.1.0 (development release)

PAE combines externally generated forecasts using fractional persistence, forecast horizon and realized historical forecast accuracy. It is based on Section 3.13 of the manuscript *Modeling and Forecasting Inflation Persistence in BRICS-T Economies: Fractional Integration and Machine Learning Approaches*.

## Installation

From the repository root:

```bash
python -m pip install .
```

## Example

```python
from pae import combine
prediction, weights = combine([2.1, 2.5], [True, False], d=0.6, h=12)
print(prediction, weights)
```

The fractional mask identifies models incorporating fractional integration or fractional features. Supply any number of aligned base forecasts. PAE does not train those base models.

## Method

For model j, q_j = exp(alpha * fractional_j * clip(d,0,1) * log(1+h)/log(37)). Normalize q to obtain prior p. Using the last 24 matched realized error rows, compute MSE_j and epsilon = max(1e-6 * mean(MSE), 1e-10). Normalize p_j/(MSE_j+epsilon) to obtain v. Final weights are 0.9*v + 0.1*p; with fewer than 10 error rows use p. The combined forecast is the weighted sum. At d=0 the default rule reduces to the Dynamic Ensemble.

Defaults reproduce the manuscript specification. The configurable reference horizon (36) and arbitrary model count are software generalizations. `local_whittle` provides a grid-based estimator; fit it only on calibration data. It is not exact local Whittle and does not correct structural breaks.

`combine` accepts a chronological matrix of already realized errors (rows are matched across models). `backtest` enforces target <= origin for one series and horizon using integer period indices; call separately for each series/horizon. Actuals must be available at their target dates; delayed releases or revisions require external availability handling. Missing forecasts are rejected rather than silently reweighted.

## Stata installation

Download or clone this repository. In Stata, run `net install pae, from("PATH_TO_REPOSITORY/stata")` using the actual local path. Then run `help pae` and `help pae_lw`. Stata command version: 0.1.3; Local Whittle command version: 0.1.2. Tested on StataNow 19.5; declared minimum Stata 16 has not been directly tested.

## Validation and reproduction

See [validation report](docs/validation_report.md). The Stata implementation passed synthetic parity and combination-stage replication against original BRICS-T forecasts. The underlying empirical inputs are not distributed. Results do not establish universal forecasting superiority.

Run the Stata scripts from their respective directories: `do pae_test.do` and `do pae_validation.do` in `validation/`; `do pae_simulation.do 100` in `simulations/monte_carlo/`; `do pae_sensitivity.do 20` in `simulations/sensitivity/`. The simulation directories contain the corresponding synthetic results. Running scripts may overwrite output files. The duplicate ado files are included for standalone reproducibility.

## Python tests

```bash
python -m pip install -e '.[test]'
python -m pytest
```

## Citation

See CITATION.cff. Python version 0.1.0; Stata version 0.1.3. License: MIT.
