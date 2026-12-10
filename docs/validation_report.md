# PAE validation report

PAE combines supplied forecasts, rather than estimating base forecasting models. Prior weights are proportional to exp(alpha * fractional indicator * clip(d,0,1) * log(1+h)/log(37)). With sufficient realized matched history, normalize prior/(MSE+epsilon), where epsilon=max(1e-6*mean(MSE),1e-10), then shrink toward the prior. Defaults: alpha=1, window=24, minobs=10, shrinkage=.1. Only targets no later than the current origin are eligible; release delays and revisions are not modeled.

## Monte Carlo
Finite-start ARFIMA(0,d,0), 300 burn-in, n=250,500,1000; d=-.2,0,.2,.4,.6,.8; 100 repetitions per cell, seed 42; six horizons (1,3,6,12,24,36). Calibration uses the first half; evaluation begins after another floor(n/5) periods. Four base forecasts: fractional filter with estimated Local Whittle d, AR(1), naive and calibration mean. The d>=.5 designs are nonstationary; conventional Local Whittle interpretation requires caution. 1,800 series and 54,000 model-horizon records. U2 in the files denotes RMSE relative to naive RMSE, not a claim of equivalence to every Theil U2 definition. MASE uses calibration one-step naive absolute differences.

Mean RMSE: PAE 1.323019, dynamic 1.329674, inverse 1.324767, equal 1.444022, naive 1.605987. PAE has the lowest mean RMSE in this design; its mean MASE exceeds one. Paired t-tests average gains across horizons within each independent series; see ../simulations/monte_carlo/paired_tests.csv. The mean gain over inverse is small and PAE wins only 40.36% of series-horizon comparisons. Results do not establish universal superiority. Pooled inference describes the chosen scenario mix.

## Sensitivity
20 repetitions per cell, 360 series, 13 one-at-a-time configurations, 28,080 records. Alpha=3 gives lowest mean RMSE (1.318547 versus default 1.325638). Defaults retained to match original method; no claim of optimal tuning. Window 24 performs best among tested windows; minobs 5 and 10 have identical reported aggregate scores. Shrinkage zero improves mean RMSE in this design.

## Empirical replication
Six BRICS-T countries, eight base models, six horizons. 1,255 validation and 1,587 test rows. Author's Stata run passed all prediction and weight assertions: 1,587 predictions and 12,696 weights at tolerance 1e-10; maximum differences 2.6645352591e-15 and 1.66533453694e-16. Weights nonnegative and sum to one within 1e-12. This verifies combination-stage replication, not independent re-estimation of the base models. Synthetic parity also passed 600 rows in the author's Stata run. The Stata package passed installation and functional smoke tests in StataNow 19.5. Stata 16 compatibility has not been directly tested. The empirical inputs are not distributed in this repository.
