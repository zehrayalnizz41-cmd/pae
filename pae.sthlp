{smcl}
{title:PAE — Persistence-Adaptive Ensemble}
{p 4 4 2}
Version 0.1.3. Requires Stata 16 or later. Tested in StataNow 19.5.
{p_end}

{title:Syntax}
{p 8 12 2}
{cmd:pae} actual forecastvars, {cmd:origin(}{it:var}{cmd:)}
{cmd:target(}{it:var}{cmd:)} {cmd:horizon(}{it:var}{cmd:)}
{cmd:generate(}{it:newvar}{cmd:)}
[{cmd:fractional(}{it:varlist}{cmd:)} {cmd:d(}{it:#}{cmd:)}
{cmd:dvar(}{it:var}{cmd:)} {cmd:by(}{it:var}{cmd:)}
{cmd:alpha(}{it:#}{cmd:)} {cmd:window(}{it:#}{cmd:)}
{cmd:minobs(}{it:#}{cmd:)} {cmd:shrinkage(}{it:#}{cmd:)}
{cmd:weights(}{it:stub}{cmd:)}]
{p_end}

{title:Description}
{p 4 4 2}
Combines supplied forecasts, not fitted base models. One row per
group, horizon and forecast origin. Integer target must equal origin
plus horizon. Actual is the target realization and may be missing.
Forecasts must be complete. Historical errors are eligible only when
target <= current origin. The latest matched window is used. Actuals
must be available at target; publication delays and revisions are
not modeled.
{p_end}

{p 4 4 2}
Prior weights are proportional to exp(alpha * fractional indicator *
clip(d,0,1) * ln(1+h)/ln(37)). Performance weights are proportional
to prior/(MSE+epsilon), with epsilon=max(1e-6*mean(MSE),1e-10).
Final weights shrink toward prior. Before minobs realized errors,
use prior only.
{p_end}

{p 4 4 2}
Defaults: d=0, alpha=1, window=24, minobs=10, shrinkage=.1. dvar
overrides d; users must estimate d without future information.
weights(stub) creates stub1, stub2, etc. by() separates series. See
{help pae_lw}.
{p_end}

{title:Author}
{p 4 4 2}
Zehra Yalniz.
{p_end}


{title:Example}
{p 8 12 2}
{cmd:pae actual f1 f2, origin(origin) target(target) horizon(h)
fractional(f1) d(.5) generate(pred) weights(w)}
{p_end}

{p 4 4 2}
Use integer time units consistent with horizon. Include calibration
forecast rows when historical errors are needed. Missing actuals are
allowed; missing forecasts are not.
{p_end}

{title:Stored results}
{p 4 4 2}
{cmd:r(models)}: number of supplied forecasts.
{p_end}

