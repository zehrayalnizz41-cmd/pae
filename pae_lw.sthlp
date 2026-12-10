{smcl}
{title:Local Whittle grid estimator}
{p 8 12 2}
{cmd:pae_lw} series {ifin}, {cmd:time(}{it:var}{cmd:)}
[{cmd:bandwidth(}{it:#}{cmd:)}]
{p_end}

{p 4 4 2}
Requires at least 16 consecutive, complete observations. Default
bandwidth floor(sqrt(N)). Grid -0.45 to 0.95 in steps of 0.01.
Returns r(d). Use only calibration observations. Conventional Local
Whittle estimates outside the stationary range require caution.
{p_end}

