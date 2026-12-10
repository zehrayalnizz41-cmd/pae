* 1. Reproducible simulation settings
version 16.0
set more off
args reps
if "`reps'"=="" local reps 2
set seed 42
adopath ++ "."
* 2. Finite-start fractional process and forecasting helpers
capture mata: mata drop pae_sim_data()
capture mata: mata drop pae_frac_filter()
capture mata: mata drop pae_frac_predict()
mata:
void pae_sim_data(real scalar n, real scalar d)
{
 real colvector e,c,y
 real scalar i,j,b
 b=300
 e=rnormal(n+b,1,0,1); c=J(n+b,1,1); y=J(n+b,1,0)
 for(j=2;j<=rows(c);j++) c[j]=c[j-1]*(j-2+d)/(j-1)
 for(i=1;i<=rows(y);i++) y[i]=c[|1\i|]'*e[(i:-(0::(i-1)))]
 st_store(.,"y",y[|b+1\b+n|])
}
real colvector pae_frac_filter(real colvector y, real scalar d)
{
 real colvector c,z
 real scalar i,j,n
 n=rows(y); c=J(n,1,1); z=J(n,1,0)
 for(j=2;j<=n;j++) c[j]=c[j-1]*(j-2+d)/(j-1)
 for(i=1;i<=n;i++) z[i]=c[|1\i|]'*y[(i:-(0::(i-1)))]
 return(z)
}
real colvector pae_frac_predict(real colvector e, real scalar d, real scalar h)
{
 real colvector c,z
 real scalar i,j,n
 n=rows(e); c=J(n+h,1,1); z=J(n,1,0)
 for(j=2;j<=rows(c);j++) c[j]=c[j-1]*(j-2+d)/(j-1)
 for(i=1;i<=n;i++) z[i]=c[|h+1\h+i|]'*e[(i:-(0::(i-1)))]
 return(z)
}
end
* 3. Output schema and scenario loop
tempname handle
postfile `handle' int n double d int rep h str16 model double dh rmse mae mase u2 using "pae_mc_results.dta", replace
foreach n in 250 500 1000 {
 foreach d in -.2 0 .2 .4 .6 .8 {
  forvalues rep=1/`reps' {
   quietly {
    clear
    set obs `n'
    gen double y=.
    gen long t=_n
    mata: pae_sim_data(`n',`d')
    * Calibration and evaluation boundaries
    local split=floor(`n'/2)
    local start=`split'+floor(`n'/5)
    * Estimate persistence using calibration data only
    pae_lw y if t<=`split', time(t)
    local dh=r(d)
    summarize y if t<=`split', meanonly
    local mu=r(mean)
    gen double z=y-`mu'
    gen double zz=z*z[_n-1] if t<=`split'
    gen double zl=z[_n-1]^2 if t<=`split'
    summarize zz, meanonly
    local num=r(sum)
    summarize zl, meanonly
    local phi=max(-.99,min(.99,`num'/max(r(sum),1e-12)))
    gen double diff=abs(y-y[_n-1]) if t<=`split'
    summarize diff, meanonly
    local scale=r(mean)
    * Fractional differencing and base forecasts
    gen double innov=.
    mata: st_store(.,"innov",pae_frac_filter(st_data(.,"z"),-(`dh')))
    * 4. Horizon-specific rolling forecasts and evaluation
    foreach h in 1 3 6 12 24 36 {
     preserve
     gen double frac=.
     mata: st_store(.,"frac",pae_frac_predict(st_data(.,"innov"),`dh',`h'):+`mu')
     gen double ar=`mu'+(`phi')^`h'*z
     gen double naive=y
     gen double avg=`mu'
     gen double actual=y[_n+`h']
     gen long origin=t
     gen long target=t+`h'
     gen int horizon=`h'
     keep if t>=`split' & target<=`n'
     * Combine forecasts using realized historical errors
     pae actual frac ar naive avg, origin(origin) target(target) horizon(horizon) fractional(frac) d(`dh') generate(pae)
     * Combine forecasts using realized historical errors
     pae actual frac ar naive avg, origin(origin) target(target) horizon(horizon) fractional(frac) d(0) generate(dynamic)
     * Combine forecasts using realized historical errors
     pae actual frac ar naive avg, origin(origin) target(target) horizon(horizon) d(0) shrinkage(0) generate(inverse)
     gen double equal=(frac+ar+naive+avg)/4
     gen double sq=(actual-naive)^2 if origin>=`start'
     summarize sq, meanonly
     local base=sqrt(r(mean))
     drop sq
     * 5. Score forecasts on the evaluation sample
     foreach model in naive equal inverse dynamic pae {
      gen double sq=(actual-`model')^2 if origin>=`start'
      gen double ae=abs(actual-`model') if origin>=`start'
      summarize sq, meanonly
      local rmse=sqrt(r(mean))
      summarize ae, meanonly
      local mae=r(mean)
      post `handle' (`n') (`d') (`rep') (`h') ("`model'") (`dh') (`rmse') (`mae') (`mae'/`scale') (`rmse'/`base')
      drop sq ae
     }
     restore
    }
   }
  }
  display "Completed n=`n', d=`d', reps=`reps'"
 }
}
* 6. Save detailed and aggregate results
postclose `handle'
use "pae_mc_results.dta", clear
export delimited using "pae_mc_results.csv", replace
preserve
collapse (mean) rmse mae mase u2, by(model)
list, noobs
export delimited using "pae_mc_summary.csv", replace
restore
