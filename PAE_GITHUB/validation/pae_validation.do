version 16.0
clear all
set more off
adopath ++ "."
import delimited using "pae_parity.csv", clear asdouble
pae actual f1 f2 f3, origin(origin) target(target) horizon(h) by(groupid) fractional(f1 f3) dvar(d) generate(pred) weights(w)
assert !missing(pred,w1,w2,w3)
assert abs(pred-expected)<1e-10
forvalues j=1/3 {
 assert abs(w`j'-ew`j')<1e-10
}
assert abs(w1+w2+w3-1)<1e-12
display "Python-Stata parity passed: 600 rows"
