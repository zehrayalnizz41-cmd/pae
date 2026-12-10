clear all
set more off
adopath ++ "."
set obs 40
gen origin=_n-1
gen h=3
gen target=origin+h
gen actual=origin
gen f1=origin
gen f2=origin+1
pae actual f1 f2, origin(origin) target(target) horizon(h) fractional(f1) d(.5) generate(p) weights(w)
assert abs(w1+w2-1)<1e-12
assert w1>=0 & w2>=0
assert abs(w1-exp(.5*ln(4)/ln(37))/(1+exp(.5*ln(4)/ln(37))))<1e-12 in 1
replace actual=actual+100 in 21/l
pae actual f1 f2, origin(origin) target(target) horizon(h) fractional(f1) d(.5) generate(p2)
assert abs(p-p2)<1e-12 in 1/23
set seed 42
clear
set obs 2048
gen t=_n
gen y=rnormal()
pae_lw y, time(t)
assert abs(r(d))<.3
display "PAE smoke tests passed"
