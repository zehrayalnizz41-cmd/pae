*! version 0.1.2 10dec2026 Zehra Yalniz
program define pae_lw, rclass
    version 16.0
    syntax varname(numeric) [if] [in], TIME(varname numeric) [Bandwidth(integer 0)]
    marksample touse, novarlist
    preserve
    quietly keep if `touse'
    sort `time'
    quietly assert !missing(`varlist',`time')
    quietly assert `time'==`time'[_n-1]+1 if _n>1
    if _N<16 error 2001
    tempname result
    mata: st_numscalar("`result'",pae_lw_calc(st_data(.,"`varlist'"),`bandwidth'))
    restore
    di as txt "Local Whittle d = " as res %9.4f scalar(`result')
return scalar d=scalar(`result')
end
mata:
real scalar pae_lw_calc(real colvector y, real scalar m)
{
    real scalar n,j,d,best,obj,estimate
    real colvector t,lam,periodogram
    n=rows(y)
    if(m==0) m=floor(sqrt(n))
    if(m<2 | m>=n/2 | max(y)==min(y)) _error(3300)
    y=y:-mean(y)
    t=(0::(n-1))
    lam=2*pi()*(1::m)/n
    periodogram=J(m,1,.)
    for(j=1;j<=m;j++) periodogram[j]=(sum(y:*cos(lam[j]*t))^2+sum(y:*sin(lam[j]*t))^2)/(2*pi()*n)
    best=.
    estimate=.
    for(j=0;j<=140;j++) {
        d=-.45+j*.01
        obj=ln(mean(periodogram:*(lam:^(2*d))))-2*d*mean(ln(lam))
        if(obj<best) {
            best=obj
            estimate=d
        }
    }
    if(estimate>=.) _error(3300)
    return(estimate)
}
end
