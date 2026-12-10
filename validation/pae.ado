*! version 0.1.3 10dec2026 Zehra Yalniz
program define pae, rclass
    version 16.0
    syntax varlist(numeric min=2) [if] [in], ORigin(varname numeric) TARget(varname numeric) Horizon(varname numeric) Generate(name) [Fractional(varlist numeric) D(real 0) DVAR(varname numeric) BY(varname) Alpha(real 1) Window(integer 24) MINobs(integer 10) SHRinkage(real .1) WEights(name)]
    marksample touse, novarlist
    gettoken actual forecasts : varlist
    if missing(`d',`alpha',`shrinkage') | `alpha'<0 | !inrange(`shrinkage',0,1) | `minobs'<1 | `window'<`minobs' {
        di as err "Invalid parameters"
        exit 198
    }
    local mask
    local k : word count `forecasts'
    foreach f of local fractional {
        local pos : list posof "`f'" in forecasts
        if !`pos' {
            di as err "fractional() must contain forecast variables only"
            exit 198
        }
    }
    foreach f of local forecasts {
        local pos : list posof "`f'" in fractional
        local mask `mask' `=(`pos'>0)'
    }
    quietly count if `touse'
    if !r(N) error 2000
    quietly assert !missing(`origin',`target',`horizon') & `origin'==floor(`origin') & `horizon'==floor(`horizon') & `horizon'>0 & `target'==`origin'+`horizon' if `touse'
    foreach f of local forecasts {
        quietly assert !missing(`f') if `touse'
    }
    if "`dvar'"!="" quietly assert !missing(`dvar') if `touse'
    confirm new variable `generate'
    local wvars
    if "`weights'"!="" {
        forvalues j=1/`k' {
            confirm new variable `weights'`j'
            if "`generate'"=="`weights'`j'" error 198
            local wvars `wvars' `weights'`j'
        }
    }
    tempvar grp ord dv
    quietly gen long `ord'=_n
    if "`by'"!="" {
        quietly assert !missing(`by') if `touse'
        quietly egen long `grp'=group(`by') if `touse'
    }
    else quietly gen long `grp'=1 if `touse'
    quietly gen double `dv'=`d' if `touse'
    if "`dvar'"!="" quietly replace `dv'=`dvar' if `touse'
    quietly bysort `grp' `horizon' `origin' `touse': assert _N==1 if `touse'
    sort `grp' `horizon' `origin'
    quietly gen double `generate'=.
    foreach w of local wvars {
        quietly gen double `w'=.
    }
    mata: pae_run("`touse'","`grp'","`horizon'","`origin'","`target'","`actual'","`forecasts'","`dv'","`mask'","`generate'","`wvars'",`alpha',`window',`minobs',`shrinkage')
    sort `ord'
    return scalar models=`k'
end
mata:
void pae_run(string scalar use, string scalar group, string scalar hor, string scalar origin, string scalar target, string scalar actual, string scalar forecasts, string scalar dv, string scalar mask, string scalar out, string scalar wvars, real scalar alpha, real scalar win, real scalar minimum, real scalar shrink)
{
    real matrix x,f,w,e
    real colvector idx,sel,pred
    real rowvector m,p,v,mse,z
    real scalar i,j,start,n,k,eps
    idx=selectindex(st_data(.,use):==1)
    x=st_data(idx,(group,hor,origin,target,actual,dv))
    f=st_data(idx,tokens(forecasts))
    m=strtoreal(tokens(mask))
    n=rows(f); k=cols(f); w=J(n,k,.); pred=J(n,1,.)
    start=1
    for(i=1;i<=n;i++) {
        if(i>1) {
            if(x[i,1]!=x[i-1,1] | x[i,2]!=x[i-1,2]) start=i
        }
        z=alpha*min((1,max((0,x[i,6]))))*ln(1+x[i,2])/ln(37)*m
        p=exp(z:-max(z)); p=p/sum(p); v=p
        if(i>start) {
            sel=selectindex((x[|start,4\i-1,4|]:<=x[i,3]):&(x[|start,5\i-1,5|]:<.)):+start:-1
            j=rows(sel)
            if(j>=minimum) {
                if(j>win) sel=sel[|j-win+1\j|]
                e=x[sel,5]*J(1,k,1)-f[sel,.]
                mse=mean(e:^2); eps=max((1e-6*sum(mse)/k,1e-10))
                v=p:/(mse:+eps); v=v/sum(v); v=(1-shrink)*v+shrink*p
            }
        }
        w[i,.]=v; pred[i]=sum(v:*f[i,.])
    }
    st_store(idx,out,pred)
    if(wvars!="") st_store(idx,tokens(wvars),w)
}
end
