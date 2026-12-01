version 17.0
set more off
clear all
adopath ++ "`c(pwd)'"
* Deterministic software fixtures only. No random samples or bootstrap draws.
set obs 240
generate long id=_n
generate byte d=mod(id,2)
generate double x=(id-.5)/240
generate double pre=mod(floor((id-1)/2),3)
generate double post=cond(d,pre+1,mod(pre+1,3))
expand 2
bysort id: generate byte t=_n-1
generate double y=cond(t,post,pre)
sort id t
generate double mu=1
generate double vv=2/3
matrix S=(-1,0,1,2,3,4)'
do _ddid_finite.mata
do _ddid_finite_link.mata
mata: _ddid_finite_link_stata("y","d","t","id","mu","vv","S",-1,1e-6,1e8,1e12,tokens("C I UID A SEP FAIL MINVAR N NT BOUNDS"))
assert FAIL==0
assert N==240 & NT==120
mata: assert(max(abs(mean(st_matrix("I"))))<1e-13)
mata: assert(all(st_matrix("C")[1,2..3]:==0))
mata: assert(all(st_matrix("C")[6,2..3]:==1))
mata: assert(all(st_matrix("I")[,1]:==0) & all(st_matrix("I")[,7]:==0))
mata: assert(all(st_matrix("I")[,6]:==0) & all(st_matrix("I")[,12]:==0))
* Counterfactual CDF reaches one at two; stable projection is exactly zero.
mata: assert(st_matrix("C")[4,3]==1 & all(st_matrix("I")[,10]:==0))
matrix fixedC=C
matrix fixedI=I
* Finite-difference validation of the donor/recipient frequency functional.
* A deterministic contamination perturbs a panel weight and both group ratios.
mata:
real scalar _v080_link_functional(real colvector w,real colvector d,
    real matrix h)
{
    real colvector tr,co
    tr=selectindex(d:==1);co=selectindex(d:==0)
    return(quadcross(w[tr],h*w[co])/(sum(w[tr])*sum(w[co])))
}
void _v080_check_link_difference()
{
real colvector yy,dd,ix,ti,ci,w,wp,wm,dir,probes
real matrix hh,ii
real scalar eps,j,k,derivative
ix=selectindex(st_data(.,"t"):==1)
yy=st_data(.,"y");yy=yy[ix];dd=st_data(.,"d");dd=dd[ix]
ti=selectindex(dd:==1);ci=selectindex(dd:==0)
w=J(rows(dd),1,1/rows(dd));eps=1e-6;probes=(1\2\37\38\239\240)
ii=st_matrix("fixedI")
for(j=1;j<=5;j++) {
    hh=J(rows(ti),1,1)*(yy[ci]:<=st_matrix("A")[j,1])'
    for(k=1;k<=rows(probes);k++) {
        dir=-w;dir[probes[k]]=dir[probes[k]]+1
        wp=w+eps*dir;wm=w-eps*dir
        derivative=(_v080_link_functional(wp,dd,hh)-_v080_link_functional(wm,dd,hh))/(2*eps)
        assert(abs(derivative-ii[probes[k],6+j])<1e-8)
    }
}
}
_v080_check_link_difference()
end
* High-cardinality X has no common observed covariate cells across groups.
* The common-link path uses QMLE, not finite-cell saturation.
_ddid_finite_if y d t, id(id) method(flexible_link) grid(S) cells(x)
assert r(selectionfailed)==0 & r(N_numerical)==1
assert r(floor_n)==0 & r(clip_n)==0
matrix newC=r(curves)
matrix newI=r(influence)
mata: assert(max(abs(st_matrix("newC")-st_matrix("fixedC")))<1e-12)
mata: assert(max(abs(st_matrix("newI")-st_matrix("fixedI")))<1e-12)
* Correct rejection at an observed transport exactly on a support midpoint.
replace mu=1.5 if d & t
mata: _ddid_finite_link_stata("y","d","t","id","mu","vv","S",-1,1e-6,1e8,1e12,tokens("C I UID A SEP FAIL MINVAR N NT BOUNDS"))
assert FAIL==1
* F retains its saturated finite-cell estimator and full-frequency influence.
generate byte cell=mod(floor((id-1)/6),2)
_ddid_finite_if y d t, id(id) method(flexible) grid(S) cells(cell)
assert r(selectionfailed)==0 & r(N_numerical)==0
matrix fC=r(curves)
matrix fI=r(influence)
mata: assert(max(abs(mean(st_matrix("fI"))))<1e-12)
mata: assert(all(st_matrix("fI")[,1]:==0) & all(st_matrix("fI")[,7]:==0))
mata: assert(st_matrix("fC")[4,3]==1 & all(st_matrix("fI")[,10]:==0))
* Public command routing: L allows continuous regressors; F remains saturated.
ddid y x, group(d) time(t) id(id) method(flexible_link) outcome(discrete) ///
    support(-1 0 1 2 3 4) reps(0)
assert e(N)>0
ddid y cell, group(d) time(t) id(id) method(finite_all) outcome(discrete) ///
    support(-1 0 1 2 3 4) reps(0)
assert e(N)>0
di as result "V080_FINITE_COMMONLINK_AND_SATURATED_F_PASS"
