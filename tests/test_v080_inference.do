version 17.0
clear all
set more off
args package outdir
adopath ++ "`package'"
log using "`outdir'/v080_inference.log", text replace
_ddid_load
findfile _ddid_bands.mata
do "`r(fn)'"
findfile _ddid_direct.mata
do "`r(fn)'"
mata:
y=(-40::40)/10
C=(normal(y:-.3),normal(y:+.2),normal(y:+.6))
z=(-2\-1\0\1\2)
u=(-3\-1\1\3)
loading=(.02*normalden(y:-.3)',.03*normalden(y:+.2)',.04*normalden(y:+.6)')
E=z*loading
st_matrix("IF3",u*loading)
st_matrix("Y",y);st_matrix("C",C);st_matrix("D",vec(C)':+E)
st_matrix("DOM",J(3,1,1)*(-3,3))
end
_ddid_infer, curves(C) grid(Y) draws(D) influence(IF3) domains(DOM) quantiles(.25 .5 .75) ///
    qtgrid(.2 .3 .4 .5 .6 .7 .8) band(studentized) qttmethod(auto) flexible(3) ///
    nobs(1000) continuous
assert r(qtt_available)==1
matrix status=r(qtt_method_status)
assert status[1,2]==2 & status[2,2]==1
assert status[1,3]==0 & status[2,3]==0
matrix full=r(qtt_full_grid)
assert rowsof(full)==18

* Paired inference uses only the two counterfactual components.
_ddid_pair, curves(C) grid(Y) draws(D) influence(IF3) domains(DOM) pair(2 3) ///
    quantiles(.25 .5 .75) qtgrid(.2 .3 .4 .5 .6 .7 .8) band(studentized) ///
    qttmethod(direct) nobs(1000) tolerance(2) cdftolerance(2) continuous
assert r(qtt_available)==1
assert r(qtt_agreement)==1 & r(cdf_agreement)==1
matrix firstpair=r(pair_qtt_grid)
matrix pairdensity=r(qtt_density)
mata:
mid=selectindex(st_matrix("firstpair")[,1]:==.5)
f=st_matrix("pairdensity")[mid,2..3]
paired_score=u*(.03*normalden(0)/f[2]-.04*normalden(0)/f[1])
paired_se=sqrt(quadcross(paired_score,paired_score))/rows(u)
assert(abs(st_matrix("firstpair")[mid,3]-paired_se)<1e-12)
end
matrix pc=r(pair_cdf)
mata: ix=selectindex((y:>=-3):&(y:<=3)); assert(max(abs(st_matrix("pc")[,2]-(st_matrix("C")[ix,2]-st_matrix("C")[ix,3])))<1e-14)
mata: assert(max(abs(st_matrix("firstpair")[,2]:+.4))<1e-10)
* Make the factual CDF an atom with unrelated draws. Paired output is identical.
mata:
CC=st_matrix("C");DD=st_matrix("D");CC[,1]=(y:>=0)
DD[,1..rows(y)]=J(5,1,1)*CC[,1]'
st_matrix("ATOM",CC);st_matrix("AD",DD)
end
_ddid_pair, curves(ATOM) grid(Y) draws(AD) influence(IF3) domains(DOM) pair(2 3) ///
    quantiles(.25 .5 .75) qtgrid(.2 .3 .4 .5 .6 .7 .8) band(studentized) ///
    qttmethod(direct) nobs(1000) tolerance(2) cdftolerance(2)
matrix secondpair=r(pair_qtt_grid)
mata: assert(st_matrix("firstpair")==st_matrix("secondpair"))

* Density bandwidth override is used, and the direct error formula agrees
* exactly with hand evaluation of raw CDF draws divided by estimated density.
matrix PC=C[1...,1..2]
matrix PD=D[1...,1..162]
matrix IF2=IF3[1...,1..162]
matrix PM=DOM[1..2,1...]
_ddid_infer_core, curves(PC) grid(Y) draws(PD) influence(IF2) domains(PM) quantiles(.5) ///
    qtgrid(.5) band(studentized) qttmethod(direct) densitybandwidth(.4) nobs(1000) continuous
assert r(qtt_available)==1
matrix BW=r(qtt_density_bandwidth)
assert BW[1,2]==.4 & BW[2,2]==.4
matrix dens=r(qtt_density)
scalar actualcv=r(qtt_critical)
matrix se=r(qtt_se)
mata:
f=st_matrix("dens")[1,2..3]
unitnorm=sqrt(quadcross(u,u))/rows(u)
expected=unitnorm*(-.02*normalden(0)/f[1]+.03*normalden(0)/f[2])
assert(abs(st_matrix("se")[1,1]-abs(expected))<1e-12)
assert(abs(st_numscalar("actualcv")-max(abs(z))/unitnorm)<1e-10)
end

* A restricted-domain boundary hit makes studentized inference unavailable.
matrix PM=(-.1,.1 \ -.1,.1)
_ddid_infer_core, curves(PC) grid(Y) draws(PD) influence(IF2) domains(PM) quantiles(.05 .95) ///
    qtgrid(.05 .95) band(studentized) qttmethod(direct) nobs(1000) continuous
assert r(qtt_available)==0 & r(qtt_status)==103

* Nonmonotone signed working curves: shape-only bounds stay nonempty.
matrix Y4=(0\1\2\3)
matrix SC=(-.2,-.2\.6,.6\.4,.4\1.2,1.2)
matrix SD=(0,3\0,3)
_ddid_infer_core, curves(SC) grid(Y4) domains(SD) radius(0) quantiles(.5) band(cdf)
assert r(emptybands)==0
matrix shaped=r(cdf)
assert shaped[2,1]==.4 & shaped[3,1]==.6

* Ordinary quantile endpoints are open when the CDF bands do not bracket.
matrix OC=(.1,.1\.3,.3\.7,.7\.9,.9)
_ddid_infer_core, curves(OC) grid(Y4) domains(SD) radius(0) quantiles(.05 .95) band(cdf) continuous
matrix li=r(q_linf)
matrix ui=r(q_uinf)
matrix ql=r(q_l)
matrix qu=r(q_u)
assert li[1,1]==1 & ui[2,1]==1
assert missing(ql[1,1]) & missing(qu[2,1])

* A zero direct-QTT influence norm is not silently replaced by a floor.
mata:
ZC=(normal(y),normal(y));ZD=J(5,1,1)*vec(ZC)'
st_matrix("ZI",J(rows(u),2*rows(y),0))
st_matrix("ZC",ZC);st_matrix("ZD",ZD)
end
matrix PM=(-3,3\-3,3)
_ddid_infer_core, curves(ZC) grid(Y) draws(ZD) influence(ZI) domains(PM) quantiles(.5) ///
    band(studentized) qttmethod(direct) nobs(1000) continuous
assert r(qtt_available)==0 & r(qtt_status)==105
capture noisily _ddid_infer_core, curves(ZC) grid(Y) domains(PM) band(jointregion)
assert _rc==198

* Changing CDF versus studentized bands leaves continuous point QTTs equal.
_ddid_infer, curves(C) grid(Y) draws(D) influence(IF3) domains(DOM) quantiles(.27 .51 .76) ///
    qtgrid(.27 .51 .76) band(cdf) flexible(3) nobs(1000) continuous
matrix qcdf=r(qtt)
_ddid_infer, curves(C) grid(Y) draws(D) influence(IF3) domains(DOM) quantiles(.27 .51 .76) ///
    qtgrid(.27 .51 .76) band(studentized) qttmethod(auto) flexible(3) nobs(1000) continuous
matrix qstudent=r(qtt)
mata: assert(max(abs(st_matrix("qcdf")-st_matrix("qstudent")))<1e-14)
_ddid_pair, curves(C) grid(Y) draws(D) influence(IF3) domains(DOM) pair(2 3) ///
    quantiles(.27 .51 .76) qtgrid(.27 .51 .76) band(studentized) ///
    qttmethod(direct) nobs(1000) continuous
matrix qpair=r(pair_qtt)
mata: assert(max(abs(st_matrix("qpair")[,2]-(st_matrix("qcdf")[,1]-st_matrix("qcdf")[,2])))<1e-14)

* Marginal ordinary-QF bounds include outward grid correction. The resulting
* QTT limits are exactly opposite endpoint differences, with no second pad.
matrix BC=(.1,.1\.3,.3\.7,.7\.9,.9)
_ddid_infer_core, curves(BC) grid(Y4) domains(SD) radius(0) quantiles(.5) band(cdf) continuous
matrix boundq=r(q)
matrix boundql=r(q_l)
matrix boundqu=r(q_u)
matrix boundtl=r(qtt_l)
matrix boundtu=r(qtt_u)
assert boundq[1,1]==1.5 & boundq[1,2]==1.5
assert boundql[1,1]==1 & boundqu[1,1]==2
assert boundtl[1,1]==boundql[1,1]-boundqu[1,2]
assert boundtu[1,1]==boundqu[1,1]-boundql[1,2]
assert boundtl[1,1]==-1 & boundtu[1,1]==1

* Known finite support is still the support-point left inverse, with no pad.
matrix FC=(.1,.1\.3,.3\.7,.7\1,1)
_ddid_infer_core, curves(FC) grid(Y4) domains(SD) radius(0) quantiles(.5) band(cdf) knownsupport continuous
matrix fq=r(q)
matrix fql=r(q_l)
matrix fqu=r(q_u)
assert fq[1,1]==2 & fql[1,1]==2 & fqu[1,1]==2

* A discrete factual marginal keeps its grid left inverse while Gaussian
* proxy counterfactuals interpolate. Zero-scale CDF treatment is unchanged.
_ddid_infer_core, curves(BC) grid(Y4) domains(SD) radius(0) quantiles(.5) ///
    band(cdf) continuous factualdiscrete
matrix dq=r(q)
assert dq[1,1]==2 & dq[1,2]==1.5
_ddid_infer, curves(BC) grid(Y4) domains(SD) radius(0) quantiles(.5) ///
    band(cdf) continuous factualdiscrete
matrix dq=r(q)
assert dq[1,1]==2 & dq[1,2]==1.5
di as result "V081_INFLUENCE_NORM_CRITICAL_AND_BANDS_PASS"
log close
