version 17.0
clear all
set more off
set linesize 140
args package outdir
adopath ++ "`package'"
capture log close
log using "`outdir'/v080_public.log", text replace
* Fixed artificial panels; small draw count tests software, not coverage.
set obs 320
generate long id=_n
generate byte d=mod(floor((id-1)/16),2)
generate double x=-1+2*mod(floor((id-1)/32),10)/9
generate double u=(mod(id-1,16)-7.5)/4
expand 2
bysort id: generate byte t=_n-1
generate double y=2+.4*x+.15*x*x+.7*d+.3*t+(1+.1*x+.15*t)*u+.5*d*t
tempfile panel jobprefix
save "`panel'"
local common group(d) time(t) id(id) method(all) nocrossfit outcome(continuous) ///
    sieve(x) mdegree(2) pdegree(2) yrange(-6 14) ngrid(61) ///
    quantiles(.2 .5 .8) qrange(.2 .8) qtgrid(.2(.03).8) seed(1729)

ddid y x, `common' band(studentized) qttmethod(auto) pair(gaussian flexible) tolerance(100) cdftolerance(2) reps(12)
assert "`e(version)'"=="0.8.1-20261130"
assert "`e(varmethod)'"=="residual" & "`e(vce)'"=="multiplier"
assert e(crossfit)==0 & e(N_balance_dropped)==0
assert "`e(qttmethod)'"=="auto" & "`e(pair)'"=="gaussian flexible"
matrix AUTO=e(qtt)
matrix AUTOL=e(qtt_l)
matrix AUTOU=e(qtt_u)
matrix AUTOSE=e(qtt_se)
matrix AUTOCRIT=e(qtt_critical)
matrix PAIRED=e(pair_qtt)
matrix CAL=e(pair_qtt_grid)
matrix PSTAT=e(pair_status)
mata: assert(max(abs(st_matrix("PAIRED")[,3]-(st_matrix("AUTO")[,3]-st_matrix("AUTO")[,6])))<1e-10)
mata: assert(rows(st_matrix("CAL"))>=21)
assert PSTAT[1,3]==1
assert PSTAT[1,6]==1 & PSTAT[1,7]==1

ddid y x, `common' band(studentized) qttmethod(direct) pair(gaussian flexible) reps(12)
matrix DIRECT=e(qtt)
matrix DIRECTL=e(qtt_l)
matrix DIRECTSE=e(qtt_se)
matrix DIRECTPAIR=e(pair_qtt_grid)
assert mreldif(AUTO,DIRECT)<1e-12
mata: assert(max(abs(st_matrix("AUTOL")[,6]-st_matrix("DIRECTL")[,6]))<1e-10)
mata: assert(max(abs(st_matrix("AUTOSE")[,6]-st_matrix("DIRECTSE")[,6]))<1e-10)

* The fitted panel influence, and hence every direct SE, is fixed when the
* number of multipliers changes. The critical values still use the draws.
ddid y x, `common' band(studentized) qttmethod(direct) pair(gaussian flexible) reps(17)
matrix CHECKSE=e(qtt_se)
matrix CHECKPAIR=e(pair_qtt_grid)
mata: assert(!hasmissing(st_matrix("DIRECTSE")) & !hasmissing(st_matrix("CHECKSE")))
mata: assert(mreldif(st_matrix("DIRECTSE"),st_matrix("CHECKSE"))<1e-12)
mata: assert(!hasmissing(st_matrix("DIRECTPAIR")[,4]) & !hasmissing(st_matrix("CHECKPAIR")[,4]))
mata: assert(mreldif(st_matrix("DIRECTPAIR")[,4],st_matrix("CHECKPAIR")[,4])<1e-12)

ddid y x, `common' band(studentized) qttmethod(indirect) reps(12)
matrix INDIRECT=e(qtt)
matrix INDIRECTL=e(qtt_l)
assert mreldif(AUTO,INDIRECT)<1e-12
mata: assert(max(abs(st_matrix("AUTOL")[,3..5]-st_matrix("INDIRECTL")[,3..5]))<1e-10)

* Eight-worker preparation/collection preserves paired options and common draws.
local job "`jobprefix'_v080"
ddid y x, `common' band(studentized) pair(gaussian flexible) tolerance(100) cdftolerance(2) ///
    reps(12) workers(8) prepare workdir("`job'")
assert e(prepared)==1
forvalues w=1/8 {
    ddid_worker using "`job'", worker(`w')
    assert r(completed)==floor((12-`w')/8)+1
}
ddid_collect using "`job'"
matrix COLLECTED=e(qtt_l)
matrix COLLECTSE=e(qtt_se)
matrix COLLECTPAIR=e(pair_qtt)
matrix COLLECTSTATUS=e(pair_status)
assert mreldif(COLLECTED,AUTOL)<1e-12
assert mreldif(COLLECTSE,AUTOSE)<1e-12
assert mreldif(COLLECTPAIR,PAIRED)<1e-12
assert mreldif(COLLECTSTATUS,PSTAT)<1e-12
assert "`e(qttmethod)'"=="auto"

* Retired methods fail explicitly, without changing the user's data.
use "`panel'", clear
capture noisily ddid y x, group(d) time(t) id(id) band(jointregion) reps(0)
assert _rc==198
capture noisily ddid y x, group(d) time(t) id(id) band(finite) reps(0)
assert _rc==198
capture noisily ddid y x, group(d) time(t) id(id) pair(gaussian flexible) reps(0)
assert _rc==198
capture noisily ddid y x, group(d) time(t) id(id) vce(bootstrap) qttmethod(direct) reps(0)
assert _rc==198
ddid y x, group(d) time(t) id(id) yrange(-6 14) quantiles(.2 .5 .8) reps(0)
assert "`e(methods)'"=="gaussian"
assert _N==640
di as result "V080_PUBLIC_SERIAL_EIGHT_WORKER_AND_PAIR_PASS"
log close
