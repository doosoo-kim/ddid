version 17.0
clear all
set more off
args package outdir
adopath ++ "`package'"
log using "`outdir'/v080_extra.log", text replace
* Deterministic data, very few software-test multiplier draws.
set obs 240
gen long id=_n
gen byte d=mod(id,2)
gen double x=(mod(floor(id/2),10)-4.5)/5
gen double u=invnormal((mod(id*47,241)+.5)/242)
expand 2
bysort id: gen byte t=_n-1
gen double y=3+.3*x+.4*x*x+.3*d+.3*t+(1+.1*x)*u
replace y=round(y) if d==1 & t==1
ddid y x, group(d) time(t) id(id) method(gaussian sieve_gaussian) nocrossfit ///
    sieve(x) mdegree(2) pdegree(2) outcome(discrete) band(cdf) ///
    pair(gaussian sieve_gaussian) pairband(studentized) qrange(.2 .8) ///
    quantiles(.2 .5 .8) qtgrid(.2(.1).8) yrange(-5 15) ngrid(51) reps(8)
assert "`e(methods)'"=="gaussian sieve_gaussian"
assert "`e(pairband)'"=="studentized" & "`e(bandmethod)'"=="cdf"
matrix P=e(pair_qtt)
matrix Q=e(qtt)
mata: assert(max(abs(st_matrix("P")[,3]-(st_matrix("Q")[,3]-st_matrix("Q")[,4])))<1e-10)
matrix S=e(pair_status)
assert S[1,3]==1
matrix M=e(qtt_mesh_padding)
assert M[1,3]>0 & M[1,4]>0
capture noisily ddid y x, group(d) time(t) id(id) method(gaussian gaussian) reps(0)
assert _rc==198

* Public finite-support L/F inference and paired CDF inversion.
clear
set obs 240
gen long id=_n
gen byte d=mod(id,2)
gen byte cell=mod(floor((id-1)/2),2)
gen double x=(id-.5)/240
gen byte pre=mod(floor((id-1)/4),3)
gen byte post=cond(d,pre+1,mod(pre+1,3))
expand 2
bysort id: gen byte t=_n-1
gen double y=cond(t,post,pre)
ddid y i.cell, group(d) time(t) id(id) method(finite_all) outcome(discrete) ///
    support(-1 0 1 2 3 4) pair(flexible_link flexible) band(cdf) reps(8)
matrix C=e(cdf)
matrix Q=e(qtt)
matrix PL=e(pair_qtt)
assert "`e(bandmethod)'"=="cdf"
assert rowsof(C)==6
assert C[6,3]==1 & C[6,4]==1 & C[6,5]==1
mata: assert(!hasmissing(st_matrix("C")))
mata: assert(max(abs(st_matrix("PL")[,3]-(st_matrix("Q")[,3]-st_matrix("Q")[,4])))<1e-12)
matrix LI=e(qtt_linf)
matrix UI=e(qtt_uinf)
mata: assert(max(st_matrix("LI")[,3..cols(st_matrix("LI"))])==0)
mata: assert(max(st_matrix("UI")[,3..cols(st_matrix("UI"))])==0)
ddid y x, group(d) time(t) id(id) method(flexible_link) outcome(discrete) ///
    support(-1 0 1 2 3 4) band(cdf) reps(8)
matrix C=e(cdf)
mata: assert(!hasmissing(st_matrix("C")))
di as result "V080_SUBSETS_FACTUAL_ATOMS_AND_FINITE_INFERENCE_PASS"
log close
