version 17.0
clear all
set more off
args package outdir
adopath ++ "`package'"
log using "`outdir'/v080_staggered.log", text replace
_ddid_load
matrix DG=(0,1,2)'
matrix DC=(.025,.5,.975-2^(-52))'
mata: _ddid_distribution_grid_domains("DC","DG","DD",(.025,.975))
assert DD[1,1]==0 & DD[1,2]==2
matrix DC[3,1]=.97499
capture noisily mata: _ddid_distribution_grid_domains("DC","DG","DD",(.025,.975))
assert _rc==459
* Fixed data; four draws only check joint plumbing, not statistical coverage.
set obs 240
gen long id=_n
gen byte cohort=cond(mod(id,3)==0,0,cond(mod(id,3)==1,2,3))
gen double x=(mod(floor((id-1)/3),10)-4.5)/5
gen double u=invnormal((mod(id*47,241)+.5)/242)
expand 4
bysort id: gen byte t=_n-1
gen double y=3+.4*x+.2*t+(1+.05*t)*u+.3*(cohort>0 & t>=cohort)
ddid y x, cohort(cohort) time(t) id(id) method(both) nocrossfit ///
    outcome(continuous) band(studentized) pair(gaussian flexible) ///
    quantiles(.2 .5 .8) qrange(.2 .8) qtgrid(.2(.1).8) ngrid(41) reps(4)
assert e(N_reports)==4
assert "`e(aggregate)'"=="overall"
assert "`e(y_rule)'"=="estimated_each"
matrix R=e(reports)
matrix C=e(curves)
matrix Q=e(qtt)
matrix P=e(pair_qtt)
matrix D=e(domains)
assert rowsof(D)==12
assert R[1,4]==R[1,2]-1 & R[2,4]==R[2,2]-1 & R[3,4]==R[3,2]-1
assert R[4,7]==1
mata:
rr=st_matrix("R");cc=st_matrix("C")
mix=J(rows(cc),3,0)
for(j=1;j<=3;j++) mix=mix+rr[j,9]/rr[4,9]*cc[,(j-1)*3+1..j*3]
assert(max(abs(mix-cc[,10..12]))<1e-12)
assert(max(abs(st_matrix("P")[,3]-(st_matrix("Q")[,3]-st_matrix("Q")[,4])))<1e-10)
assert(!hasmissing(st_matrix("D")[,3..4]))
end
di as result "V080_STAGGERED_GMINUS1_AGGREGATION_DOMAINS_PAIR_PASS"
log close
