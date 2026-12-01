* v0.8.1 example. Run manually; demonstration code is not run on installation.
version 17.0
clear all
set more off
args package reps workers
if `"`package'"'=="" local package `"`c(pwd)'"'
if "`reps'"=="" local reps 199
if "`workers'"=="" local workers 1
adopath ++ `"`package'"'
set seed 9083
set obs 900
generate long person=_n
generate byte cohort=cond(_n<=300,0,cond(_n<=600,3,4))
generate double x=rnormal()*.4
generate double x2=x^2
generate double individual=rnormal()
expand 4
bysort person: generate byte year=_n
generate double y=.4*x+.2*cohort+.5*year+individual+rnormal()
replace y=y+1+.2*(year-cohort) if cohort>0 & year>=cohort
ddid y x, cohort(cohort) time(year) id(person) method(both) ///
    moments(x x2) pscore(x) gvars(x) ///
    aggregate(event) controls(notyet) grid(-4(.2)9) ///
    vce(multiplier) reps(`reps') workers(`workers') seed(8181)
matrix list e(reports)
matrix list e(qtt)
// Aggregate QTTs invert mixtures of CDFs; they do not average cell QTTs.
