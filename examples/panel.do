* v0.8.1 example. Run manually; demonstration code is not run on installation.
version 17.0
clear all
set more off
args package reps workers
if `"`package'"'=="" local package `"`c(pwd)'"'
if "`reps'"=="" local reps 199
if "`workers'"=="" local workers 1
adopath ++ `"`package'"'
set seed 9081
set obs 800
generate long person=_n
generate double x=rnormal()*.5
generate double x2=x^2
generate byte treated=runiform()<invlogit(.4*x)
generate double individual=rnormal()
expand 2
bysort person: generate byte post=_n-1
generate double y=.5*x+treated+.6*post+individual+rnormal()+2*treated*post
ddid y treated post x, id(person) method(all) grid(-5(.1)8) ///
    moments(x x2) pscore(x) gvars(x) ///
    vce(multiplier) reps(`reps') workers(`workers') seed(8181)
matrix list e(qtt)
matrix list e(qtt_l)
matrix list e(qtt_u)
// A denser grid improves the resolution of the point quantiles.
// Increase reps() to at least 999 for final analysis.
