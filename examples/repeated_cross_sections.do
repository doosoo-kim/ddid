* Compatibility example: the companion paper's panel theorem alone does not justify RCS.
* v0.8.1 example. Run manually; demonstration code is not run on installation.
version 17.0
clear all
set more off
args package reps workers
if `"`package'"'=="" local package `"`c(pwd)'"'
if "`reps'"=="" local reps 199
if "`workers'"=="" local workers 1
adopath ++ `"`package'"'
set seed 9082
set obs 1600
generate byte post=(_n>600)
generate double x=rnormal()*.5+.2*post
generate double x2=x^2
generate byte treated=runiform()<invlogit(.4*x+.4*post)
generate double y=.5*x+treated+.6*post+rnormal()+1.5*treated*post
ddid y treated post x, method(both) sampling(fixedwave) ///
    moments(x x2) pscore(x) gvars(x) ///
    grid(-4(.1)7) vce(multiplier) reps(`reps') workers(`workers') seed(8181)
// Cell-probability weighting accommodates the observed composition changes.
matrix list e(reports)
matrix list e(qtt)
