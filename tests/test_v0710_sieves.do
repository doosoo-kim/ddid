version 17.0
clear all
set more off
args package outdir
log using "`outdir'/v0710_sieves.log", text replace
adopath ++ "`package'"
set obs 160
generate double x=-1+2*mod(_n-1,20)/19
generate double w=-1+2*mod(floor((_n-1)/20),8)/7
generate double z=cos(_n)
generate byte region=10+10*mod(_n-1,4)

* Complete total-degree polynomial space, including categorical interactions.
_ddid_sieve x w z, categorical(region) basis(polynomial) degree(2) prefix(p)
assert r(dimension)==22
matrix PM=r(mapping)
assert rowsof(PM)==21 & colsof(PM)==4
assert "`r(space)'"=="complete_degree"
_ddid_sieve x w z, categorical(region) basis(polynomial) degree(1) prefix(p1)
assert r(dimension)==7
forvalues j=1/6 {
    assert abs(p1_`j'-p_`j')<1e-13
}
_ddid_sieve x w z, categorical(region) basis(polynomial) structure(additive) degree(2) prefix(pa)
assert r(dimension)==10

* Complete fixed-mesh hinge spaces are nested, with full tensor interactions.
_ddid_sieve x w, basis(spline) slevel(1) prefix(h1) bounds(-1 1 -1 1)
assert r(dimension)==9
_ddid_sieve x w, basis(spline) slevel(2) prefix(h2) bounds(-1 1 -1 1)
assert r(dimension)==25
forvalues j=1/8 {
    assert h1_`j'==h2_`j'
}

* B-splines: positivity/partition, boundary handling and exact polynomial span.
_ddid_sieve x, basis(bspline) slevel(1) splineorder(4) prefix(b) bounds(-1 1)
assert r(dimension)==5
mata: B=_ddid_sieve_bspline(st_data(.,"x"),1,4)
mata: assert(min(B)>=0 & max(abs(rowsum(B):-1))<1e-13)
forvalues degree=1/3 {
    generate double target=x^`degree'
    quietly regress target b_*
    predict double err, residuals
    assert abs(err)<1e-11
    drop target err
}

* Linear B-splines and truncated-power hinges give the same full space.
_ddid_sieve x w, basis(bspline) slevel(2) splineorder(2) prefix(bl) bounds(-1 1 -1 1)
assert r(dimension)==25
forvalues j=1/24 {
    quietly regress h2_`j' bl_*
    predict double err, residuals
    assert abs(err)<1e-10
    drop err
}

* Relabeling categories changes labels only; no powers of numeric codes enter.
generate byte relabeled=region*2+3
_ddid_sieve x w z, categorical(relabeled) basis(polynomial) degree(2) prefix(pr)
forvalues j=1/21 {
    assert pr_`j'==p_`j'
}

* Invalid/conflicting specifications fail explicitly.
capture _ddid_sieve x, basis(bspline) slevel(1) prefix(bad)
assert _rc==198
capture _ddid_sieve x, basis(bspline) slevel(1) dimension(5) prefix(bad) bounds(-1 1)
assert _rc==198
capture _ddid_sieve x, basis(bspline) slevel(1) prefix(bad) bounds(-.5 .5)
assert _rc==198
capture _ddid_sieve x, basis(bspline) slevel(0) splineorder(1) prefix(bad) bounds(-1 1)
assert _rc==198
display "PASS: v0.7.11 complete polynomial and spline construction"
log close
exit, clear
