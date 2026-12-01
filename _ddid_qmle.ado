*! ddid 0.8.1 30nov2026 -- verify numerical stationarity and curvature
program define _ddid_qmle, rclass
    version 17.0
    syntax varname(numeric) [if], DESIGN(varlist numeric) GENerate(namelist min=2 max=2)
    marksample use
    markout `use' `design'
    tokenize `generate'
    local outm `1'
    local outv `2'
    confirm new variable `outm' `outv'
    tempname start ycenter yscale
    tempvar ynorm
    quietly summarize `varlist' if `use'
    scalar `ycenter'=r(mean)
    scalar `yscale'=r(sd)
    if missing(`yscale') | `yscale'<=0 {
        noisily di as error "Gaussian QMLE requires positive outcome variation"
        exit 459
    }
    quietly generate double `ynorm'=(`varlist'-`ycenter')/`yscale'
    // Centering/scaling preserve each equation's span because it includes an
    // intercept. This changes only numerical coordinates, never the estimator.
    local normalized
    foreach x of local design {
        tempvar zx
        tempname center scale
        quietly summarize `x' if `use'
        scalar `center'=r(mean)
        scalar `scale'=r(sd)
        if missing(`scale') | `scale'<=0 {
            noisily di as error "Gaussian moment design contains a constant or invalid column: `x'"
            exit 459
        }
        quietly generate double `zx'=(`x'-`center')/`scale'
        local normalized `normalized' `zx'
    }
    quietly regress `ynorm' `normalized' if `use'
    local p : word count `design'
    local p = `p'+1
    if e(rank) != `p' | e(df_r)<=0 {
        noisily di as error "Gaussian moment design is rank deficient or has no residual degrees of freedom"
        exit 459
    }
    if e(rmse)<=0 | missing(e(rmse)) {
        noisily di as error "Gaussian QMLE requires positive residual variance"
        exit 459
    }
    local nfit=e(N)
    local logs = ln(e(rmse))
    matrix `start' = e(b), J(1,`p',0)
    matrix `start'[1,2*`p'] = `logs'
    quietly ml model d2 _ddid_qmle_d2 ///
        (mu: `ynorm' = `normalized') (lnsigma: = `normalized') if `use', negh
    quietly ml init `start', copy
    capture quietly ml maximize, difficult iterate(300) nolog ///
        tolerance(1e-9) ltolerance(1e-10) gtolerance(1e-8)
    if _rc {
        local rc=_rc
        noisily di as error "Gaussian QMLE optimization failed: underlying Stata return code r(`rc')."
        exit `rc'
    }
    if e(N)!=`nfit' | e(rank)!=2*`p' | !inlist(e(converged),0,1) {
        noisily di as error "Gaussian QMLE sample, rank or optimizer-state check failed"
        exit 430
    }
    local optimizer_converged=e(converged)
    local optimizer_iterations=e(ic)
    if missing(e(ll)) {
        noisily display as error "Gaussian QMLE returned a nonfinite likelihood"
        exit 430
    }
    tempname fittedb
    matrix `fittedb'=e(b)
    capture mata: assert(!hasmissing(st_matrix("`fittedb'")))
    if _rc {
        noisily display as error "Gaussian QMLE returned nonfinite coefficients"
        exit 430
    }
    quietly predict double `outm', equation(mu) xb
    quietly predict double `outv', equation(lnsigma) xb
    quietly replace `outv' = exp(2*`outv')
    quietly count if (missing(`outm',`outv') | `outv'<=0) & `use'
    if r(N) {
        noisily di as error "Gaussian QMLE generated invalid moment predictions"
        exit 459
    }
    // Check actual first-order equations in standardized coordinates rather
    // than accepting a convergence flag alone. Tolerance is o(n^(-1/2)).
    tempvar sm sv prod
    quietly generate double `sm'=(`ynorm'-`outm')/`outv' if `use'
    quietly generate double `sv'=(`ynorm'-`outm')^2/`outv'-1 if `use'
    quietly count if `use' & missing(`sm',`sv')
    if r(N) {
        noisily di as error "Gaussian QMLE generated a nonfinite first-order score"
        exit 459
    }
    quietly generate double `prod'=.
    local scoresumsq=0
    foreach s in `sm' `sv' {
        quietly summarize `s' if `use', meanonly
        local scoresumsq=`scoresumsq'+r(mean)^2
        foreach x of local normalized {
            quietly replace `prod'=`s'*`x' if `use'
            quietly summarize `prod' if `use', meanonly
            local scoresumsq=`scoresumsq'+r(mean)^2
        }
    }
    local scorenorm=sqrt(`scoresumsq')
    local scoretol=1e-4/(`nfit'^0.6)
    if missing(`scorenorm') | `scorenorm'>`scoretol' {
        noisily di as error "Gaussian QMLE first-order score exceeds the numerical tolerance"
        noisily di as error "Normalized mean score=" %12.5g `scorenorm' "; tolerance=" %12.5g `scoretol'
        exit 430
    }
    local stationarity_override=0
    local mincurvature=.
    local maxcurvature=.
    local newtonstep=.
    if !`optimizer_converged' {
        capture mata: assert(_ddid_stationarity_version()==708)
        if _rc {
            quietly findfile _ddid_stationarity.mata
            quietly do "`r(fn)'"
        }
        tempname curvature
        mata: _ddid_gaussian_curvature("`ynorm'","`outm'","`outv'","`normalized'","`use'",`scoretol',"`curvature'")
        local mincurvature=`curvature'[1,1]
        local maxcurvature=`curvature'[1,2]
        local newtonstep=`curvature'[1,4]
        noisily display as text "Gaussian optimizer flag=0; independently recomputed mean score=" %12.5g `scorenorm' "; tolerance=" %12.5g `scoretol'
        noisily display as text "Observed negative-Hessian eigenvalues: " %12.5g `mincurvature' " to " %12.5g `maxcurvature' "; Newton-step norm=" %12.5g `newtonstep'
        if `curvature'[1,6]!=1 {
            noisily display as error "Gaussian numerical curvature/Newton-step checks failed; the fit is not accepted"
            exit 430
        }
        local stationarity_override=1
        noisily display as result "Gaussian fit accepted after direct score, positive-curvature and Newton-step checks; original optimizer flag remains zero."
    }
    quietly replace `outm'=`ycenter'+`yscale'*`outm'
    quietly replace `outv'=(`yscale'^2)*`outv'
    quietly count if `use' & (missing(`outm',`outv') | `outv'<=0)
    if r(N) {
        noisily di as error "Gaussian QMLE predictions exceed the numeric range in original units"
        exit 459
    }
    // Separate numerical acceptance from the optimizer's reported flag.
    // Curvature diagnostics are populated only when flag-zero verification ran.
    tempname numerical
    matrix `numerical'=(1,`nfit',`optimizer_converged',`optimizer_iterations',1,`stationarity_override',`scorenorm',`scoretol',`mincurvature',`maxcurvature',`newtonstep')
    matrix colnames `numerical'=likelihood N optimizer_flag iterations accepted verified score_norm score_tol min_curvature max_curvature newton_step
    return matrix numerical=`numerical'
    return scalar accepted=1
    return scalar stationarity_override=`stationarity_override'
    return scalar optimizer_converged=`optimizer_converged'
    return scalar optimizer_iterations=`optimizer_iterations'
    return scalar mincurvature=`mincurvature'
    return scalar maxcurvature=`maxcurvature'
    return scalar newtonstep=`newtonstep'
    return scalar converged = e(converged)
    return scalar N = e(N)
    return scalar scorenorm=`scorenorm'
    return scalar scoretol=`scoretol'
end
