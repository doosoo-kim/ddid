*! ddid 0.8.1 30nov2026 -- verify residual-variance stationarity and curvature
program define _ddid_varfit, rclass
    version 17.0
    syntax varname(numeric) [if] [in], GENerate(name) [DESIGN(varlist numeric)]
    marksample use
    markout `use' `design'
    confirm new variable `generate'
    quietly count if `use' & (`varlist'<0 | missing(`varlist'))
    if r(N) {
        noisily di as error "Residual-variance quasi likelihood requires finite nonnegative squared residuals"
        exit 459
    }
    quietly count if `use'
    local nfit=r(N)
    local p : word count `design'
    local p=`p'+1
    capture quietly regress `varlist' `design' if `use'
    if _rc {
        noisily di as error "Residual-variance design regression failed"
        exit 459
    }
    // e(rank) is the rank of e(V), which is zero when squared residuals are
    // constant even with a full-rank design. Residual df identifies X rank.
    if e(N)!=`nfit' | e(N)-e(df_r)!=`p' | e(df_r)<=0 {
        noisily di as error "Residual-variance design is rank deficient or has no residual degrees of freedom"
        noisily di as error "Training N=" e(N) "; expected N=`nfit'; rank=" e(rank) "; required rank=`p'; residual df=" e(df_r)
        exit 459
    }
    quietly summarize `varlist' if `use', meanonly
    if missing(r(mean)) | r(mean)<=0 {
        noisily di as error "Residual-variance quasi likelihood requires positive residual variation"
        exit 459
    }
    local logstart=ln(r(mean))
    tempname start
    matrix `start'=J(1,`p',0)
    matrix `start'[1,`p']=`logstart'
    quietly ml model d2 _ddid_varfit_d2 (lnvar: `varlist' = `design') if `use', negh
    quietly ml init `start', copy
    capture quietly ml maximize, difficult iterate(300) nolog ///
        tolerance(1e-8) ltolerance(1e-9) gtolerance(1e-6)
    if _rc {
        local rc=_rc
        noisily di as error "Residual-variance quasi likelihood optimization failed: underlying Stata return code r(`rc')."
        exit 430
    }
    if e(N)!=`nfit' | e(rank)!=`p' | !inlist(e(converged),0,1) {
        noisily di as error "Residual-variance sample, rank or optimizer-state check failed"
        noisily di as error "Converged=" e(converged) "; fitted N=" e(N) "; rank=" e(rank) "; required rank=`p'"
        exit 430
    }
    local optimizer_converged=e(converged)
    local optimizer_iterations=e(ic)
    if missing(e(ll)) {
        noisily display as error "Residual-variance quasi likelihood returned a nonfinite likelihood"
        exit 430
    }
    tempname fittedb
    matrix `fittedb'=e(b)
    capture mata: assert(!hasmissing(st_matrix("`fittedb'")))
    if _rc {
        noisily display as error "Residual-variance quasi likelihood returned nonfinite coefficients"
        exit 430
    }
    quietly predict double `generate', equation(lnvar) xb
    quietly replace `generate'=exp(`generate')
    quietly count if `use' & (missing(`generate') | `generate'<=0)
    if r(N) {
        noisily di as error "Residual-variance quasi likelihood generated nonfinite or nonpositive fitted variances"
        exit 459
    }
    // Verify the actual first-order equations, not only the optimizer flag.
    // Column RMS scaling makes the check insensitive to ordinary unit changes.
    // The mean-score tolerance is O(n^(-0.6)), smaller than root-n error.
    tempvar score product square
    quietly generate double `score'=1-`varlist'/`generate' if `use'
    quietly count if `use' & missing(`score')
    if r(N) {
        noisily di as error "Residual-variance quasi likelihood generated a nonfinite score"
        exit 459
    }
    quietly summarize `score' if `use', meanonly
    local scoresumsq=r(mean)^2
    local scoremax=abs(r(mean))
    quietly generate double `product'=.
    quietly generate double `square'=.
    foreach x of local design {
        quietly replace `product'=`score'*`x' if `use'
        quietly replace `square'=`x'^2 if `use'
        quietly count if `use' & missing(`product',`square')
        if r(N) {
            noisily di as error "Residual-variance score exceeds the numeric range; rescale the moment basis"
            exit 459
        }
        quietly summarize `square' if `use', meanonly
        local normalizer=max(1,sqrt(r(mean)))
        quietly summarize `product' if `use', meanonly
        local scoremax=max(`scoremax',abs(r(mean))/`normalizer')
        local scoresumsq=`scoresumsq'+(r(mean)/`normalizer')^2
    }
    local scorenorm=sqrt(`scoresumsq')
    local scoretol=1e-4/(`nfit'^0.6)
    if missing(`scorenorm') | `scorenorm'>`scoretol' {
        noisily di as error "Residual-variance first-order score exceeds the numerical tolerance"
        noisily di as error "Euclidean normalized mean score=" %12.5g `scorenorm' "; tolerance=" %12.5g `scoretol'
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
        mata: _ddid_variance_curvature("`varlist'","`generate'","`design'","`use'",`scoretol',"`curvature'")
        local mincurvature=`curvature'[1,1]
        local maxcurvature=`curvature'[1,2]
        local newtonstep=`curvature'[1,4]
        noisily display as text "Residual-variance optimizer flag=0; independently recomputed mean score=" %12.5g `scorenorm' "; tolerance=" %12.5g `scoretol'
        noisily display as text "Observed negative-Hessian eigenvalues: " %12.5g `mincurvature' " to " %12.5g `maxcurvature' "; Newton-step norm=" %12.5g `newtonstep'
        if `curvature'[1,6]!=1 {
            noisily display as error "Residual-variance numerical curvature/Newton-step checks failed; the fit is not accepted"
            exit 430
        }
        local stationarity_override=1
        noisily display as result "Residual-variance fit accepted after direct score, positive-curvature and Newton-step checks; original optimizer flag remains zero."
    }
    // Separate numerical acceptance from the optimizer's reported flag.
    // Curvature diagnostics are populated only when flag-zero verification ran.
    tempname numerical
    matrix `numerical'=(2,`nfit',`optimizer_converged',`optimizer_iterations',1,`stationarity_override',`scorenorm',`scoretol',`mincurvature',`maxcurvature',`newtonstep')
    matrix colnames `numerical'=likelihood N optimizer_flag iterations accepted verified score_norm score_tol min_curvature max_curvature newton_step
    return matrix numerical=`numerical'
    return scalar accepted=1
    return scalar stationarity_override=`stationarity_override'
    return scalar optimizer_converged=`optimizer_converged'
    return scalar optimizer_iterations=`optimizer_iterations'
    return scalar mincurvature=`mincurvature'
    return scalar maxcurvature=`maxcurvature'
    return scalar newtonstep=`newtonstep'
    return scalar converged=e(converged)
    return scalar N=e(N)
    return scalar rank=e(rank)
    return scalar scoremax=`scoremax'
    return scalar scorenorm=`scorenorm'
    return scalar scoretol=`scoretol'
end
