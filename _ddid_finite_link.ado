*! ddid 0.8.1 -- known-support common-link estimation, including continuous X
program define _ddid_finite_link, rclass
    version 17.0
    syntax varlist(numeric min=3 max=3), ID(varname) GRID(name) ///
        [MOMENTS(varlist numeric) SEPARATION(real -1) VFLOOR(real .000001) ///
         MEANBOUND(real 100000000) VARIANCEBOUND(real 1000000000000)]
    tokenize `varlist'
    local y `1'
    local d `2'
    local t `3'
    tempvar gd gt mu vv pid
    quietly generate double `gd'=`d'
    quietly generate double `gt'=`t'
    local gx `gd' `gt' `moments'
    foreach x of local moments {
        tempvar dx tx
        quietly generate double `dx'=`d'*`x'
        quietly generate double `tx'=`t'*`x'
        local gx `gx' `dx' `tx'
    }
    quietly _ddid_qmle `y' if !(`d'==1 & `t'==1), design(`gx') generate(`mu' `vv')
    tempname numerical C I UID A CP SEP FAIL MINVAR N NT BOUNDS
    matrix `numerical'=(0,-1,r(numerical))
    matrix colnames `numerical'=fold cell likelihood N optimizer_flag iterations accepted verified score_norm score_tol min_curvature max_curvature newton_step
    local iduse `id'
    capture confirm numeric variable `id'
    if _rc {
        quietly egen long `pid'=group(`id')
        local iduse `pid'
    }
    capture mata: assert(_ddid_finite_version()==801)
    if _rc {
        capture mata: mata drop _ddid_fs_*()
        capture mata: mata drop _ddid_finite_version()
        quietly findfile _ddid_finite.mata
        quietly do "`r(fn)'"
    }
    capture mata: assert(_ddid_finite_link_version()==801)
    if _rc {
        capture mata: mata drop _ddid_finite_link_*()
        quietly findfile _ddid_finite_link.mata
        quietly do "`r(fn)'"
    }
    mata: _ddid_finite_link_stata("`y'","`d'","`t'","`iduse'","`mu'","`vv'", ///
        "`grid'",`separation',`vfloor',`meanbound',`variancebound', ///
        tokens("`C' `I' `UID' `A' `SEP' `FAIL' `MINVAR' `N' `NT' `BOUNDS'"))
    matrix colnames `C'=y factual counterfactual
    matrix colnames `A'=cutpoint separated minimum_distance
    matrix `CP'=`A'[1...,1]
    return matrix curves=`C'
    return matrix influence=`I'
    return matrix unitid=`UID'
    return matrix cutpoints=`CP'
    return matrix cutpoint_diagnostics=`A'
    return matrix numerical=`numerical'
    return scalar N_numerical=1
    return scalar selectionfailed=`FAIL'
    return scalar separation=`SEP'
    return scalar minvar=`MINVAR'
    return scalar N=`N'
    return scalar N_target=`NT'
    return scalar floor_n=`BOUNDS'[1,1]
    return scalar clip_n=`BOUNDS'[1,2]
    return scalar bandwidth=0
    return local nuisance "full-sample common-link QMLE with separated support midpoints"
end
