*! ddid 0.8.1 -- finite-support saturated-cell panel estimator
program define _ddid_finite_fit, rclass
    version 17.0
    syntax varlist(numeric min=3 max=3) [if] [in], ID(varname) METHOD(string) ///
        [GRID(name) SUPPORT(numlist ascending) CELLS(varlist numeric) ///
         MOMENTS(varlist numeric) FOLD(varname numeric) CUTPOINTS(name) SEPARATION(real -1) ///
         VFLOOR(real .000001) MEANBOUND(real 100000000) VARIANCEBOUND(real 1000000000000)]
    marksample use
    if "`cells'"!="" & "`moments'"!="" {
        di as error "Specify cells() only for the saturated finite-support fit"
        exit 198
    }
    if "`cells'"=="" local cells `moments'
    markout `use' `cells'
    markout `use' `id', strok
    if ("`grid'"=="")==("`support'"=="") {
        di as error "Supply exactly one known support grid: grid() or support()"
        exit 198
    }
    if !inlist("`method'","flexible","flexible_link") exit 198
    if missing(`separation') | (`separation'<=0 & `separation'!=-1) exit 198
    tokenize `varlist'
    local y `1'
    local d `2'
    local t `3'
    preserve
    quietly keep if `use'
    capture assert inlist(`d',0,1) & inlist(`t',0,1)
    if _rc {
        restore
        di as error "Finite-support inference requires a canonical two-period panel"
        exit 459
    }
    quietly sort `id' `t'
    capture by `id': assert _N==2 & `t'[1]==0 & `t'[2]==1 & `d'[1]==`d'[2]
    if _rc {
        restore
        di as error "Finite-support inference requires one complete pre/post panel per id"
        exit 459
    }
    foreach x of local cells {
        capture by `id': assert `x'[1]==`x'[2]
        if _rc {
            restore
            di as error "Finite-cell covariates must be baseline values repeated over both periods"
            exit 459
        }
    }
    if "`method'"=="flexible_link" {
        tempname supportgrid
        if "`support'"!="" {
            mata: st_matrix("`supportgrid'",strtoreal(tokens("`support'"))')
            local grid `supportgrid'
        }
        local lm
        if "`cells'"!="" local lm moments(`cells')
        capture noisily _ddid_finite_link `y' `d' `t', id(`id') grid(`grid') ///
            `lm' separation(`separation') vfloor(`vfloor') meanbound(`meanbound') variancebound(`variancebound')
        local rc=_rc
        if !`rc' return add
        restore
        if `rc' exit `rc'
        exit
    }
    tempvar cell
    if "`cells'"!="" quietly egen long `cell'=group(`cells')
    else quietly generate long `cell'=1
    tempname S C U M A FAIL SEP N NT
    if "`support'"!="" {
        mata: st_matrix("`S'",strtoreal(tokens("`support'"))')
        local grid `S'
    }
    capture mata: assert(_ddid_finite_version()==801)
    if _rc {
        capture mata: mata drop _ddid_fs_*()
        capture mata: mata drop _ddid_finite_version()
        quietly findfile _ddid_finite.mata
        quietly do "`r(fn)'"
    }
    capture noisily mata: _ddid_fs_fit_stata("`y'","`d'","`t'","`cell'", ///
        "`grid'","`cutpoints'","`method'",`separation', ///
        tokens("`C' `U' `M' `A' `FAIL' `SEP' `N' `NT'"))
    local rc=_rc
    restore
    if `rc' {
        di as error "Finite-support fit failed: check known support, complete panels, and positive-variance covariate cells"
        exit `rc'
    }
    matrix colnames `C'=y factual counterfactual
    matrix colnames `M'=cell n_treated n_control mean10 mean01 mean00 var10 var01 var00 mean_cf var_cf
    matrix colnames `A'=cutpoint selected minimum_distance
    return matrix curves=`C'
    return matrix cutpoints=`U'
    return matrix cell_moments=`M'
    return matrix cutpoint_diagnostics=`A'
    return scalar selectionfailed=`FAIL'
    return scalar separation=`SEP'
    return scalar N=`N'
    return scalar N_target=`NT'
    return scalar floor_n=0
    return scalar clip_n=0
    return scalar N_numerical=0
    return local nuisance "unsplit saturated finite covariate cells"
end
