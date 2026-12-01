*! ddid 0.8.1 -- finite-support saturated-cell influence estimates
program define _ddid_finite_if, rclass
    version 17.0
    syntax varlist(numeric min=3 max=3) [if] [in], ID(varname numeric) METHOD(string) ///
        GRID(name) [CELLS(varlist numeric) CUTPOINTS(name) SEPARATION(real -1) ///
        VFLOOR(real .000001) MEANBOUND(real 100000000) VARIANCEBOUND(real 1000000000000)]
    marksample use
    markout `use' `id' `cells'
    tokenize `varlist'
    local y `1'
    local d `2'
    local t `3'
    local cellopt
    if "`cells'"!="" local cellopt cells(`cells')
    local cpopt
    if "`cutpoints'"!="" local cpopt cutpoints(`cutpoints')
    quietly _ddid_finite_fit `y' `d' `t' if `use', method(`method') id(`id') ///
        grid(`grid') `cellopt' `cpopt' separation(`separation') ///
        vfloor(`vfloor') meanbound(`meanbound') variancebound(`variancebound')
    if "`method'"=="flexible_link" {
        if r(selectionfailed) {
            di as error "Finite-support common-link inference requires separated donor-recipient transports at every support midpoint."
            di as error "The sample support-gap diagnostic failed; no multiplier draws were generated."
            exit 459
        }
        return add
        exit
    }
    tempname C CP M A IF UID FAIL MINVAR
    matrix `C'=r(curves)
    matrix `CP'=r(cutpoints)
    matrix `M'=r(cell_moments)
    local N=r(N)
    local NT=r(N_target)
    local sep=r(separation)
    local fitfailed=r(selectionfailed)
    capture mata: assert(_ddid_finite_if_version()==801)
    if _rc {
        capture mata: mata drop _ddid_finite_if_*()
        quietly findfile _ddid_finite_if.mata
        quietly do "`r(fn)'"
    }
    preserve
    quietly keep if `use'
    quietly sort `id' `t'
    tempvar cell
    if "`cells'"!="" quietly egen long `cell'=group(`cells')
    else quietly generate long `cell'=1
    capture noisily mata: _ddid_finite_if_stata("`y'","`d'","`t'","`id'", ///
        "`cell'","`C'","`M'","`CP'","`method'",`sep', ///
        tokens("`IF' `UID' `A' `FAIL' `MINVAR'"))
    local rc=_rc
    restore
    if `rc' exit `rc'
    if `fitfailed' | `FAIL' {
        di as error "Finite-support influence calculation requires all transformed support points to be separated from the cutpoints."
        di as error "The support-gap diagnostic failed; no multiplier draws were generated."
        exit 459
    }
    matrix colnames `A'=cutpoint selected minimum_distance
    return matrix curves=`C'
    return matrix influence=`IF'
    return matrix unitid=`UID'
    return matrix cutpoints=`CP'
    return matrix cell_moments=`M'
    return matrix cutpoint_diagnostics=`A'
    return scalar selectionfailed=0
    return scalar separation=`sep'
    return scalar minvar=`MINVAR'
    return scalar N=`N'
    return scalar N_target=`NT'
    return scalar bandwidth=0
    return scalar N_numerical=0
    return scalar floor_n=0
    return scalar clip_n=0
    return local nuisance "unsplit saturated finite covariate cells"
end
