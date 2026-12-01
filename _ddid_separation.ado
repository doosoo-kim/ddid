*! ddid 0.8.1 30nov2026 -- numerical binary/multinomial separation certificate
program define _ddid_separation, rclass
    version 17.0
    syntax varname(numeric) [if] [in], [DESign(varlist numeric) CATEGORIES(integer 2)]
    marksample use
    markout `use' `design'
    if !inlist(`categories',2,4) exit 198
    quietly count if `use' & (`varlist'<0 | `varlist'>=`categories' | `varlist'!=floor(`varlist'))
    if r(N) exit 459
    capture mata: _ddid_sep_version()
    if _rc {
        quietly findfile _ddid_separation.mata
        quietly do "`r(fn)'"
    }
    tempname diagnostic certificate
    mata: _ddid_sep_stata("`varlist'","`design'","`use'",`categories',"`diagnostic'","`certificate'")
    matrix colnames `diagnostic'=separated objective min_margin max_coefficient converged lp_rc
    return scalar separated=`diagnostic'[1,1]
    return scalar lp_rc=`diagnostic'[1,6]
    return matrix diagnostics=`diagnostic'
    return matrix certificate=`certificate'
end
