*! ddid 0.8.1 30nov2026
program define _ddid_jobmath
    version 17.0
    capture mata: assert(ddid_jobmath_build()=="0.8.1-20261130")
    if _rc {
        capture mata: assert(findexternal("ddid_jobmath_build()")!=NULL)
        if !_rc {
            display as error "A different ddid job engine is loaded; open a fresh Stata session."
            exit 499
        }
        quietly findfile _ddid_jobmath.mata
        quietly do `"`r(fn)'"'
    }
end

