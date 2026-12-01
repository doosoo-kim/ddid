*! ddid 0.8.1 30nov2026
program define _ddid_load
    version 17.0
    capture mata: assert(_ddid_distribution_version()==801)
    if _rc {
        capture mata: mata drop _ddid_distribution_*()
        quietly findfile _ddid_distribution.mata
        quietly do `"`r(fn)'"'
    }
    capture mata: assert(_ddid_shape_version()==708)
    if _rc {
        quietly findfile _ddid_shape.mata
        quietly do `"`r(fn)'"'
    }
    capture mata: _ddid_stack_version()
    if _rc {
        quietly findfile _ddid_stack.mata
        quietly do `"`r(fn)'"'
    }
end
