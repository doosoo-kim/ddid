*! ddid 0.8.1 30nov2026
program define _ddid_jobunlock, rclass
    version 17.0
    syntax, PATH(string)
    local removed 0
    forvalues attempt=1/5 {
        capture rmdir `"`path'"'
        if !_rc {
            local removed 1
            continue, break
        }
        mata: st_local("exists",strofreal(direxists(st_local("path"))))
        if !`exists' {
            local removed 1
            continue, break
        }
        if `attempt'<5 sleep 200
    }
    if !`removed' {
        display as error `"Worker lock could not be released: `path'"'
        display as error "Completed draws remain saved. Inspect the lock after the worker exits."
    }
    return scalar removed=`removed'
end
