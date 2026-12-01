*! ddid 0.8.1 30nov2026
program define ddid_collect, rclass
    version 17.0
    syntax using/ [, RAW NODISPLAY]
    local directory `"`using'"'
    quietly _ddid_jobguard, directory(`"`directory'"') action(verify)
    quietly _ddid_jobguard, directory(`"`directory'"') action(unlocked)
    preserve
    quietly use `"`directory'/settings.dta"', clear
    local reps=reps[1]
    local seed=seed[1]
    local workers=workers[1]
    local h=nrow[1]
    local m=ncol[1]
    local vce=vce[1]
    local finite_fallback=0
    capture confirm variable finite_fallback
    if !_rc local finite_fallback=finite_fallback[1]
    restore
    local failopt
    if `finite_fallback' local failopt finitefail
    local nuisance_failures=0
    local k=`h'*`m'
    tempname draws v returndraws
    matrix `draws'=J(`reps',`k',.)
    forvalues b=1/`reps' {
        capture confirm file `"`directory'/draw_`b'.failed.dta"'
        if !_rc {
            display as error "Replication `b' failed. Collection never drops or replaces failed draws."
            exit 498
        }
        capture confirm file `"`directory'/draw_`b'.done.dta"'
        if _rc {
            display as error "Replication `b' is unfinished; finish all workers before collection."
            exit 498
        }
        local drawseed=mod(`seed'+104729*`b',2147483646)+1
        quietly _ddid_jobread, directory(`"`directory'"') rep(`b') k(`k') seed(`drawseed') `failopt'
        if r(failure_code)>0 local ++nuisance_failures
        matrix `v'=r(values)
        matrix `draws'[`b',1]=`v''
    }
    if "`raw'"=="" {
        // ereturn matrix transfers ownership of its input matrix. Keep the
        // r-class copy separate from the matrix passed to the e-class poster.
        matrix `returndraws'=`draws'
        local rngstate `c(rngstate)'
        preserve
        capture noisily {
            quietly use `"`directory'/input.dta"', clear
            quietly _ddid_collect_post, draws(`draws') directory(`"`directory'"') reps(`reps') workers(`workers')
        }
        local rc=_rc
        restore
        quietly set rngstate `rngstate'
        if `rc' exit `rc'
        if "`nodisplay'"=="" _ddid_display
        return matrix draws=`returndraws'
    }
    else return matrix draws=`draws'
    return scalar reps=`reps'
    return scalar seed=`seed'
    return scalar workers=`workers'
    return scalar nrow=`h'
    return scalar ncol=`m'
    return scalar nuisance_failures=`nuisance_failures'
    return local vce "`vce'"
    return local directory `"`directory'"'
end
