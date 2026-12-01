*! ddid 0.8.1 30nov2026
program define ddid_worker, rclass
    version 17.0
    syntax using/, WORKer(integer) [WORKers(integer 0)]
    local directory `"`using'"'
    if missing(`worker') | `worker'<1 error 198
    quietly _ddid_jobguard, directory(`"`directory'"') action(verify)
    preserve
    quietly use `"`directory'/settings.dta"', clear
    local reps=reps[1]
    local seed=seed[1]
    local storedworkers=workers[1]
    local h=nrow[1]
    local m=ncol[1]
    local vce=vce[1]
    local finite_fallback=0
    capture confirm variable finite_fallback
    if !_rc local finite_fallback=finite_fallback[1]
    restore
    if `workers'==0 local workers=`storedworkers'
    if `workers'!=`storedworkers' | `worker'>`workers' {
        display as error "worker() must belong to the worker partition recorded at preparation."
        exit 198
    }
    local k=`h'*`m'
    local lock `"`directory'/worker_`worker'.lock"'
    capture mkdir `"`lock'"'
    if _rc {
        display as error "Worker `worker' is already active or has a stale lock."
        display as error "Do not remove its lock until the original Stata process has stopped."
        exit 603
    }
    local rngstate `c(rngstate)'
    tempname prior
    _estimates hold `prior', restore nullok
    preserve
    local finished 0
    local reused 0
    local active_rep 0
    local drawseed 0
    local nuisance_failures 0
    local numerical_verified_total 0
    local failopt
    if `finite_fallback' local failopt finitefail
    capture noisily {
        if "`vce'"=="multiplier" {
            quietly _ddid_jobmath
            mata: ddid_jobs_load_if(st_local("directory")+"/influence.bin")
        }
        if `worker'<=`reps' {
            forvalues b=`worker'(`workers')`reps' {
                local active_rep=`b'
                local drawseed=mod(`seed'+104729*`b',2147483646)+1
                capture confirm file `"`directory'/draw_`b'.failed.dta"'
                if !_rc {
                    display as error "Draw `b' previously failed. Its failure record is retained; no automatic retries are performed."
                    exit 498
                }
                capture confirm file `"`directory'/draw_`b'.done.dta"'
                if !_rc {
                    quietly _ddid_jobread, directory(`"`directory'"') rep(`b') k(`k') seed(`drawseed') `failopt'
                    if r(failure_code)>0 local ++nuisance_failures
                    local ++reused
                    continue
                }
                quietly set seed `drawseed'
                tempname values fit numerical
                local numerical_rows=0
                local numerical_verified=0
                local nuisance_rc=0
                if "`vce'"=="multiplier" {
                    mata: ddid_jobs_multiplier(st_local("directory")+"/influence.bin",st_local("values"))
                }
                else {
                    quietly use `"`directory'/input.dta"', clear
                    local design : char _dta[ddid_design]
                    local sampling : char _dta[ddid_sampling]
                    confirm numeric variable _ddid_id _ddid_fold _ddid_t
                    if "`design'"=="panel" {
                        tempvar newcluster newid
                        quietly bsample, cluster(_ddid_id) strata(_ddid_fold) idcluster(`newcluster')
                        quietly egen double `newid'=group(_ddid_fold `newcluster')
                        drop _ddid_id `newcluster'
                        rename `newid' _ddid_id
                    }
                    else if "`design'"=="rcs" {
                        if "`sampling'"=="fixedwave" quietly bsample, strata(_ddid_fold _ddid_t)
                        else quietly bsample, strata(_ddid_fold)
                        quietly replace _ddid_id=_n
                    }
                    else {
                        display as error "The prepared dataset has an invalid ddid_design characteristic."
                        exit 198
                    }
                    capture noisily _ddid_estimate
                    local fitrc=_rc
                    if `fitrc' {
                        noisily display as error "ddid bootstrap nuisance failure: worker=`worker'; draw=`b'; seed=`drawseed'; r(`fitrc'). See the estimator/cell/fold diagnostics above."
                        exit `fitrc'
                    }
                    else {
                        matrix `fit'=r(curves)
                        local numerical_rows=r(N_numerical)
                        if `numerical_rows'>0 {
                            matrix `numerical'=r(numerical)
                            mata: st_local("numerical_verified",strofreal(sum(st_matrix("`numerical'")[,11])))
                        }
                    }
                    if rowsof(`fit')!=`h' | colsof(`fit')!=`m' {
                        display as error "Draw `b' returned a different number of CDF coordinates."
                        exit 503
                    }
                    mata: st_matrix(st_local("values"),vec(st_matrix(st_local("fit"))))
                }
                if `nuisance_rc'==0 mata: assert(!hasmissing(st_matrix(st_local("values"))))
                else mata: assert(all(st_matrix(st_local("values")):>=.))
                if `numerical_rows'>0 {
                    quietly clear
                    quietly svmat double `numerical', names(col)
                    quietly generate long replicate=`b'
                    quietly generate double draw_seed=`drawseed'
                    quietly save `"`directory'/draw_`b'.numerical.dta"', replace
                    if `numerical_verified'>0 noisily display as text "ddid draw `b': `numerical_verified' likelihood fits passed independent verification with optimizer flag zero."
                    local numerical_verified_total=`numerical_verified_total'+`numerical_verified'
                }
                matrix colnames `values'=value
                quietly clear
                quietly svmat double `values', names(col)
                quietly save `"`directory'/draw_`b'.dta"', replace
                quietly checksum `"`directory'/draw_`b'.dta"'
                local crc=r(checksum)
                local bytes=r(filelen)
                quietly clear
                quietly set obs 1
                generate str24 build="0.8.1-20261130"
                generate long replicate=`b'
                generate double draw_seed=`drawseed'
                generate double result_crc=`crc'
                generate double result_bytes=`bytes'
                generate int failure_code=`nuisance_rc'
                generate long numerical_rows=`numerical_rows'
                generate long numerical_verified=`numerical_verified' 
                quietly save `"`directory'/draw_`b'.done.dta"', replace
                local ++finished
                if `finished'==1 | mod(`finished',25)==0 | `b'+`workers'>`reps' {
                    noisily display as text "ddid worker `worker': `finished' new draws completed; no failed draws are silently discarded."
                }
            }
        }
    }
    local rc=_rc
    if "`vce'"=="multiplier" capture mata: ddid_jobs_drop_if()
    if `rc' & `active_rep'>0 {
        quietly clear
        quietly set obs 1
        generate long replicate=`active_rep'
        generate double draw_seed=`drawseed'
        generate int return_code=`rc'
        capture quietly save `"`directory'/draw_`active_rep'.failed.dta"'
    }
    restore
    quietly set rngstate `rngstate'
    quietly _ddid_jobunlock, path(`"`lock'"')
    local removed=r(removed)
    if `rc' {
        display as error "ddid worker `worker' stopped at replication `active_rep' (r(`rc'))."
        display as error `"Inspect the worker log and failure record in `directory'."'
        exit `rc'
    }
    if !`removed' exit 603
    tempname fh
    file open `fh' using `"`directory'/worker_`worker'.done"', write replace text
    file write `fh' "0.8.1-20261130" _n "complete" _n
    file close `fh'
    return scalar completed=`finished'
    return scalar reused=`reused'
    return scalar nuisance_failures=`nuisance_failures'
    return scalar numerical_verified=`numerical_verified_total' 
    return scalar worker=`worker'
    return scalar workers=`workers'
    return local directory `"`directory'"'
end
