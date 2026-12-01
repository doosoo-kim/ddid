*! ddid 0.8.1 30nov2026
program define _ddid_collect_post, eclass
    version 17.0
    syntax, DRAWS(name) DIRectory(string) REPS(integer) WORKERS(integer)
    tempname C reports diagnostics selection grid numerical scale
    quietly _ddid_estimate
    matrix `C'=r(curves)
    matrix `reports'=r(reports)
    matrix `diagnostics'=r(diagnostics)
    matrix `selection'=r(sieve_selection)
    local numericalopts
    if r(N_numerical)>0 {
        matrix `numerical'=r(numerical)
        local numericalopts numerical(`numerical')
    }
    matrix `grid'=r(grid)
    local n=r(N)
    local a=r(A)
    local npilot : char _dta[ddid_N_pilot]
    local dropped : char _dta[ddid_N_dropped]
    local inputn : char _dta[ddid_inputn]
    if "`npilot'"=="" local npilot=0
    if "`dropped'"=="" local dropped=0
    if "`inputn'"=="" local inputn=`n'
    local vce : char _dta[ddid_vce]
    local scaleopts
    if "`vce'"=="multiplier" {
        quietly _ddid_jobmath
        mata: ddid_jobs_cached_scale("`directory'/influence.bin",rows(st_matrix("`C'")),"`scale'")
        mata: ddid_jobs_drop_if()
        local scaleopts scale(`scale') ifcache(`"`directory'/influence.bin"')
    }
    _ddid_results, curves(`C') reports(`reports') diagnostics(`diagnostics') selection(`selection') ///
        grid(`grid') n(`n') a(`a') reps(`reps') workers(`workers') draws(`draws') `numericalopts' `scaleopts'
    ereturn local jobdir `"`directory'"'
    ereturn local cmdline `"ddid_collect using "`directory'""'
    ereturn scalar N_pilot=`npilot'
    ereturn scalar N_balance_dropped=`dropped'
    ereturn scalar N_input=`inputn'
    ereturn scalar prepared=0
end

