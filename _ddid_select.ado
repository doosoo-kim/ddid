*! ddid 0.8.1 30nov2026 -- common ordered-prefix nuisance design reduction
program define _ddid_select, rclass
    version 17.0
    syntax varlist(numeric min=3 max=3) [if] [in], METHOD(string) DESIGN(string) ///
        [FOLD(varname numeric) MOMents(varlist numeric) PSCore(varlist numeric) REDUCTION(string)]
    marksample use, novarlist
    tokenize `varlist'
    local d `2'
    local t `3'
    // Selection uses designs and group/time/fold membership, never outcomes.
    markout `use' `d' `t' `moments' `pscore'
    if "`reduction'"=="" local reduction separation
    if !inlist("`reduction'","none","rank","separation") exit 198
    if !inlist("`method'","flexible","kw") | !inlist("`design'","panel","rcs") exit 198
    local kr : word count `moments'
    local jr : word count `pscore'
    local kr=`kr'+1
    local jr=`jr'+1
    local ku=`kr'
    local ju=`jr'
    local mr=0
    local pr=0
    local ps=0
    local attempts=0
    local lp_calls=0
    local lp_failures=0
    local co=.
    local cm=.
    local chosen_moments `moments'
    local chosen_pscore `pscore'
    tempname selection
    if "`reduction'"!="none" {
        tempvar one cell
        quietly generate byte `one'=1 if `use'
        quietly generate byte `cell'=2*`d'+`t' if `use'
        quietly count if `use' & (!inlist(`d',0,1) | !inlist(`t',0,1))
        if r(N) exit 459
        local folds 1
        local fullsample=0
        if "`method'"=="flexible" {
            if "`fold'"=="" exit 198
            markout `use' `fold'
            quietly levelsof `fold' if `use', local(folds)
            local nf : word count `folds'
            local fullsample=(`nf'==1 & "`folds'"=="0")
            quietly count if `use' & (`fold'<0 | `fold'!=floor(`fold') | (`fold'==0 & !`fullsample'))
            if r(N) exit 459
            if `nf'<2 & !`fullsample' exit 459
        }
        // Both raw moment regressions use one common ordered prefix across
        // all source cells and training folds. Positive residual df required.
        if "`method'"=="flexible" {
            local valid=0
            while !`valid' {
                local valid=1
                foreach f of local folds {
                    local fitlabel "fold `f'"
                    if `fullsample' | "`method'"=="kw" local fitlabel "full sample"
                    foreach c in 0 1 2 {
                        quietly count if `use' & (`fullsample' | `fold'!=`f') & `cell'==`c'
                        if r(N)<=1 {
                            di as error "Moment training cell `c', `fitlabel' cannot support an intercept with positive residual degrees of freedom"
                            exit 2001
                        }
                        if r(N)<=`ku' local valid=0
                        else {
                            capture quietly regress `one' `chosen_moments' if `use' & (`fullsample' | `fold'!=`f') & `cell'==`c'
                            local rc=_rc
                            if `rc' {
                                di as error "Moment design check failed with return code `rc'; no basis reduction is authorized by this error"
                                exit `rc'
                            }
                            if (e(N)-e(df_r))<`ku' | e(df_r)<=0 local valid=0
                        }
                        if !`valid' continue, break
                    }
                    if !`valid' continue, break
                }
                if !`valid' {
                    if `ku'==1 {
                        di as error "Moment training cells cannot support an intercept with positive residual degrees of freedom"
                        exit 459
                    }
                    local last : word `=`ku'-1' of `chosen_moments'
                    local chosen_moments : list chosen_moments - last
                    local --ku
                    local ++mr
                }
            }
        }
        // Propensity design rank is assessed without the outcome. An empty
        // treatment/cell category cannot be repaired by removing regressors.
        local valid=0
        while !`valid' {
            local valid=1
            foreach f of local folds {
                local fitlabel "fold `f'"
                if `fullsample' | "`method'"=="kw" local fitlabel "full sample"
                local train `use'
                if "`method'"=="flexible" & !`fullsample' local train `use' & `fold'!=`f'
                if "`design'"=="panel" local train `train' & `t'==0
                local resp `d'
                local cats=2
                if "`design'"=="rcs" {
                    local resp `cell'
                    local cats=4
                }
                forvalues c=0/`=`cats'-1' {
                    quietly count if `train' & `resp'==`c'
                    if r(N)==0 {
                        di as error "Propensity training category `c' is empty in `fitlabel'; basis reduction cannot repair it"
                        exit 2000
                    }
                }
                quietly count if `train'
                if r(N)<=1 {
                    di as error "Propensity training `fitlabel' cannot support an intercept with positive residual degrees of freedom"
                    exit 2001
                }
                if r(N)<=`ju' local valid=0
                else {
                    capture quietly regress `one' `chosen_pscore' if `train'
                    local rc=_rc
                    if `rc' {
                        di as error "Propensity design check failed with return code `rc'; no basis reduction is authorized by this error"
                        exit `rc'
                    }
                    if (e(N)-e(df_r))<`ju' | e(df_r)<=0 local valid=0
                }
                if !`valid' continue, break
            }
            if !`valid' {
                if `ju'==1 {
                    di as error "Propensity training designs cannot support an intercept with positive residual degrees of freedom"
                    exit 459
                }
                local last : word `=`ju'-1' of `chosen_pscore'
                local chosen_pscore : list chosen_pscore - last
                local --ju
                local ++pr
            }
        }
        if "`reduction'"=="separation" {
            local done=0
            while !`done' {
                local ++attempts
                local separated=0
                local badfit=0
                foreach f of local folds {
                    local fitlabel "fold `f'"
                    if `fullsample' | "`method'"=="kw" local fitlabel "full sample"
                    local train `use'
                    if "`method'"=="flexible" & !`fullsample' local train `use' & `fold'!=`f'
                    if "`design'"=="panel" local train `train' & `t'==0
                    quietly count if `train'
                    local nfit=r(N)
                    if "`design'"=="panel" capture quietly logit `d' `chosen_pscore' if `train', nolog iterate(200)
                    else capture quietly mlogit `cell' `chosen_pscore' if `train', baseoutcome(0) nolog iterate(200)
                    local fitrc=_rc
                    if `fitrc'==1 exit 1
                    local expected=`ju'
                    if "`design'"=="rcs" local expected=3*`ju'
                    if !`fitrc' {
                        if e(N)!=`nfit' | e(rank)!=`expected' | e(converged)!=1 local fitrc=459
                    }
                    local checklp=(`fitrc'!=0)
                    // Extreme fitted probabilities request a certificate;
                    // they never alone authorize a reduction or rejection.
                    if !`fitrc' {
                        forvalues c=0/`=`cats'-1' {
                            tempvar prob
                            if "`design'"=="panel" capture quietly predict double `prob' if `train', pr
                            else capture quietly predict double `prob' if `train', outcome(`c') pr
                            if _rc local fitrc=459
                            else {
                                quietly count if `train' & missing(`prob')
                                if r(N)>0 local fitrc=459
                                quietly count if `train' & (`prob'<=1e-8 | `prob'>=1-1e-8)
                                if r(N)>0 local checklp=1
                            }
                            capture drop `prob'
                            if "`design'"=="panel" continue, break
                        }
                    }
                    if `fitrc' local checklp=1
                    if `checklp' {
                        local ++lp_calls
                        local opt
                        if "`chosen_pscore'"!="" local opt design(`chosen_pscore')
                        capture quietly _ddid_separation `resp' if `train', `opt' categories(`cats')
                        local lprc=_rc
                        if `lprc'==1 exit 1
                        if !`lprc' {
                            local lprc=r(lp_rc)
                            if r(separated) {
                                tempname dg
                                matrix `dg'=r(diagnostics)
                                local separated=1
                                local co=`dg'[1,2]
                                local cm=`dg'[1,3]
                            }
                        }
                        if `lprc' local ++lp_failures
                        if `fitrc' & !`separated' local badfit=`fitrc'
                    }
                    if `separated' continue, break
                }
                if `separated' {
                    if `ju'==1 {
                        di as error "Separation remains in the intercept-only propensity model"
                        exit 430
                    }
                    local last : word `=`ju'-1' of `chosen_pscore'
                    local chosen_pscore : list chosen_pscore - last
                    local --ju
                    local ++ps
                }
                else if `badfit' {
                    di as error "Propensity fitting failed without a verified separation certificate; no further basis reduction is authorized"
                    exit `badfit'
                }
                else local done=1
            }
        }
    }
    matrix `selection'=(`kr',`ku',`jr',`ju',`mr',`pr',`ps',`attempts',`co',`cm',`lp_calls',`lp_failures')
    matrix colnames `selection'=K_requested K_used J_requested J_used moment_rank_drop ps_rank_drop ps_sep_drop attempts cert_obj cert_min lp_calls lp_failures
    return matrix selection=`selection'
    return local moments "`chosen_moments'"
    return local pscore "`chosen_pscore'"
end
