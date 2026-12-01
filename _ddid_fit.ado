*! ddid 0.8.1 30nov2026 -- canonical 2x2 point estimation engine
program define _ddid_fit, rclass
    version 17.0
    syntax varlist(numeric min=3 max=3) [if] [in], METHOD(string) DESIGN(string) ///
        GRID(name) [FOLD(varname numeric) ID(varname) MOMents(varlist numeric) VARMETHOD(string) ///
        PSCore(varlist numeric) VFLOOR(real 0.000001) PCLIP(real 0.000001) ///
        MEANBOUND(real 100000000) VARIANCEBOUND(real 1000000000000) ENDPOINTS(numlist min=2 max=2)]
    _ddid_load
    marksample use
    tokenize `varlist'
    local y `1'
    local d `2'
    local t `3'
    if "`varmethod'"=="" {
        if inlist("`method'","sieve_gaussian","flexible") local varmethod residual
        else local varmethod rawmoment
    }
    if !inlist("`varmethod'","rawmoment","residual") exit 198
    local residual=("`varmethod'"=="residual" & inlist("`method'","sieve_gaussian","flexible"))
    markout `use' `moments' `pscore' `fold'
    if !inlist("`method'","gaussian","sieve_gaussian","flexible_link","flexible","kw") | !inlist("`design'","panel","rcs") exit 198
    if `vfloor'<=0 | `variancebound'<=`vfloor' | `pclip'<=0 | `pclip'>=.25 | `meanbound'<=0 exit 198
    if colsof(`grid')!=1 | rowsof(`grid')<1 exit 503
    quietly count if `use' & (!inlist(`d',0,1) | !inlist(`t',0,1))
    if r(N) exit 459
    quietly count if `use' & `d'==1 & `t'==1
    local nt = r(N)
    if `nt'==0 {
        noisily di as error "No treated post-treatment observations"
        exit 2000
    }
    quietly count if `use'
    local n = r(N)
    local floor_n = 0
    local clip_n = 0
    tempvar factual term
    quietly generate double `factual' = .
    quietly generate double `term' = .
    tempname curves numerical one_numerical
    local n_numerical=0
    matrix `curves' = J(rowsof(`grid'),3,.)
    matrix colnames `curves' = y factual counterfactual
    tempname fd gdist
    if "`endpoints'"!="" {
        // Empirical factual distribution on actual treated-post observations.
        mata: _ddid_distribution_empirical("`fd'","`y'","`use'","`d'","`t'",`nt')
    }

    if inlist("`method'","gaussian","flexible_link") {
        // Fully interacted observed untreated cells. The missing d*t cell
        // is predicted through additive conditional mean/log-variance trends.
        tempvar gd gt mu vv
        quietly generate double `gd' = `d'
        quietly generate double `gt' = `t'
        local gx `gd' `gt' `moments'
        foreach x of local moments {
            tempvar dx tx
            quietly generate double `dx' = `d'*`x'
            quietly generate double `tx' = `t'*`x'
            local gx `gx' `dx' `tx'
        }
        capture noisily _ddid_qmle `y' if `use' & !(`d'==1 & `t'==1), design(`gx') generate(`mu' `vv')
        local fitrc=_rc
        if `fitrc' {
            noisily display as error "ddid nuisance failure: method=`method'; Gaussian likelihood; pooled untreated cells; r(`fitrc')."
            exit `fitrc'
        }
        matrix `one_numerical'=r(numerical)
        matrix `numerical'=(0,-1,`one_numerical')
        local n_numerical=1
        if r(stationarity_override)==1 noisily display as text "ddid numerical verification: method=`method'; Gaussian likelihood; pooled untreated cells."
        quietly count if `use' & (missing(`mu',`vv') | `vv'<=0)
        if r(N) {
            noisily di as error "Gaussian QMLE produced invalid moments on the evaluation support"
            exit 459
        }
        quietly count if `use' & (`vv'<`vfloor' | `vv'>`variancebound')
        local floor_n = r(N)
        quietly replace `mu' = max(-`meanbound',min(`meanbound',`mu')) if `use'
        quietly replace `vv' = max(`vfloor',min(`variancebound',`vv')) if `use'
        if "`endpoints'"!="" {
            mata: _ddid_distribution_gaussian("`gdist'","`mu'","`vv'","`use'","`d'","`t'",`nt')
        }
        forvalues j=1/`=rowsof(`grid')' {
            local yy : display %24.17g `grid'[`j',1]
            quietly replace `factual' = (`y'<=`yy') if `use' & `d'==1 & `t'==1
            quietly summarize `factual' if `use' & `d'==1 & `t'==1, meanonly
            matrix `curves'[`j',1] = `yy'
            matrix `curves'[`j',2] = r(mean)
            quietly replace `term' = normal((`yy'-`mu')/sqrt(`vv')) if `use' & `d'==1 & `t'==1
            quietly summarize `term' if `use' & `d'==1 & `t'==1, meanonly
            matrix `curves'[`j',3] = r(mean)
        }
        if "`method'"=="flexible_link" {
            local linkdist
            if "`endpoints'"!="" local linkdist `gdist'
            mata: _ddid_link_curve("`curves'","`grid'","`y'","`mu'","`vv'","`use'","`d'","`t'","`linkdist'")
        }
    }
    else {
        tempvar ff cell ysq p00 p01 p10 p11 odds m00 m01 m10 s00 s01 s10 v00 v01 v10 ms vs
        quietly generate byte `cell' = 2*`d'+`t' if `use'
        if !`residual' quietly generate double `ysq' = `y'^2 if `use'
        else quietly generate double `ysq' = .
        if inlist("`method'","flexible","sieve_gaussian") & !`residual' {
            quietly count if `use' & missing(`ysq')
            if r(N) {
                noisily di as error "Squared outcomes exceed the numeric range; rescale the outcome before flexible estimation"
                exit 459
            }
        }
        foreach v in p00 p01 p10 p11 m00 m01 m10 s00 s01 s10 {
            quietly generate double ``v'' = .
        }
        local fullsample=0
        if "`method'"=="kw" {
            quietly generate byte `ff' = 1 if `use'
            local folds 1
        }
        else {
            if "`fold'"=="" {
                noisily di as error "Flexible estimation requires a fixed fold variable"
                exit 198
            }
            quietly generate double `ff' = `fold' if `use'
            quietly levelsof `ff' if `use', local(folds)
            local nf : word count `folds'
            local fullsample=(`nf'==1 & "`folds'"=="0")
            quietly count if `use' & (`ff'<0 | `ff'!=floor(`ff') | (`ff'==0 & !`fullsample'))
            if r(N) exit 459
            if `nf'<2 & !`fullsample' {
                noisily di as error "Cross-fitting requires at least two observed folds in each comparison; use nocrossfit explicitly for full-sample estimation"
                exit 459
            }
        }
        local kp : word count `pscore'
        local kp = `kp'+1
        local km : word count `moments'
        local km = `km'+1
        foreach f of local folds {
            local fitlabel "fold `f'"
            if `fullsample' | "`method'"=="kw" local fitlabel "full sample"
            local train `use'
            if inlist("`method'","flexible","sieve_gaussian") & !`fullsample' local train `use' & `ff'!=`f'
            local test `use' & `ff'==`f'
            if "`method'"=="sieve_gaussian" {
                foreach cc in 00 01 10 11 {
                    quietly replace `p`cc''=.5 if `test'
                }
            }
            else {
            if "`design'"=="panel" {
                quietly count if `train' & `t'==0
                local nfit = r(N)
                capture quietly logit `d' `pscore' if `train' & `t'==0, nolog iterate(200)
                if _rc {
                    noisily di as error "Panel propensity logit failed in `fitlabel'"
                    exit 430
                }
                if e(N)!=`nfit' | e(rank)!=`kp' | e(converged)!=1 {
                    noisily di as error "Panel propensity fit has separation, rank deficiency, or nonconvergence in `fitlabel'"
                    exit 459
                }
                tempvar pr
                quietly predict double `pr', pr
                quietly replace `p11' = `pr' if `test'
                quietly replace `p00' = 1-`pr' if `test'
                quietly replace `p01' = 1-`pr' if `test'
                quietly replace `p10' = `pr' if `test'
                quietly drop `pr'
            }
            else {
                forvalues c=0/3 {
                    quietly count if `train' & `cell'==`c'
                    if r(N)==0 {
                        noisily di as error "An RCS training cell is empty in `fitlabel'"
                        exit 2000
                    }
                }
                quietly count if `train'
                local nfit = r(N)
                capture quietly mlogit `cell' `pscore' if `train', baseoutcome(0) nolog iterate(200)
                if _rc {
                    noisily di as error "RCS propensity multinomial logit failed in `fitlabel'"
                    exit 430
                }
                if e(N)!=`nfit' | e(rank)!=3*`kp' | e(converged)!=1 {
                    noisily di as error "RCS propensity fit has separation, rank deficiency, or nonconvergence in `fitlabel'"
                    exit 459
                }
                foreach c in 00 01 10 11 {
                    local cn = real(substr("`c'",1,1))*2+real(substr("`c'",2,1))
                    tempvar pr
                    quietly predict double `pr', outcome(`cn') pr
                    quietly replace `p`c'' = `pr' if `test'
                    quietly drop `pr'
                }
            }
            }
            if inlist("`method'","flexible","sieve_gaussian") {
                foreach c in 00 01 10 {
                    local cd = real(substr("`c'",1,1))
                    local ct = real(substr("`c'",2,1))
                    local equations m s
                    if `residual' local equations m
                    foreach a of local equations {
                        local dep `y'
                        if "`a'"=="s" local dep `ysq'
                        capture quietly regress `dep' `moments' if `train' & `d'==`cd' & `t'==`ct'
                        if _rc {
                            noisily di as error "Moment regression failed in cell `c', `fitlabel'"
                            exit 459
                        }
                        if e(rank)!=`km' | e(df_r)<=0 {
                            noisily di as error "Moment design is rank deficient or too small in cell `c', `fitlabel'"
                            exit 459
                        }
                        tempvar pred
                        quietly predict double `pred', xb
                        quietly replace ``a'`c'' = `pred' if `test'
                        if `residual' {
                            // Own-training residuals: mean and variance stages
                            // are jointly refitted inside every outer fold/draw.
                            tempvar residualsq vpred
                            quietly generate double `residualsq'=(`y'-`pred')^2 if `train' & `d'==`cd' & `t'==`ct'
                            quietly count if `train' & `d'==`cd' & `t'==`ct' & missing(`residualsq')
                            if r(N) {
                                noisily di as error "Squared residuals exceed the numeric range in cell `c', `fitlabel'"
                                exit 459
                            }
                            local varopts
                            if "`moments'"!="" local varopts design(`moments')
                            capture noisily _ddid_varfit `residualsq' if `train' & `d'==`cd' & `t'==`ct', generate(`vpred') `varopts'
                            local fitrc=_rc
                            if `fitrc' {
                                noisily display as error "ddid nuisance failure: method=`method'; residual variance; cell=`c'; fold=`f'; r(`fitrc')."
                                exit `fitrc'
                            }
                            matrix `one_numerical'=r(numerical)
                            matrix `numerical'=nullmat(`numerical') \ (`f',2*`cd'+`ct',`one_numerical')
                            local ++n_numerical
                            if r(stationarity_override)==1 noisily display as text "ddid numerical verification: method=`method'; residual variance; cell=`c'; fold=`f'."
                            quietly count if `test' & (missing(`vpred') | `vpred'<=0)
                            if r(N) {
                                noisily di as error "Residual variance prediction is invalid in cell `c', `fitlabel'"
                                exit 459
                            }
                            // Store variance itself; do not re-create and
                            // subtract large second moments numerically.
                            quietly replace `s`c''=`vpred' if `test'
                            quietly drop `residualsq' `vpred'
                        }
                        quietly drop `pred'
                    }
                }
            }
        }
        quietly count if `use' & missing(`p00',`p01',`p10',`p11')
        if r(N) {
            noisily di as error "Propensity prediction is missing on the evaluation support"
            exit 459
        }
        foreach c in 00 01 10 11 {
            quietly count if `use' & (`p`c''<`pclip' | `p`c''>1-`pclip')
            local clip_n = `clip_n'+r(N)
            quietly replace `p`c''=max(`pclip',min(1-`pclip',`p`c'')) if `use'
        }
        if inlist("`method'","flexible","sieve_gaussian") {
            quietly count if `use' & missing(`m00',`m01',`m10',`s00',`s01',`s10')
            if r(N) {
                noisily di as error "Moment prediction is missing on the evaluation support"
                exit 459
            }
            foreach c in 00 01 10 {
                // Legacy raw-moment calculation is unchanged. Residual mode stores the
                // directly estimated positive variance in s`c'.
                if `residual' quietly generate double `v`c''=`s`c'' if `use'
                else quietly generate double `v`c'' = `s`c''-`m`c''^2 if `use'
                quietly count if `use' & (`v`c''<`vfloor' | `v`c''>`variancebound')
                local floor_n = `floor_n'+r(N)
                quietly replace `v`c'' = max(`vfloor',min(`variancebound',`v`c'')) if `use'
                quietly replace `m`c'' = max(-`meanbound',min(`meanbound',`m`c'')) if `use'
            }
            quietly generate double `ms' = `m10'+`m01'-`m00' if `use'
            quietly generate double `vs' = `v10'*`v01'/`v00' if `use'
            quietly count if `use' & (missing(`ms',`vs') | `vs'<=0)
            if r(N) {
                noisily di as error "Transported counterfactual moments are invalid"
                exit 459
            }
        }
        if "`endpoints'"!="" & "`method'"=="sieve_gaussian" {
            tempname cdist
            mata: _ddid_distribution_gaussian("`cdist'","`ms'","`vs'","`use'","`d'","`t'",`nt')
        }
        else if "`endpoints'"!="" {
            tempvar knot atomwt atomuse
            quietly generate double `knot' = .
            quietly generate double `atomwt' = .
            quietly generate byte `atomuse' = `use' & !(`d'==1 & `t'==1)
            foreach c in 00 01 10 {
                local cd = real(substr("`c'",1,1))
                local ct = real(substr("`c'",2,1))
                local sg = cond("`c'"=="00",-1,1)
                local weight (`p11'/`p`c'')
                if "`design'"=="panel" & "`c'"=="10" local weight 1
                quietly replace `knot' = `y' if `atomuse' & `d'==`cd' & `t'==`ct'
                if inlist("`method'","flexible","sieve_gaussian") quietly replace `knot' = `ms'+sqrt(`vs'/`v`c'')*(`y'-`m`c'') if `atomuse' & `d'==`cd' & `t'==`ct'
                quietly replace `atomwt' = `sg'*`weight'/`nt' if `atomuse' & `d'==`cd' & `t'==`ct'
            }
            tempname cdist
            mata: _ddid_distribution_atoms("`cdist'","`knot'","`atomwt'","`atomuse'")
        }
        forvalues j=1/`=rowsof(`grid')' {
            local yy : display %24.17g `grid'[`j',1]
            quietly replace `factual' = (`y'<=`yy') if `use' & `d'==1 & `t'==1
            quietly summarize `factual' if `use' & `d'==1 & `t'==1, meanonly
            matrix `curves'[`j',1] = `yy'
            matrix `curves'[`j',2] = r(mean)
            if "`method'"=="sieve_gaussian" {
                quietly replace `term'=normal((`yy'-`ms')/sqrt(`vs')) if `use' & `d'==1 & `t'==1
                quietly summarize `term' if `use' & `d'==1 & `t'==1, meanonly
                matrix `curves'[`j',3]=r(mean)
                continue
            }
            quietly replace `term' = 0 if `use'
            foreach c in 00 01 10 {
                local cd = real(substr("`c'",1,1))
                local ct = real(substr("`c'",2,1))
                local sg = cond("`c'"=="00",-1,1)
                local threshold (`yy')
                if inlist("`method'","flexible","sieve_gaussian") local threshold (`m`c''+sqrt(`v`c''/`vs')*(`yy'-`ms'))
                local weight (`p11'/`p`c'')
                if "`design'"=="panel" & "`c'"=="10" local weight 1
                quietly replace `term' = `sg'*`weight'*(`y'<=`threshold') if `use' & `d'==`cd' & `t'==`ct'
            }
            quietly summarize `term' if `use', meanonly
            matrix `curves'[`j',3] = r(sum)/`nt'
        }
    }
    if `n_numerical'>0 {
        matrix colnames `numerical'=fold cell likelihood N optimizer_flag iterations accepted verified score_norm score_tol min_curvature max_curvature newton_step
        return matrix numerical=`numerical'
    }
    return scalar N_numerical=`n_numerical'
    return matrix curves = `curves' 
    return scalar N_target = `nt'
    return scalar N = `n'
    return scalar floor_n = `floor_n'
    return scalar clip_n = `clip_n'
    return local method "`method'"
    if "`endpoints'"!="" {
        return local factual_distribution "`fd'"
        if inlist("`method'","gaussian","flexible_link") return local cf_distribution "`gdist'"
        else return local cf_distribution "`cdist'"
    }
end
