*! ddid 0.8.1 -- current full nuisance-adjusted influence estimates
program define _ddid_if, rclass
    version 17.0
    syntax varlist(numeric min=3 max=3) [if] [in], METHOD(string) DESIGN(string) ///
        GRID(name) ID(varname numeric) [FOLD(varname numeric) MOMents(varlist numeric) ///
        PSCore(varlist numeric) VFLOOR(real 0.000001) PCLIP(real 0.000001) ///
        MEANBOUND(real 100000000) VARIANCEBOUND(real 1000000000000) BANDwidth(real 0) ///
        VARMETHOD(string) SUPPORT(numlist ascending) CELLS(varlist numeric) CUTPOINTS(name) SEPARATION(real -1)]
    marksample use
    markout `use' `moments' `pscore' `fold' `id'
    tokenize `varlist'
    local y `1'
    local d `2'
    local t `3'
    if "`support'"!="" {
        if "`design'"!="panel" exit 198
        local cellopt
        if "`cells'"=="" local cells `moments'
        if "`cells'"!="" local cellopt cells(`cells')
        local cpopt
        if "`cutpoints'"!="" local cpopt cutpoints(`cutpoints')
        _ddid_finite_if `y' `d' `t' if `use', method(`method') grid(`grid') id(`id') ///
            `cellopt' `cpopt' separation(`separation') ///
            vfloor(`vfloor') meanbound(`meanbound') variancebound(`variancebound')
        return add
        exit
    }
    if "`varmethod'"=="" {
        if inlist("`method'","sieve_gaussian","flexible") local varmethod residual
        else local varmethod rawmoment
    }
    if !inlist("`varmethod'","residual","rawmoment") exit 198
    local residual=("`varmethod'"=="residual" & inlist("`method'","sieve_gaussian","flexible"))
    local opts method(`method') design(`design') grid(`grid') id(`id') ///
        vfloor(`vfloor') pclip(`pclip') meanbound(`meanbound') variancebound(`variancebound') varmethod(`varmethod')
    if "`fold'"!="" local opts `opts' fold(`fold')
    if "`moments'"!="" local opts `opts' moments(`moments')
    if "`pscore'"!="" local opts `opts' pscore(`pscore')
    capture noisily _ddid_fit `y' `d' `t' if `use', `opts'
    local fitrc=_rc
    if `fitrc' {
        noisily display as error "ddid influence-function nuisance fit failed: method=`method'; r(`fitrc')."
        exit `fitrc'
    }
    tempname curves IF UID state numerical one_numerical
    local n_numerical=r(N_numerical)
    local n_target=r(N_target)
    local floor_n=r(floor_n)
    local clip_n=r(clip_n)
    if `n_numerical'>0 matrix `numerical'=r(numerical)
    matrix `curves'=r(curves)
    capture mata: assert(_ddid_if_version()==711)
    if _rc {
        // Replace only this private module when an older build is in memory.
        // Never clear user Mata matrices or unrelated functions.
        capture mata: mata drop _ddid_if_*()
        quietly findfile _ddid_if.mata
        quietly do "`r(fn)'"
    }
    preserve
    quietly keep if `use'
    quietly sort `id' `t'
    tempvar ff one cell ysq
    quietly generate byte `one'=1
    quietly generate byte `cell'=2*`d'+`t'
    quietly generate double `ysq'=`y'^2
    local fullsample=0
    if inlist("`method'","flexible","sieve_gaussian") {
        quietly generate double `ff'=`fold'
        quietly levelsof `ff', local(folds)
        local fullsample=("`folds'"=="0")
    }
    else {
        quietly generate byte `ff'=1
        local folds 1
    }
    mata: `state' = _ddid_if_state()
    mata: _ddid_if_init(`state',"`y'","`d'","`t'","`id'","`ff'", ///
        "`moments'","`pscore'","`design'","`method'","`varmethod'","`grid'","`curves'", ///
        `vfloor',`pclip',`meanbound',`variancebound',`bandwidth')
    if inlist("`method'","gaussian","flexible_link") {
        tempvar gd gt mu vv
        quietly generate double `gd'=`d'
        quietly generate double `gt'=`t'
        local gx `gd' `gt' `moments'
        foreach x of local moments {
            tempvar dx tx
            quietly generate double `dx'=`d'*`x'
            quietly generate double `tx'=`t'*`x'
            local gx `gx' `dx' `tx'
        }
        capture noisily _ddid_qmle `y' if !(`d'==1 & `t'==1), design(`gx') generate(`mu' `vv')
        local fitrc=_rc
        if `fitrc' {
            noisily display as error "ddid influence-function nuisance failure: method=`method'; Gaussian likelihood; pooled untreated cells; r(`fitrc')."
            exit `fitrc'
        }
        matrix `one_numerical'=r(numerical)
        matrix `numerical'=nullmat(`numerical') \ (0,-1,`one_numerical')
        local ++n_numerical
        if r(stationarity_override)==1 noisily display as text "ddid numerical verification: influence function; method=`method'; Gaussian likelihood; pooled untreated cells."
        mata: _ddid_if_gaussian(`state',"`gx'","`mu'","`vv'")
    }
    else {
        foreach f of local folds {
            local fitlabel "fold `f'"
            if `fullsample' | "`method'"=="kw" local fitlabel "full sample"
            local train 1
            if inlist("`method'","flexible","sieve_gaussian") & !`fullsample' local train `ff'!=`f'
            tempvar p00 p01 p10 p11 m00 m01 m10 s00 s01 s10
            if "`method'"=="sieve_gaussian" {
                foreach c in 00 01 10 11 {
                    quietly generate double `p`c''=.5
                }
            }
            else if "`design'"=="panel" {
                capture quietly logit `d' `pscore' if `train' & `t'==0, nolog iterate(200)
                local fitrc=_rc
                if `fitrc' {
                    noisily display as error "ddid influence-function nuisance failure: method=`method'; panel propensity; fold=`f'; r(`fitrc')."
                    exit `fitrc'
                }
                quietly predict double `p11', pr
                quietly generate double `p00'=1-`p11'
                quietly generate double `p01'=1-`p11'
                quietly generate double `p10'=`p11'
            }
            else {
                capture quietly mlogit `cell' `pscore' if `train', baseoutcome(0) nolog iterate(200)
                local fitrc=_rc
                if `fitrc' {
                    noisily display as error "ddid influence-function nuisance failure: method=`method'; RCS propensity; fold=`f'; r(`fitrc')."
                    exit `fitrc'
                }
                foreach c in 00 01 10 11 {
                    local cn=real(substr("`c'",1,1))*2+real(substr("`c'",2,1))
                    quietly predict double `p`c'', outcome(`cn') pr
                }
            }
            if inlist("`method'","flexible","sieve_gaussian") {
                foreach c in 00 01 10 {
                    local cd=real(substr("`c'",1,1))
                    local ct=real(substr("`c'",2,1))
                    capture quietly regress `y' `moments' if `train' & `d'==`cd' & `t'==`ct'
                    local fitrc=_rc
                    if `fitrc' {
                        noisily display as error "ddid influence-function nuisance failure: method=`method'; mean; cell=`c'; fold=`f'; r(`fitrc')."
                        exit `fitrc'
                    }
                    quietly predict double `m`c'', xb
                    if `residual' {
                        tempvar ersq
                        quietly generate double `ersq'=(`y'-`m`c'')^2 if `train' & `d'==`cd' & `t'==`ct'
                        local vd
                        if "`moments'"!="" local vd design(`moments')
                        capture noisily _ddid_varfit `ersq' if `train' & `d'==`cd' & `t'==`ct', generate(`s`c'') `vd'
                        local fitrc=_rc
                        if `fitrc' exit `fitrc'
                        matrix `one_numerical'=r(numerical)
                        matrix `numerical'=nullmat(`numerical') \ (`f',2*`cd'+`ct',`one_numerical')
                        local ++n_numerical
                        quietly drop `ersq'
                    }
                    else {
                        capture quietly regress `ysq' `moments' if `train' & `d'==`cd' & `t'==`ct'
                        local fitrc=_rc
                        if `fitrc' {
                            noisily display as error "ddid influence-function nuisance failure: method=`method'; second moment; cell=`c'; fold=`f'; r(`fitrc')."
                            exit `fitrc'
                        }
                        quietly predict double `s`c'', xb
                    }
                }
            }
            else {
                foreach c in 00 01 10 {
                    quietly generate double `m`c''=0
                    quietly generate double `s`c''=1
                }
            }
            mata: _ddid_if_fold(`state',`f',"`m00' `m01' `m10'", ///
                "`s00' `s01' `s10'","`p00' `p01' `p10' `p11'")
            quietly drop `p00' `p01' `p10' `p11' `m00' `m01' `m10' `s00' `s01' `s10'
        }
    }
    mata: _ddid_if_finish(`state',"`IF'","`UID'")
    mata: mata drop `state'
    restore
    if `n_numerical'>0 {
        matrix colnames `numerical'=fold cell likelihood N optimizer_flag iterations accepted verified score_norm score_tol min_curvature max_curvature newton_step
        return matrix numerical=`numerical'
    }
    return scalar N_numerical=`n_numerical'
    return matrix influence=`IF' 
    return matrix unitid=`UID'
    return matrix curves=`curves'
    return scalar bandwidth=`ddid_if_h'
    return scalar N=`ddid_if_N'
    return scalar N_target=`n_target'
    return scalar minvar=`ddid_if_minvar'
    return scalar floor_n=`floor_n'
    return scalar clip_n=`clip_n'
end
