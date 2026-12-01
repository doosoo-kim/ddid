*! ddid 0.8.1 30nov2026 -- common cell and aggregation engine
program define _ddid_estimate, rclass
    version 17.0
    syntax [, INFLUENCE ENDPOINTS(numlist min=2 max=2)]
    _ddid_load
    if "`endpoints'"!="" {
        local ep1 : word 1 of `endpoints'
        local ep2 : word 2 of `endpoints'
        if `ep1'<=0 | `ep2'>=100 | `ep1'>=`ep2' exit 198
        capture mata: assert(_ddid_distribution_version()==801)
        if _rc {
            quietly findfile _ddid_distribution.mata
            quietly do "`r(fn)'"
        }
    }
    local support : char _dta[ddid_support]
    local finiteradius : char _dta[ddid_finiteradius]
    local frozen : char _dta[ddid_finite_cutpoints]
    local finitebad : char _dta[ddid_finite_selectionfailed]
    if "`finitebad'"=="" local finitebad=0
    tempname finitecp
    if "`frozen'"!="" matrix `finitecp'=(`frozen')
    local design : char _dta[ddid_design]
    local methods : char _dta[ddid_methods]
    local varmethod : char _dta[ddid_varmethod]
    if "`varmethod'"=="" {
        local varmethod rawmoment
        foreach mm of local methods {
            if inlist("`mm'","sieve_gaussian","flexible") local varmethod residual
        }
    }
    if !inlist("`varmethod'","rawmoment","residual") exit 198
    local gridlist : char _dta[ddid_grid]
    local celllist : char _dta[ddid_cells]
    local moments : char _dta[ddid_moments]
    local pscore : char _dta[ddid_pscore]
    local gvars : char _dta[ddid_gvars]
    local reduction : char _dta[ddid_reduction]
    if "`reduction'"=="" local reduction none
    local aggregate : char _dta[ddid_aggregate]
    local controls : char _dta[ddid_controls]
    local vfloor : char _dta[ddid_vfloor]
    local pclip : char _dta[ddid_pclip]
    local meanbound : char _dta[ddid_meanbound]
    local variancebound : char _dta[ddid_variancebound]
    local bandwidth : char _dta[ddid_bandwidth]
    if "`bandwidth'"=="" local bandwidth=0
    local staggered : char _dta[ddid_staggered]
    local nm : word count `methods'
    local a = `nm'+1
    tempname grid cells C meta diag selection sel piece allif oneif ids master target cnt waves original numerical tagged
    local n_numerical=0
    local numerical_phase=cond("`endpoints'"=="",1,3)
    // Parse the stored grid as data, rather than as a Stata expression.
    // Dense grids exceed Stata's numeric-literal limit even when matsize
    // is sufficient. Keep every node and its serialized numeric precision.
    mata: st_matrix("`grid'",strtoreal(tokens(subinstr(st_local("gridlist"),","," ")))')
    matrix `cells' = (`celllist')
    local h = rowsof(`grid')
    local k = rowsof(`cells')
    matrix `C' = J(`h',`a'*`k',.)
    // RCS mixture weights use target shares within the complete analysis wave.
    // Columns 8 and 9 retain the denominator and the unnormalized weight mass.
    matrix `meta' = J(`k',9,.)
    matrix `diag' = J(`k',2*`nm',0)
    matrix `selection' = J(`k'*`nm',14,.)
    quietly egen byte `target' = tag(_ddid_id)
    quietly count if `target'
    local n = r(N)
    if "`influence'"!="" {
        quietly sort _ddid_id _ddid_t
        mata: st_matrix("`master'",select(st_data(.,"_ddid_id"),st_data(.,"`target'"):==1))
        matrix `allif' = J(`n',`h'*`a'*`k',0)
        matrix `cnt' = J(`n',`k',0)
        matrix `waves' = J(`n',`k',0)
    }
    tempname distributions domains fd cd
    tempfile whole
    quietly save "`whole'"
    forvalues j=1/`k' {
        quietly use "`whole'", clear
        local g = `cells'[`j',1]
        local t = `cells'[`j',2]
        local b = `cells'[`j',3]
        quietly count if _ddid_t==`t'
        local nw = r(N)
        if "`influence'"!="" {
            tempname waveids
            mata: st_matrix("`waveids'",select(st_data(.,"_ddid_id"),st_data(.,"_ddid_t"):==`t'))
            mata: _ddid_embed_count("`waves'","`waveids'","`master'",`j')
        }
        quietly keep if inlist(_ddid_t,`b',`t') & _ddid_r`j'==1
        if `staggered' {
            if "`controls'"=="never" quietly keep if _ddid_g==`g' | _ddid_g==0
            else quietly keep if _ddid_g==`g' | _ddid_g==0 | _ddid_g>max(`g',`t')
            quietly replace _ddid_d = (_ddid_g==`g')
        }
        quietly replace _ddid_t = (_ddid_t==`t')
        if "`design'"=="panel" {
            capture isid _ddid_id _ddid_t
            if _rc {
                noisily di as error "Repeated panel-date records in comparison `j'"
                exit 459
            }
            tempvar size dmin dmax
            quietly bysort _ddid_id: gen byte `size' = _N
            quietly bysort _ddid_id: egen double `dmin' = min(_ddid_d)
            quietly bysort _ddid_id: egen double `dmax' = max(_ddid_d)
            quietly count if `size'!=2 | `dmin'!=`dmax'
            if r(N) {
                noisily di as error "Comparison `j' requires complete two-date panels and fixed group membership"
                exit 459
            }
        }
        quietly count if _ddid_d==1 & _ddid_t==1
        local nt = r(N)
        if !`nt' {
            noisily di as error "No retained target observations in comparison `j'"
            exit 2000
        }
        local mass = cond("`design'"=="rcs",`nt'/`nw',`nt')
        matrix `meta'[`j',1] = (`j',`g',`t',`b',`t'-`g',`nt',0,`nw',`mass')
        local m = 0
        foreach method of local methods {
            local ++m
            local basis `moments'
            local psbasis `pscore'
            local methodcode=cond("`method'"=="gaussian",1,cond("`method'"=="flexible",2,3))
            if "`method'"=="sieve_gaussian" local methodcode=4
            if "`method'"=="flexible_link" local methodcode=5
            if inlist("`method'","gaussian","flexible_link") {
                local basis `gvars'
                local ng : word count `gvars'
                matrix `sel'=(`ng'+1,`ng'+1,.,.,0,0,0,0,.,.,0,0)
            }
            else if "`method'"=="sieve_gaussian" | "`support'"!="" {
                local nk : word count `basis'
                matrix `sel'=(`nk'+1,`nk'+1,.,.,0,0,0,0,.,.,0,0)
            }
            else {
                local selectopts
                if "`basis'"!="" local selectopts moments(`basis')
                if "`psbasis'"!="" local selectopts `selectopts' pscore(`psbasis')
                capture noisily _ddid_select _ddid_y _ddid_d _ddid_t, method(`method') design(`design') ///
                    fold(_ddid_fold) reduction(`reduction') `selectopts'
                local fitrc=_rc
                if `fitrc' {
                    noisily display as error "ddid nuisance selection failed: comparison=`j'; cohort=`g'; baseline=`b'; time=`t'; method=`method'; r(`fitrc')."
                    exit `fitrc'
                }
                local basis `r(moments)'
                local psbasis `r(pscore)'
                matrix `sel'=r(selection)
            }
            matrix `selection'[(`j'-1)*`nm'+`m',1]=(`j',`methodcode',`sel')
            local opts method(`method') design(`design') grid(`grid') fold(_ddid_fold) id(_ddid_id) vfloor(`vfloor') pclip(`pclip') meanbound(`meanbound') variancebound(`variancebound')
            if "`basis'"!="" local opts `opts' moments(`basis')
            if "`psbasis'"!="" local opts `opts' pscore(`psbasis')
            local epopts
            if "`endpoints'"!="" local epopts endpoints(`endpoints')
            if "`support'"!="" & inlist("`method'","flexible","flexible_link") {
                local fopts
                if "`basis'"!="" local fopts cells(`basis')
                local fopts `fopts' vfloor(`vfloor') meanbound(`meanbound') variancebound(`variancebound')
                if "`frozen'"!="" & "`method'"=="flexible" local fopts `fopts' cutpoints(`finitecp')
                capture noisily _ddid_finite_fit _ddid_y _ddid_d _ddid_t, id(_ddid_id) method(`method') grid(`grid') separation(`finiteradius') `fopts'
                local fitrc=_rc
                if `fitrc' {
                    noisily display as error "ddid finite-support fit failed: comparison=`j'; method=`method'; r(`fitrc')."
                    exit `fitrc'
                }
                local nr=r(N_numerical)
                if `nr'>0 & `nr'<. {
                    matrix `tagged'=J(`nr',1,`j'),J(`nr',1,`methodcode'),J(`nr',1,`numerical_phase'),r(numerical)
                    matrix `numerical'=nullmat(`numerical') \ `tagged'
                    local n_numerical=`n_numerical'+`nr'
                }
                if "`method'"=="flexible" {
                    matrix `finitecp'=r(cutpoints)
                    local finitebad=max(`finitebad',r(selectionfailed))
                }
            }
            else {
                capture noisily _ddid_fit _ddid_y _ddid_d _ddid_t, `opts' varmethod(`varmethod') `epopts'
                local fitrc=_rc
                if `fitrc' {
                    noisily display as error "ddid comparison failed: comparison=`j'; cohort=`g'; baseline=`b'; time=`t'; method=`method'; r(`fitrc')."
                    exit `fitrc'
                }
                local nr=r(N_numerical)
                if `nr'>0 {
                    matrix `tagged'=J(`nr',1,`j'),J(`nr',1,`methodcode'),J(`nr',1,`numerical_phase'),r(numerical)
                    matrix `numerical'=nullmat(`numerical') \ `tagged'
                    local n_numerical=`n_numerical'+`nr'
                }
            }
            if "`endpoints'"!="" {
                local fd "`r(factual_distribution)'"
                local cd "`r(cf_distribution)'"
                if `m'==1 mata: _ddid_distribution_add("`distributions'","`fd'",`j',1,`j'==1)
                else mata: rmexternal("`fd'")
                mata: _ddid_distribution_add("`distributions'","`cd'",`j',`m'+1,0)
            }
            matrix `piece' = r(curves)
            matrix `diag'[`j',2*`m'-1] = (r(floor_n),r(clip_n))
            matrix `C'[1,(`j'-1)*`a'+1] = `piece'[1...,2]
            matrix `C'[1,(`j'-1)*`a'+`m'+1] = `piece'[1...,3]
            if "`influence'"!="" {
                local ifextra
                if "`support'"!="" {
                    local ifextra support(`support') separation(`finiteradius')
                    if "`basis'"!="" local ifextra `ifextra' cells(`basis')
                    if "`method'"=="flexible" local ifextra `ifextra' cutpoints(`finitecp')
                }
                capture noisily _ddid_if _ddid_y _ddid_d _ddid_t, `opts' ///
                    varmethod(`varmethod') bandwidth(`bandwidth') `ifextra'
                local fitrc=_rc
                if `fitrc' {
                    noisily display as error "ddid influence-function comparison failed: comparison=`j'; method=`method'; r(`fitrc')."
                    exit `fitrc'
                }
                local nr=r(N_numerical)
                if `nr'>0 {
                    matrix `tagged'=J(`nr',1,`j'),J(`nr',1,`methodcode'),J(`nr',1,2),r(numerical)
                    matrix `numerical'=nullmat(`numerical') \ `tagged'
                    local n_numerical=`n_numerical'+`nr'
                }
                matrix `oneif' = r(influence)
                matrix `ids' = r(unitid)
                local nc = rowsof(`oneif')
                mata: _ddid_embed_if("`allif'","`oneif'","`ids'","`master'",`j',`m',`a',`h',`n'/`nc')
            }
        }
        if "`influence'"!="" {
            tempname targetids
            mata: st_matrix("`targetids'",select(st_data(.,"_ddid_id"),(st_data(.,"_ddid_d"):==1):&(st_data(.,"_ddid_t"):==1)))
            mata: _ddid_embed_count("`cnt'","`targetids'","`master'",`j')
        }
    }
    // Aggregation combines CDFs before inversion. Retained target shares are
    // recomputed in every resample, preserving their estimation uncertainty.
    if `staggered' & "`aggregate'"!="none" {
        tempname groups
        mata: _ddid_agg_groups("`meta'","`groups'","`aggregate'")
        local ng = rowsof(`groups')
        forvalues s=1/`ng' {
            local val = `groups'[`s',1]
            local key = cond("`aggregate'"=="event",5,cond("`aggregate'"=="cohort",2,3))
            local sel
            local total = 0
            local targettotal = 0
            forvalues j=1/`k' {
                if "`aggregate'"=="overall" | `meta'[`j',`key']==`val' {
                    local sel `sel' `j'
                    local total = `total'+`meta'[`j',9]
                    local targettotal = `targettotal'+`meta'[`j',6]
                }
            }
            tempname agg aif
            matrix `agg' = J(`h',`a',0)
            foreach j of local sel {
                matrix `agg' = `agg'+(`meta'[`j',9]/`total')*`C'[1...,(`j'-1)*`a'+1..`j'*`a']
            }
            if "`influence'"!="" {
                mata: _ddid_aggregate_if("`allif'","`C'","`agg'","`cnt'","`waves'","`meta'","`aif'","`sel'","`design'",`a',`h',`n')
                matrix `allif' = `allif',`aif'
            }
            matrix `C' = `C',`agg'
            local report = rowsof(`meta')+1
            if "`endpoints'"!="" mata: _ddid_distribution_aggregate("`distributions'","`meta'","`sel'",`report',`a')
            matrix `meta' = `meta' \ (`report',.,.,.,.,`targettotal',1,.,`total')
            if "`aggregate'"!="overall" matrix `meta'[`report',`key'] = `val'
        }
    }
    quietly use "`whole'", clear
    matrix colnames `meta' = report cohort time baseline event N_target aggregate N_wave weight_mass
    if "`endpoints'"!="" {
        mata: _ddid_distribution_domains("`distributions'","`domains'",rows(st_matrix("`meta'")),`a',(`ep1',`ep2')/100)
        mata: st_local("epbad",strofreal(hasmissing(st_matrix("`domains'")) | any(st_matrix("`domains'")[,1]:>=st_matrix("`domains'")[,2])))
        if `epbad' {
            noisily di as error "A fitted factual/counterfactual percentile is unavailable or endpoints coincide; use different ypercentiles() or explicit yrange()"
            exit 459
        }
        matrix colnames `domains'=lower upper
        return matrix domains = `domains'
    }
    if "`support'"!="" {
        capture return matrix finite_cutpoints=`finitecp'
        return scalar finite_selectionfailed=`finitebad'
    }
    if `n_numerical'>0 {
        matrix colnames `numerical'=comparison method phase fold cell likelihood N optimizer_flag iterations accepted verified score_norm score_tol min_curvature max_curvature newton_step
        return matrix numerical=`numerical'
    }
    return scalar N_numerical=`n_numerical'
    return matrix curves = `C' 
    return matrix reports = `meta'
    return matrix diagnostics = `diag'
    matrix colnames `selection'=comparison method K_requested K_used J_requested J_used moment_rank_drop ps_rank_drop ps_sep_drop attempts cert_obj cert_min lp_calls lp_failures
    return matrix sieve_selection = `selection' 
    return matrix grid = `grid'
    return scalar N = `n'
    return scalar N_cells = `k'
    return scalar A = `a'
    if "`influence'"!="" {
        return matrix influence = `allif'
        return matrix unitid = `master'
    }
end

