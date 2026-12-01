*! ddid 0.8.1 30nov2026 -- reported curves, bands and quantiles
program define _ddid_results, eclass
    version 17.0
    syntax, CURVES(name) REPORTS(name) DIAGNOSTICS(name) GRID(name) N(integer) A(integer) REPS(integer) WORKERS(integer) [DRAWS(name) SELECTION(name) NUMERICAL(name) SCALE(name) IFCACHE(string)]
    local band : char _dta[ddid_band]
    foreach opt in qttmethod densitybandwidth pair paircols pairband tolerance cdftolerance {
        local `opt' : char _dta[ddid_`opt']
    }
    if "`qttmethod'"=="" local qttmethod auto
    if "`densitybandwidth'"=="" local densitybandwidth 0
    if "`tolerance'"=="" local tolerance -1
    if "`cdftolerance'"=="" local cdftolerance -1
    local outcome : char _dta[ddid_outcome]
    local support : char _dta[ddid_support]
    local qtgrid : char _dta[ddid_qtgrid]
    local qrange : char _dta[ddid_qrange]
    local finiteeta : char _dta[ddid_finiteeta]
    local finitebad : char _dta[ddid_finite_selectionfailed]
    if "`band'"=="" local band cdf
    if "`finitebad'"=="" local finitebad=0
    local methods : char _dta[ddid_methods]
    local varmethod : char _dta[ddid_varmethod]
    if "`varmethod'"=="" {
        local varmethod rawmoment
        foreach mm of local methods {
            if inlist("`mm'","sieve_gaussian","flexible") local varmethod residual
        }
    }
    local quantiles : char _dta[ddid_quantiles]
    local level : char _dta[ddid_level]
    local delta : char _dta[ddid_delta]
    local design : char _dta[ddid_design]
    local vce : char _dta[ddid_vce]
    local qttcalibration `qttmethod'
    if "`vce'"=="bootstrap" & "`qttmethod'"=="auto" local qttcalibration indirect
    local aggregate : char _dta[ddid_aggregate]
    local sampling : char _dta[ddid_sampling]
    local seed : char _dta[ddid_seed]
    local directmethod=("`qttcalibration'"=="direct" | ("`qttcalibration'"=="auto" & strpos(" `methods' "," flexible ")))
    local needif=("`draws'"!="" & (("`band'"=="studentized" & `directmethod') | ("`pair'"!="" & "`pairband'"=="studentized" & "`qttcalibration'"!="indirect")))
    tempname fullif reportif
    if `needif' {
        if `"`ifcache'"'=="" {
            di as error "Direct QTT bands require the fitted panel influences."
            exit 498
        }
        quietly _ddid_jobmath
        mata: ddid_jobs_get_influence(st_local("ifcache"),"`fullif'")
        if rowsof(`fullif')!=`n' | colsof(`fullif')!=rowsof(`grid')*colsof(`curves') exit 503
    }
    local nq : word count `quantiles'
    local h=rowsof(`grid')
    local r=rowsof(`reports')
    local gi=0
    local fi=0
    local m=1
    foreach method of local methods {
        local ++m
        if "`method'"=="gaussian" local gi=`m'
        if "`method'"=="flexible" local fi=`m'
    }
    if `delta'>0 & !`gi' {
        di as error "delta() requires method(gaussian), method(both), or method(all)"
        exit 198
    }
    tempname C CRAW L U SE SS Q QL QU QLI QUI QE QT QTL QTU QTLI QTUI QTE V TR D DL DU DSE DSS CMP taus one cc bb qone repcol domains dm domaininfo QBL QBU QTBL QTBU QGRID
    local domainlist : char _dta[ddid_domains]
    if "`domainlist'"=="" {
        di as error "Prepared data have no frozen per-CDF domains; prepare a new v0.8.1 job"
        exit 459
    }
    matrix `domains'=(`domainlist')
    if rowsof(`domains')!=colsof(`curves') | colsof(`domains')!=2 exit 503
    matrix `domaininfo'=J(`r'*`a',10,.)
    matrix `taus'=J(`nq',1,.)
    forvalues j=1/`nq' {
        local q: word `j' of `quantiles'
        matrix `taus'[`j',1]=`q'
    }
    foreach out in C CRAW L U SE SS {
        matrix ``out''=J(`h'*`r',`a'+2,.)
    }
    foreach out in Q QL QU TR QLI QUI QE QBL QBU {
        matrix ``out''=J(`nq'*`r',`a'+2,.)
    }
    foreach out in QT QTL QTU QTLI QTUI QTE QTBL QTBU {
        matrix ``out''=J(`nq'*`r',`a'+1,.)
    }
    foreach out in D DL DU DSE DSS {
        matrix ``out''=J(`h'*`r',`a'+1,.)
    }
    matrix `V'=J(`nq'*`r',3,.)
    matrix `CMP'=J(`r',4,.)
    local radius=.
    local critical=.
    local dtecritical=.
    local empty=0
    tempname QSE QC FS FG FC FQ FSEL DBOUND MESH rawpair bpair finp fgrp fstep fqp fsel
    matrix `QSE'=J(`nq'*`r',`a'+1,.)
    matrix `QC'=J(`r'*(`a'-1),4,.)
    tempname JS JI CPL CPU scales spair pairlo pairup jone
    matrix `JS'=J(`r'*(`a'-1),9,.)
    matrix `CPL'=J(`r'*(`a'-1)*`h',5,.)
    matrix `CPU'=`CPL' 
    matrix `MESH'=J(`r'*(`a'-1),4,0)
    tempname PAIRQ PAIRGRID PAIRC PAIRSTAT PAIRDENS QDENS QBW QSTAT QFULL
    matrix `PAIRSTAT'=J(`r',7,.)
    local finitehas=0
    local finitefaildraws=0
    forvalues s=1/`r' {
        local lo=(`s'-1)*`a'+1
        local hi=`s'*`a'
        matrix `cc'=`curves'[1...,`lo'..`hi']
        matrix `dm'=`domains'[`lo'..`hi',1...]
        local density_nobs=`reports'[`s',6]
        if missing(`density_nobs') | `density_nobs'<=1 local density_nobs=`n'
        local dopts
        if "`draws'"!="" {
            matrix `bb'=`draws'[1...,(`lo'-1)*`h'+1..`hi'*`h']
            local dopts draws(`bb') jointcurves(`curves') jointdraws(`draws') jointdomains(`domains')
        }
        local idopts `dopts'
        local reportifopt
        if `needif' {
            local reportifopt influence(`fullif')
            if `r'>1 {
                matrix `reportif'=`fullif'[1...,(`lo'-1)*`h'+1..`hi'*`h']
                local reportifopt influence(`reportif')
            }
            local idopts `idopts' `reportifopt'
        }
        if "`scale'"!="" {
            matrix `scales'=`scale'[1...,`lo'..`hi']
            local idopts `idopts' scale(`scales')
        }
        if "`support'"!="" local idopts `idopts' knownsupport
        if "`support'"=="" local idopts `idopts' continuous
        if "`support'"=="" & "`outcome'"=="discrete" local idopts `idopts' factualdiscrete
        quietly _ddid_infer, curves(`cc') grid(`grid') domains(`dm') quantiles(`quantiles') level(`level') gaussian(`gi') flexible(`fi') delta(`delta') band(`band') qtgrid(`qtgrid') reportindex(`s') qttmethod(`qttcalibration') densitybandwidth(`densitybandwidth') nobs(`density_nobs') `idopts'
        matrix `one'=r(qtt_critical_method)
        matrix `QC'[(`s'-1)*(`a'-1)+1,1]=J(`a'-1,1,`s'),`one'
        matrix `pairlo'=r(cdf_pair_l)
        matrix `pairup'=r(cdf_pair_u)
        forvalues mm=1/`=`a'-1' {
            local row=(`s'-1)*(`a'-1)*`h'+(`mm'-1)*`h'+1
            matrix `CPL'[`row',1]=J(`h',1,`s'),J(`h',1,`mm'),`grid',`pairlo'[1...,2*`mm'-1..2*`mm']
            matrix `CPU'[`row',1]=J(`h',1,`s'),J(`h',1,`mm'),`grid',`pairup'[1...,2*`mm'-1..2*`mm']
        }
        if "`band'"=="studentized" {
            matrix `one'=r(qtt_se)
            matrix `QSE'[(`s'-1)*`nq'+1,1]=J(`nq',1,`s'),`taus',`one'
            matrix `QGRID'=r(qtt_calibration_grid)
            matrix `one'=r(qtt_density)
            matrix `QDENS'=nullmat(`QDENS') \ (J(rowsof(`one'),1,`s'),`one')
            matrix `one'=r(qtt_density_bandwidth)
            matrix `QBW'=nullmat(`QBW') \ (J(rowsof(`one'),1,`s'),`one')
            matrix `one'=r(qtt_method_status)
            matrix `QSTAT'=nullmat(`QSTAT') \ (J(rowsof(`one'),1,`s'),`one')
            matrix `one'=r(qtt_full_grid)
            matrix `QFULL'=nullmat(`QFULL') \ (J(rowsof(`one'),1,`s'),`one')
            matrix `one'=r(direct_boundary)
            if `s'==1 matrix `DBOUND'=`one'
            else matrix `DBOUND'=`DBOUND' \ `one'
        }
        local radius=r(radius)
        local critical=r(critical)
        local dtecritical=r(dte_critical)
        local empty=`empty'+r(emptybands)
        matrix `CMP'[`s',1]=(`s',r(comparison_stat),r(comparison_p),r(comparison_radius))
        local i=(`s'-1)*`h'+1
        local j=(`s'-1)*`nq'+1
        matrix `repcol'=J(`h',1,`s')
        matrix `CRAW'[`i',1]=`repcol',`grid',`cc'
        foreach outputpair in "C cdf" "L cdf_l" "U cdf_u" "SE cdf_se" "SS cdf_scale_status" {
            gettoken dest src : outputpair
            matrix `one'=r(`src')
            matrix ``dest''[`i',1]=`repcol',`grid',`one'
        }
        foreach outputpair in "D dte" "DL dte_l" "DU dte_u" "DSE dte_se" "DSS dte_scale_status" {
            gettoken dest src : outputpair
            matrix `one'=r(`src')
            matrix ``dest''[`i',1]=`repcol',`grid',`one'
        }
        matrix `repcol'=J(`nq',1,`s')
        foreach outputpair in "Q q" "QL q_l" "QU q_u" "QT qtt" "QTL qtt_l" "QTU qtt_u" "V qvalid" "TR qtruncated" "QLI q_linf" "QUI q_uinf" "QE q_empty" "QTLI qtt_linf" "QTUI qtt_uinf" "QTE qtt_empty" "QBL q_lboundary" "QBU q_uboundary" "QTBL qtt_lboundary" "QTBU qtt_uboundary" {
            gettoken dest src : outputpair
            matrix `one'=r(`src')
            matrix ``dest''[`j',1]=`repcol',`taus',`one'
        }
        // Numeric cutoffs and actually retained nodes are distinct when the
        // user supplies a grid. DTE inference uses the pairwise intersection.
        forvalues m=1/`a' {
            mata: ddid_dg=st_matrix("`grid'"); ddid_dd=st_matrix("`dm'"); ddid_di=selectindex((ddid_dg:>=ddid_dd[`m',1]):&(ddid_dg:<=ddid_dd[`m',2])); ddid_df=selectindex((ddid_dg:>=max((ddid_dd[1,1],ddid_dd[`m',1]))):&(ddid_dg:<=min((ddid_dd[1,2],ddid_dd[`m',2])))); st_matrix("`one'",(`s',`m'-1,ddid_dd[`m',],ddid_dg[ddid_di[1]],ddid_dg[ddid_di[rows(ddid_di)]],rows(ddid_di),rows(ddid_df),ddid_dg[ddid_di[1]]>ddid_dd[`m',1],ddid_dg[ddid_di[rows(ddid_di)]]<ddid_dd[`m',2]))
            matrix `domaininfo'[(`s'-1)*`a'+`m',1]=`one'
        }
        forvalues m=2/`a' {
            matrix `MESH'[(`s'-1)*(`a'-1)+`m'-1,1]=(`s',`m'-1,0,0)
            if "`band'"=="cdf" & "`support'"=="" {
                mata: ddid_dg=st_matrix("`grid'"); ddid_dd=st_matrix("`dm'"); ddid_i1=selectindex((ddid_dg:>=ddid_dd[1,1]):&(ddid_dg:<=ddid_dd[1,2])); ddid_i0=selectindex((ddid_dg:>=ddid_dd[`m',1]):&(ddid_dg:<=ddid_dd[`m',2])); st_matrix("`one'",(max(ddid_dg[ddid_i1[2..rows(ddid_i1)]]-ddid_dg[ddid_i1[1..rows(ddid_i1)-1]]),max(ddid_dg[ddid_i0[2..rows(ddid_i0)]]-ddid_dg[ddid_i0[1..rows(ddid_i0)-1]])))
                matrix `MESH'[(`s'-1)*(`a'-1)+`m'-1,3]=`one'
            }
        }
        if "`pair'"!="" {
            local pairopts `reportifopt'
            if "`draws'"!="" local pairopts `pairopts' draws(`bb')
            if "`support'"!="" local pairopts `pairopts' knownsupport
            if "`support'"=="" local pairopts `pairopts' continuous
            local paircalibration `qttcalibration'
            if "`paircalibration'"=="auto" local paircalibration direct
            quietly _ddid_pair, curves(`cc') grid(`grid') domains(`dm') pair(`paircols') ///
                quantiles(`quantiles') qtgrid(`qtgrid') level(`level') band(`pairband') ///
                qttmethod(`paircalibration') densitybandwidth(`densitybandwidth') nobs(`density_nobs') ///
                tolerance(`tolerance') cdftolerance(`cdftolerance') `pairopts'
            matrix `PAIRSTAT'[`s',1]=(`s',r(qtt_critical),r(qtt_available),r(qtt_status),r(cdf_critical),r(qtt_agreement),r(cdf_agreement))
            matrix `one'=r(pair_qtt)
            matrix `PAIRQ'=nullmat(`PAIRQ') \ (J(rowsof(`one'),1,`s'),`one')
            matrix `one'=r(pair_qtt_grid)
            matrix `PAIRGRID'=nullmat(`PAIRGRID') \ (J(rowsof(`one'),1,`s'),`one')
            matrix `one'=r(pair_cdf)
            matrix `PAIRC'=nullmat(`PAIRC') \ (J(rowsof(`one'),1,`s'),`one')
            if "`pairband'"=="studentized" {
                matrix `one'=r(qtt_density)
                matrix `PAIRDENS'=nullmat(`PAIRDENS') \ (J(rowsof(`one'),1,`s'),`one')
            }
        }
    }
    foreach out in C CRAW L U SE SS {
        matrix colnames ``out''=report y factual `methods'
    }
    foreach out in Q QL QU TR QLI QUI QE QBL QBU {
        matrix colnames ``out''=report tau factual `methods'
    }
    foreach out in QT QTL QTU QTLI QTUI QTE QTBL QTBU {
        matrix colnames ``out''=report tau `methods'
    }
    foreach out in D DL DU DSE DSS {
        matrix colnames ``out''=report y `methods'
    }
    matrix colnames `V'=report tau nonempty_bands
    matrix colnames `domaininfo'=report method lower upper grid_lower grid_upper N_grid N_common lower_gap upper_gap
    matrix colnames `CMP'=report sup_gap p_value radius
    // Post genuine estimated coordinates so Stata's estimates store/hold
    // machinery preserves the entire ddid result, including worker calls.
    // Bands and marginal CDF standard errors remain separate; no dense
    // covariance matrix is allocated for a potentially large CDF process.
    tempname b
    mata: st_matrix("`b'",vec(_ddid_shape_matrix(st_matrix("`curves'")))')
    mata: _ddid_result_stripe("`b'",`h',`a',`r',"`methods'")
    ereturn post `b'
    matrix colnames `QC'=report method critical available
    matrix colnames `CPL'=report method y factual counterfactual
    matrix colnames `CPU'=report method y factual counterfactual
    ereturn matrix cdf_pair_l=`CPL'
    ereturn matrix cdf_pair_u=`CPU'
    if "`pair'"!="" {
        matrix colnames `PAIRQ'=report tau point se lower upper lower_open upper_open available
        matrix colnames `PAIRGRID'=report tau point se lower upper lower_open upper_open available
        matrix colnames `PAIRC'=report y point lower upper
        matrix colnames `PAIRSTAT'=report qtt_critical qtt_available qtt_status cdf_critical qtt_agreement cdf_agreement
        ereturn matrix pair_qtt=`PAIRQ'
        ereturn matrix pair_qtt_grid=`PAIRGRID'
        ereturn matrix pair_cdf=`PAIRC'
        ereturn matrix pair_status=`PAIRSTAT'
        capture confirm matrix `PAIRDENS'
        if !_rc {
            matrix colnames `PAIRDENS'=report tau density_second density_first
            ereturn matrix pair_density=`PAIRDENS'
        }
    }
    ereturn matrix qtt_critical=`QC' 
    if "`band'"=="studentized" {
        matrix colnames `QSE'=report tau `methods'
        ereturn matrix qtt_se=`QSE'
        ereturn matrix qtt_calibration_grid=`QGRID'
        matrix colnames `QDENS'=report method tau density_factual density_cf
        matrix colnames `QBW'=report method component bandwidth
        matrix colnames `QSTAT'=report method algorithm status
        matrix colnames `QFULL'=report method tau effect point se lower upper critical status available
        ereturn matrix qtt_density=`QDENS'
        ereturn matrix qtt_density_bandwidth=`QBW'
        ereturn matrix qtt_method_status=`QSTAT'
        ereturn matrix qtt_full_grid=`QFULL' 
        matrix colnames `DBOUND'=report method point_lower point_upper bootstrap_lower bootstrap_upper bootstrap_any draws tau_nodes
        ereturn matrix direct_boundary=`DBOUND'
    }
    ereturn matrix cdf=`C' 
    ereturn matrix cdf_raw=`CRAW'
    ereturn matrix cdf_l=`L'
    ereturn matrix cdf_u=`U'
    ereturn matrix cdf_se=`SE'
    ereturn matrix cdf_scale_status=`SS'
    ereturn matrix q=`Q'
    ereturn matrix q_l=`QL'
    ereturn matrix q_u=`QU'
    ereturn matrix qtt=`QT'
    ereturn matrix qtt_l=`QTL'
    ereturn matrix qtt_u=`QTU'
    ereturn matrix qvalid=`V'
    ereturn matrix qtruncated=`TR'
    ereturn matrix q_linf=`QLI'
    ereturn matrix q_uinf=`QUI'
    ereturn matrix q_empty=`QE'
    ereturn matrix qtt_linf=`QTLI'
    ereturn matrix qtt_uinf=`QTUI'
    ereturn matrix qtt_empty=`QTE'
    ereturn matrix q_lboundary=`QBL'
    ereturn matrix q_uboundary=`QBU'
    ereturn matrix qtt_lboundary=`QTBL'
    ereturn matrix qtt_uboundary=`QTBU'
    ereturn matrix domains=`domaininfo'
    matrix colnames `MESH'=report method lower_padding upper_padding
    ereturn matrix qtt_mesh_padding=`MESH'
    ereturn matrix dte=`D'
    ereturn matrix dte_l=`DL'
    ereturn matrix dte_u=`DU'
    ereturn matrix dte_se=`DSE'
    ereturn matrix dte_scale_status=`DSS'
    // The old raw-process specification test did not target shaped working
    // predictions. Keep a missing compatibility slot; pair() supplies the
    // supported paired comparison and prespecified tolerance assessment.
    matrix `CMP'=J(`r',4,.)
    matrix colnames `CMP'=report sup_gap p_value radius
    forvalues rr=1/`r' {
        matrix `CMP'[`rr',1]=`rr'
    }
    ereturn matrix comparison=`CMP'
    ereturn local comparison_status "deprecated_use_pair"
    ereturn matrix reports=`reports'
    ereturn matrix diagnostics=`diagnostics'
    ereturn scalar N_numerical=0
    ereturn scalar N_numerical_verified=0
    if "`numerical'"!="" {
        if colsof(`numerical')!=16 error 503
        local n_numerical=rowsof(`numerical')
        mata: st_local("n_verified",strofreal(sum(st_matrix("`numerical'")[,11])))
        ereturn scalar N_numerical=`n_numerical'
        ereturn scalar N_numerical_verified=`n_verified'
        ereturn matrix numerical_diagnostics=`numerical'
    }
    if "`selection'"!="" ereturn matrix sieve_selection=`selection'
    foreach nm in folds crossfit {
        local val : char _dta[ddid_`nm']
        ereturn scalar `nm'=real("`val'")
    }
    local nuisance_sample : char _dta[ddid_nuisance_sample]
    ereturn local nuisance_sample "`nuisance_sample'"
    foreach nm in sieve_vars sieve_continuous sieve_categorical sieve_basis sieve_structure sieve_transform sieve_bounds sieve_space sieve_dimension_rule reduction {
        local val : char _dta[ddid_`nm']
        ereturn local `nm' "`val'"
    }
    foreach nm in sieve_mdimension sieve_pdimension sieve_N_input sieve_N_outside sieve_N_terms sieve_min_dimension sieve_max_dimension sieve_mdegree sieve_pdegree sieve_mlevel sieve_plevel sieve_splineorder {
        local val : char _dta[ddid_`nm']
        ereturn scalar `nm'=real("`val'")
    }
    local map : char _dta[ddid_sieve_mapping]
    if "`map'"!="" {
        tempname smap
        matrix `smap'=`map'
        local snames : char _dta[ddid_sieve_vars]
        matrix colnames `smap'=`snames'
        ereturn matrix sieve_mapping=`smap'
    }
    foreach role in m p {
        local rolemap : char _dta[ddid_sieve_`role'mapping]
        if "`rolemap'"!="" {
            tempname rmap
            matrix `rmap'=`rolemap'
            local snames : char _dta[ddid_sieve_vars]
            matrix colnames `rmap'=`snames'
            local dimension : char _dta[ddid_sieve_`role'dimension]
            if real("`dimension'")>1 matrix `rmap'=`rmap'[1..`=real("`dimension'")-1',1...]
            ereturn matrix sieve_`role'mapping=`rmap'
        }
    }
    local sdtext : char _dta[ddid_sieve_design]
    if "`sdtext'"!="" {
        tempname sdesign
        matrix `sdesign'=`sdtext'
        matrix rownames `sdesign'=moments propensity
        matrix colnames `sdesign'=N_input_rows K rank max_empirical_norm
        ereturn matrix sieve_design=`sdesign'
    }
    local cmap : char _dta[ddid_sieve_category_levels]
    if "`cmap'"!="" {
        tempname levels
        matrix `levels'=`cmap'
        matrix colnames `levels'=cat_index level_index value reference
        ereturn matrix sieve_category_levels=`levels'
    }
    ereturn matrix grid=`grid' 
    ereturn matrix curves=`curves'
    if "`draws'"!="" ereturn matrix draws=`draws'
    ereturn scalar N=`n'
    ereturn scalar reps=cond("`draws'"=="",0,`reps')
    ereturn scalar workers=`workers'
    ereturn scalar level=`level'
    ereturn scalar radius=`radius'
    ereturn scalar critical=`critical'
    ereturn scalar dte_critical=`dtecritical'
    ereturn scalar delta=`delta'
    ereturn scalar N_reports=`r'
    ereturn scalar N_methods=`a'-1
    ereturn scalar emptybands=`empty'
    foreach nm in lower upper grid_lower grid_upper N_reference N_grid_requested N_grid_outside N_grid_retained {
        local val : char _dta[ddid_y_`nm']
        ereturn scalar y_`nm'=real("`val'")
    }
    foreach nm in rule percentiles reference {
        local val : char _dta[ddid_y_`nm']
        ereturn local y_`nm' "`val'"
    }
    ereturn scalar seed=`seed'
    ereturn local methods "`methods'"
    ereturn local varmethod "`varmethod'"
    ereturn local design "`design'"
    ereturn local sampling "`sampling'"
    ereturn local vce "`vce'"
    ereturn local aggregate "`aggregate'"
    ereturn local quantiles "`quantiles'"
    ereturn local qrange "`qrange'"
    ereturn local qtgrid "`qtgrid'"
    local qlo : word 1 of `qrange'
    local qhi : word 2 of `qrange'
    ereturn scalar q_lower=`qlo'
    ereturn scalar q_upper=`qhi'
    ereturn local bandmethod "`band'"
    ereturn local outcome "`outcome'"
    ereturn local support "`support'"
    ereturn local shape "clip_rearrange"
    ereturn local inference_family "each_estimator_and_report_separately"
    ereturn local finite_family "each_estimator_separately"
    ereturn local qttmethod "`qttmethod'"
    ereturn local qtt_calibration "`qttcalibration'"
    ereturn scalar densitybandwidth=`densitybandwidth'
    ereturn local pair "`pair'"
    ereturn local pairband "`pairband'"
    ereturn scalar tolerance=`tolerance'
    ereturn scalar cdftolerance=`cdftolerance'
    ereturn local shaping_domain "full_computational_grid"
    ereturn local quantile_target "ordinary_quantile_open_if_unbracketed"
    ereturn local version "0.8.1-20261130"
    ereturn local cmd "ddid"
end

