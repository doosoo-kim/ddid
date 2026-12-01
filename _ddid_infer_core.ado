*! ddid 0.8.1 30nov2026 -- joint finite-grid inference
program define _ddid_infer_core, rclass
    version 17.0
    syntax, CURVES(name) GRID(name) [DRAWS(name) QUANTiles(numlist >0 <1) ///
        Level(cilevel) GAUSsian(integer 0) FLEXible(integer 0) DELta(real 0) ///
        RADius(real -1) JOINTCURVES(name) JOINTDRAWS(name) ///
        DOMAINS(name) JOINTDOMAINS(name) BAND(string) QTGRID(numlist >0 <1) ///
        REPORTINDEX(integer 1) NOBS(integer 0) FINITEETA(real -1) SELECTIONFAILED(integer 0) KNOWNSUPPORT CONTINUOUS FACTUALDISCRETE SCALE(name) INFLUENCE(name) QTTMETHOD(string) DENSITYBANDwidth(real 0)]
    _ddid_load
    if "`band'"=="" local band cdf
    if !inlist("`band'","cdf","studentized") exit 198
    if "`quantiles'" == "" local quantiles .05 .25 .5 .75 .95
    if `delta' < 0 | `delta' > 1 {
        di as err "delta() must lie between zero and one"
        exit 198
    }
    if `delta' > 0 & `gaussian' == 0 {
        di as err "delta() requires a Gaussian curve"
        exit 198
    }
    if ("`jointcurves'" == "") != ("`jointdraws'" == "") {
        di as err "jointcurves() and jointdraws() must be supplied together"
        exit 198
    }
    if "`jointdomains'"!="" & "`jointcurves'"=="" exit 198
    if "`jointcurves'"!="" & (("`domains'"=="") != ("`jointdomains'"=="")) {
        di as error "Joint inference with separate domains requires both domains() and jointdomains()"
        exit 198
    }
    capture mata: assert(_ddid_bands_version()==801)
    if _rc {
        foreach function in _ddid_bands_version _ddid_empquant _ddid_scale _ddid_maxt _ddid_contrasts _ddid_bands _ddid_domain_mask _ddid_effect_mask _ddid_masked_critical _ddid_grid_inverse _ddid_pair_agreement _ddid_pair_subset {
            capture mata: mata drop `function'()
        }
        quietly findfile _ddid_bands.mata
        quietly do "`r(fn)'"
    }
    tempname C L U SE Q QL QU QT QTL QTU V TR CP SS QLI QUI QE QTLI QTUI QTE DT DL DU DSE DSS QBL QBU QTBL QTBU
    mata: _ddid_bands("`curves'", "`grid'", "`draws'", ///
        strtoreal(tokens("`quantiles'")), `level'/100, `gaussian', ///
        `flexible', `delta', `radius', "`jointcurves'", "`jointdraws'", ///
        tokens("`C' `L' `U' `SE' `Q' `QL' `QU' `QT' `QTL' `QTU' `V' `TR' `CP' `SS' `QLI' `QUI' `QE' `QTLI' `QTUI' `QTE' `DT' `DL' `DU' `DSE' `DSS' `QBL' `QBU' `QTBL' `QTBU'"), "`domains'", "`jointdomains'", ("`knownsupport'"!=""), ("`continuous'"!=""),"`scale'",("`factualdiscrete'"!=""))
    tempname directse directgrid directstat directboundary directdensity directbandwidth directtable
    local qcritical=.
    local available=cond("`draws'"=="",0,1)
    if "`band'"=="studentized" {
        if "`qttmethod'"=="" | "`qttmethod'"=="auto" local qttmethod indirect
        if !inlist("`qttmethod'","direct","indirect") exit 198
        if `densitybandwidth'<0 | missing(`densitybandwidth') exit 198
        capture mata: assert(_ddid_direct_version()==801)
        if _rc {
            quietly findfile _ddid_direct.mata
            quietly do "`r(fn)'"
        }
        local jcs `jointcurves'
        local jds `jointdraws'
        local jms `jointdomains'
        if "`jcs'"=="" {
            local jcs `curves'
            local jds `draws'
            local jms `domains'
        }
        mata: _ddid_direct("`jcs'","`grid'","`jds'","`jms'",cols(st_matrix("`curves'")),`reportindex',strtoreal(tokens("`quantiles'")),strtoreal(tokens("`qtgrid'")),`level'/100,tokens("`Q' `QT' `QTL' `QTU' `directse' `directgrid' `directstat' `directboundary' `directdensity' `directbandwidth' `directtable'"),"`qttmethod'",`densitybandwidth',`nobs',"`influence'")
        local qcritical=`directstat'[1,1]
        local available=`directstat'[1,2]
        matrix `QL'=J(rowsof(`Q'),colsof(`Q'),.)
        matrix `QU'=J(rowsof(`Q'),colsof(`Q'),.)
        matrix `QTLI'=J(rowsof(`QT'),colsof(`QT'),!`available')
        matrix `QTUI'=`QTLI'
        matrix `QTE'=J(rowsof(`QT'),colsof(`QT'),0)
        matrix `QTBL'=J(rowsof(`QT'),colsof(`QT'),0)
        matrix `QTBU'=`QTBL'
        matrix `V'=J(rowsof(`QT'),1,`available')
    }
    if "`band'"=="cdf" {
        mata: st_local("available",strofreal(min(st_matrix("`V'"))))
    }
    return matrix cdf = `C'
    return matrix cdf_l = `L'
    return matrix cdf_u = `U'
    return matrix cdf_se = `SE'
    return matrix q = `Q'
    return matrix q_l = `QL'
    return matrix q_u = `QU'
    return matrix qtt = `QT'
    return matrix qtt_l = `QTL'
    return matrix qtt_u = `QTU'
    return matrix qvalid = `V'
    return matrix qtruncated = `TR'
    return matrix comparison = `CP'
    return matrix cdf_scale_status = `SS'
    return matrix q_linf = `QLI'
    return matrix q_uinf = `QUI'
    return matrix q_empty = `QE'
    return matrix qtt_linf = `QTLI'
    return matrix qtt_uinf = `QTUI'
    return matrix qtt_empty = `QTE'
    return matrix q_lboundary = `QBL'
    return matrix q_uboundary = `QBU'
    return matrix qtt_lboundary = `QTBL'
    return matrix qtt_uboundary = `QTBU'
    return matrix dte = `DT'
    return matrix dte_l = `DL'
    return matrix dte_u = `DU'
    return matrix dte_se = `DSE'
    return matrix dte_scale_status = `DSS'
    if "`band'"=="studentized" {
        return matrix qtt_se=`directse'
        return matrix qtt_calibration_grid=`directgrid'
        return matrix direct_boundary=`directboundary'
        return matrix qtt_density=`directdensity'
        return matrix qtt_density_bandwidth=`directbandwidth'
        return matrix qtt_full_grid=`directtable'
        return scalar qtt_status=`directstat'[1,3]
        return local qttmethod "`qttmethod'"
    }
    if "`band'"=="cdf" local qcritical=`ddid_critical'
    return scalar qtt_critical=`qcritical'
    return scalar qtt_available=`available'
    return local band "`band'"
    return scalar radius = `ddid_radius'
    return scalar critical = `ddid_critical'
    return scalar dte_critical = `ddid_dte_critical'
    return scalar reps = `ddid_reps'
    return scalar mc_probability_se = `ddid_mcse'
    return scalar comparison_p = `ddid_cmp_p'
    return scalar comparison_radius = `ddid_cmp_rad'
    return scalar comparison_stat = `ddid_cmp_stat'
    return scalar emptybands = `ddid_empty'
    return scalar level = `level'
    return local quantiles "`quantiles'"
end
