*! ddid 0.8.1 30nov2026 -- separate simultaneous families by estimator/report
program define _ddid_infer, rclass
    version 17.0
    syntax, CURVES(name) GRID(name) [DRAWS(name) QUANTiles(numlist >0 <1) ///
        Level(cilevel) GAUSsian(integer 0) FLEXible(integer 0) DELta(real 0) ///
        RADius(real -1) JOINTCURVES(name) JOINTDRAWS(name) ///
        DOMAINS(name) JOINTDOMAINS(name) BAND(string) QTGRID(numlist >0 <1) ///
        REPORTINDEX(integer 1) NOBS(integer 0) FINITEETA(real -1) SELECTIONFAILED(integer 0) ///
        KNOWNSUPPORT CONTINUOUS FACTUALDISCRETE SCALE(name) INFLUENCE(name) QTTMETHOD(string) DENSITYBANDwidth(real 0)]
    if "`band'"=="" local band cdf
    if "`quantiles'"=="" local quantiles .05 .25 .5 .75 .95
    local baseopts
    if "`draws'"!="" local baseopts draws(`draws')
    if "`scale'"!="" local baseopts `baseopts' scale(`scale')
    quietly _ddid_infer_core, curves(`curves') grid(`grid') domains(`domains') ///
        quantiles(`quantiles') level(`level') gaussian(`gaussian') flexible(`flexible') ///
        delta(`delta') radius(`radius') band(cdf) `baseopts' `knownsupport' `continuous' `factualdiscrete'
    tempname M_cdf
    matrix `M_cdf'=r(cdf)
    tempname M_cdf_l
    matrix `M_cdf_l'=r(cdf_l)
    tempname M_cdf_u
    matrix `M_cdf_u'=r(cdf_u)
    tempname M_cdf_se
    matrix `M_cdf_se'=r(cdf_se)
    tempname M_q
    matrix `M_q'=r(q)
    tempname M_q_l
    matrix `M_q_l'=r(q_l)
    tempname M_q_u
    matrix `M_q_u'=r(q_u)
    tempname M_qtt
    matrix `M_qtt'=r(qtt)
    tempname M_qtt_l
    matrix `M_qtt_l'=r(qtt_l)
    tempname M_qtt_u
    matrix `M_qtt_u'=r(qtt_u)
    tempname M_qvalid
    matrix `M_qvalid'=r(qvalid)
    tempname M_qtruncated
    matrix `M_qtruncated'=r(qtruncated)
    tempname M_comparison
    matrix `M_comparison'=r(comparison)
    tempname M_cdf_scale_status
    matrix `M_cdf_scale_status'=r(cdf_scale_status)
    tempname M_q_linf
    matrix `M_q_linf'=r(q_linf)
    tempname M_q_uinf
    matrix `M_q_uinf'=r(q_uinf)
    tempname M_q_empty
    matrix `M_q_empty'=r(q_empty)
    tempname M_qtt_linf
    matrix `M_qtt_linf'=r(qtt_linf)
    tempname M_qtt_uinf
    matrix `M_qtt_uinf'=r(qtt_uinf)
    tempname M_qtt_empty
    matrix `M_qtt_empty'=r(qtt_empty)
    tempname M_q_lboundary
    matrix `M_q_lboundary'=r(q_lboundary)
    tempname M_q_uboundary
    matrix `M_q_uboundary'=r(q_uboundary)
    tempname M_qtt_lboundary
    matrix `M_qtt_lboundary'=r(qtt_lboundary)
    tempname M_qtt_uboundary
    matrix `M_qtt_uboundary'=r(qtt_uboundary)
    tempname M_dte
    matrix `M_dte'=r(dte)
    tempname M_dte_l
    matrix `M_dte_l'=r(dte_l)
    tempname M_dte_u
    matrix `M_dte_u'=r(dte_u)
    tempname M_dte_se
    matrix `M_dte_se'=r(dte_se)
    tempname M_dte_scale_status
    matrix `M_dte_scale_status'=r(dte_scale_status)
    local S_radius=r(radius)
    local S_critical=r(critical)
    local S_dte_critical=r(dte_critical)
    local S_reps=r(reps)
    local S_mc_probability_se=r(mc_probability_se)
    local S_comparison_p=r(comparison_p)
    local S_comparison_radius=r(comparison_radius)
    local S_comparison_stat=r(comparison_stat)
    local S_emptybands=r(emptybands)
    local A=colsof(`curves')
    local H=rowsof(`curves')
    local Q=rowsof(`M_qtt')
    tempname PC PD PI PM PS QC QSE PAIRL PAIRU DB GR one DENS BW FULL QSSTAT
    matrix `QC'=J(`A'-1,3,.)
    matrix `QSE'=J(`Q',`A'-1,.)
    matrix `QSSTAT'=J(`A'-1,3,.)
    matrix `PAIRL'=J(`H',2*(`A'-1),.)
    matrix `PAIRU'=`PAIRL'
    matrix `M_qvalid'=J(`Q',1,1)
    local S_emptybands=0
    forvalues a=2/`A' {
        matrix `PC'=`curves'[1...,1],`curves'[1...,`a']
        matrix `PM'=`domains'[1,1...]\ `domains'[`a',1...]
        local opts
        if "`draws'"!="" {
            matrix `PD'=`draws'[1...,1..`H'],`draws'[1...,(`a'-1)*`H'+1..`a'*`H']
            local opts draws(`PD')
        }
        if "`scale'"!="" {
            matrix `PS'=`scale'[1...,1],`scale'[1...,`a']
            local opts `opts' scale(`PS')
        }
        local gc=cond(`a'==`gaussian',2,0)
        local fc=cond(`a'==`flexible',2,0)
        local dd=cond(`gc',`delta',0)
        local algorithm `qttmethod'
        if "`algorithm'"=="" | "`algorithm'"=="auto" local algorithm=cond(`a'==`flexible',"direct","indirect")
        if "`band'"=="studentized" & "`algorithm'"=="direct" & "`influence'"!="" {
            if `A'==2 local opts `opts' influence(`influence')
            else {
                matrix `PI'=`influence'[1...,1..`H'],`influence'[1...,(`a'-1)*`H'+1..`a'*`H']
                local opts `opts' influence(`PI')
            }
        }
        quietly _ddid_infer_core, curves(`PC') grid(`grid') domains(`PM') ///
            quantiles(`quantiles') level(`level') gaussian(`gc') flexible(`fc') ///
            delta(`dd') radius(`radius') band(`band') qtgrid(`qtgrid') ///
            qttmethod(`algorithm') densitybandwidth(`densitybandwidth') nobs(`nobs') `opts' `knownsupport' `continuous' `factualdiscrete'
        matrix `QC'[`a'-1,1]=(`a'-1,r(qtt_critical),r(qtt_available))
        local S_emptybands=`S_emptybands'+r(emptybands)
        matrix `one'=r(qvalid)
        mata: st_matrix("`M_qvalid'",st_matrix("`M_qvalid'"):*st_matrix("`one'"))
        matrix `one'=r(cdf_l)
        matrix `PAIRL'[1,2*(`a'-2)+1]=`one'
        matrix `one'=r(cdf_u)
        matrix `PAIRU'[1,2*(`a'-2)+1]=`one'
        matrix `one'=r(cdf)
        matrix `M_cdf'[1,`a']=`one'[1...,2]
        matrix `one'=r(cdf_l)
        matrix `M_cdf_l'[1,`a']=`one'[1...,2]
        matrix `one'=r(cdf_u)
        matrix `M_cdf_u'[1,`a']=`one'[1...,2]
        matrix `one'=r(cdf_se)
        matrix `M_cdf_se'[1,`a']=`one'[1...,2]
        matrix `one'=r(q)
        matrix `M_q'[1,`a']=`one'[1...,2]
        matrix `one'=r(q_l)
        matrix `M_q_l'[1,`a']=`one'[1...,2]
        matrix `one'=r(q_u)
        matrix `M_q_u'[1,`a']=`one'[1...,2]
        matrix `one'=r(qtruncated)
        matrix `M_qtruncated'[1,`a']=`one'[1...,2]
        matrix `one'=r(cdf_scale_status)
        matrix `M_cdf_scale_status'[1,`a']=`one'[1...,2]
        matrix `one'=r(q_linf)
        matrix `M_q_linf'[1,`a']=`one'[1...,2]
        matrix `one'=r(q_uinf)
        matrix `M_q_uinf'[1,`a']=`one'[1...,2]
        matrix `one'=r(q_empty)
        matrix `M_q_empty'[1,`a']=`one'[1...,2]
        matrix `one'=r(q_lboundary)
        matrix `M_q_lboundary'[1,`a']=`one'[1...,2]
        matrix `one'=r(q_uboundary)
        matrix `M_q_uboundary'[1,`a']=`one'[1...,2]
        matrix `one'=r(qtt)
        matrix `M_qtt'[1,`a'-1]=`one'
        matrix `one'=r(qtt_l)
        matrix `M_qtt_l'[1,`a'-1]=`one'
        matrix `one'=r(qtt_u)
        matrix `M_qtt_u'[1,`a'-1]=`one'
        matrix `one'=r(qtt_linf)
        matrix `M_qtt_linf'[1,`a'-1]=`one'
        matrix `one'=r(qtt_uinf)
        matrix `M_qtt_uinf'[1,`a'-1]=`one'
        matrix `one'=r(qtt_empty)
        matrix `M_qtt_empty'[1,`a'-1]=`one'
        matrix `one'=r(qtt_lboundary)
        matrix `M_qtt_lboundary'[1,`a'-1]=`one'
        matrix `one'=r(qtt_uboundary)
        matrix `M_qtt_uboundary'[1,`a'-1]=`one'
        matrix `one'=r(dte)
        matrix `M_dte'[1,`a'-1]=`one'
        matrix `one'=r(dte_l)
        matrix `M_dte_l'[1,`a'-1]=`one'
        matrix `one'=r(dte_u)
        matrix `M_dte_u'[1,`a'-1]=`one'
        matrix `one'=r(dte_se)
        matrix `M_dte_se'[1,`a'-1]=`one'
        matrix `one'=r(dte_scale_status)
        matrix `M_dte_scale_status'[1,`a'-1]=`one'
        if "`band'"=="studentized" {
            matrix `one'=r(qtt_se)
            matrix `QSE'[1,`a'-1]=`one'
            matrix `GR'=r(qtt_calibration_grid)
            matrix `one'=r(direct_boundary)
            matrix `one'[1,1]=`reportindex'
            matrix `one'[2,1]=`reportindex'
            matrix `one'[2,2]=`a'-1
            if `a'==2 matrix `DB'=`one'
            else matrix `DB'=`DB'\ `one'
            matrix `QSSTAT'[`a'-1,1]=(`a'-1,cond("`algorithm'"=="direct",1,2),r(qtt_status))
            matrix `one'=r(qtt_density)
            if `a'==2 matrix `DENS'=J(rowsof(`one'),1,`a'-1),`one'
            else matrix `DENS'=`DENS' \ (J(rowsof(`one'),1,`a'-1),`one')
            matrix `one'=r(qtt_density_bandwidth)
            if `a'==2 matrix `BW'=J(rowsof(`one'),1,`a'-1),`one'
            else matrix `BW'=`BW' \ (J(rowsof(`one'),1,`a'-1),`one')
            matrix `one'=r(qtt_full_grid)
            if `a'==2 matrix `FULL'=J(rowsof(`one'),1,`a'-1),`one'
            else matrix `FULL'=`FULL' \ (J(rowsof(`one'),1,`a'-1),`one')
        }

    }
    return matrix cdf=`M_cdf'
    return matrix cdf_l=`M_cdf_l'
    return matrix cdf_u=`M_cdf_u'
    return matrix cdf_se=`M_cdf_se'
    return matrix q=`M_q'
    return matrix q_l=`M_q_l'
    return matrix q_u=`M_q_u'
    return matrix qtt=`M_qtt'
    return matrix qtt_l=`M_qtt_l'
    return matrix qtt_u=`M_qtt_u'
    return matrix qvalid=`M_qvalid'
    return matrix qtruncated=`M_qtruncated'
    return matrix comparison=`M_comparison'
    return matrix cdf_scale_status=`M_cdf_scale_status'
    return matrix q_linf=`M_q_linf'
    return matrix q_uinf=`M_q_uinf'
    return matrix q_empty=`M_q_empty'
    return matrix qtt_linf=`M_qtt_linf'
    return matrix qtt_uinf=`M_qtt_uinf'
    return matrix qtt_empty=`M_qtt_empty'
    return matrix q_lboundary=`M_q_lboundary'
    return matrix q_uboundary=`M_q_uboundary'
    return matrix qtt_lboundary=`M_qtt_lboundary'
    return matrix qtt_uboundary=`M_qtt_uboundary'
    return matrix dte=`M_dte'
    return matrix dte_l=`M_dte_l'
    return matrix dte_u=`M_dte_u'
    return matrix dte_se=`M_dte_se'
    return matrix dte_scale_status=`M_dte_scale_status'
    return scalar radius=`S_radius'
    return scalar critical=`S_critical'
    return scalar dte_critical=`S_dte_critical'
    return scalar reps=`S_reps'
    return scalar mc_probability_se=`S_mc_probability_se'
    return scalar comparison_p=`S_comparison_p'
    return scalar comparison_radius=`S_comparison_radius'
    return scalar comparison_stat=`S_comparison_stat'
    return scalar emptybands=`S_emptybands'
    local qcrit=cond(`A'==2,`QC'[1,2],.)
    mata: st_local("available",strofreal(min(st_matrix("`QC'")[,3])))
    return matrix qtt_critical_method=`QC'
    return matrix cdf_pair_l=`PAIRL'
    return matrix cdf_pair_u=`PAIRU'
    if "`band'"=="studentized" {
        return matrix qtt_se=`QSE'
        return matrix qtt_calibration_grid=`GR'
        return matrix direct_boundary=`DB'
        return matrix qtt_density=`DENS'
        return matrix qtt_density_bandwidth=`BW'
        return matrix qtt_full_grid=`FULL'
        return matrix qtt_method_status=`QSSTAT'
    }
    return scalar qtt_critical=`qcrit'
    return scalar qtt_available=`available'
    return scalar level=`level'
    return local band "`band'"
    return local quantiles "`quantiles'"
end


