*! ddid 0.8.1 30nov2026 -- paired estimator comparisons using common draws
program define _ddid_pair, rclass
    version 17.0
    syntax, CURVES(name) GRID(name) DOMAINS(name) PAIR(numlist min=2 max=2) ///
        [DRAWS(name) QUANTiles(numlist >0 <1) QTGRID(numlist >0 <1) Level(cilevel) ///
        NOBS(integer 0) QTTMETHOD(string) DENSITYBANDwidth(real 0) ///
        TOLERANCE(real -1) CDFTOLERANCE(real -1) KNOWNSUPPORT CONTINUOUS BAND(string) INFLUENCE(name)]
    if "`band'"=="" local band cdf
    if !inlist("`band'","cdf","studentized") exit 198
    if "`qttmethod'"=="" | "`qttmethod'"=="auto" local qttmethod direct
    if !inlist("`qttmethod'","direct","indirect") exit 198
    if "`quantiles'"=="" local quantiles .05 .25 .5 .75 .95
    if "`qtgrid'"=="" local qtgrid `quantiles'
    if (`tolerance'<=0 & `tolerance'!=-1) | missing(`tolerance') exit 198
    if (`cdftolerance'<=0 & `cdftolerance'!=-1) | missing(`cdftolerance') exit 198
    local a : word 1 of `pair'
    local b : word 2 of `pair'
    local A=colsof(`curves')
    local H=rowsof(`curves')
    if `a'==`b' | `a'!=floor(`a') | `b'!=floor(`b') | ///
        !inrange(`a',2,`A') | !inrange(`b',2,`A') exit 198
    tempname C D I M TT P PALL PCDF SE L U LI UI V ONE DENS BW
    * Delta_a-Delta_b = q_b-q_a: the factual component cancels exactly.
    matrix `C'=`curves'[1...,`b'],`curves'[1...,`a']
    matrix `M'=`domains'[`b',1...] \ `domains'[`a',1...]
    local opts
    if "`draws'"!="" {
        matrix `D'=`draws'[1...,(`b'-1)*`H'+1..`b'*`H'],`draws'[1...,(`a'-1)*`H'+1..`a'*`H']
        local opts draws(`D')
    }
    mata: st_matrix("`TT'",uniqrows(sort(strtoreal(tokens("`quantiles' `qtgrid'"))',1)))
    mata: st_local("alltau",invtokens(strofreal(st_matrix("`TT'")',"%21.17g")))
    quietly _ddid_infer_core, curves(`C') grid(`grid') domains(`M') ///
        quantiles(`alltau') level(`level') band(cdf) `opts' `knownsupport' `continuous'
    local ccritical=r(critical)
    matrix `P'=r(dte)
    matrix `L'=r(dte_l)
    matrix `U'=r(dte_u)
    * CDF comparison is first counterfactual minus second: F_a-F_b.
    * Its sign is opposite to the difference of their CDF effects.
    matrix `PCDF'=`grid',(-1*`P'),(-1*`U'),(-1*`L')
    * The CDF contrast is reported on the intersection of the two domains;
    * its component bands were calibrated on the full shaping grid.
    mata: ddid_pc=st_matrix("`PCDF'"); ddid_pm=st_matrix("`M'"); ddid_pk=selectindex((ddid_pc[,1]:>=max(ddid_pm[,1])):&(ddid_pc[,1]:<=min(ddid_pm[,2]))); if(rows(ddid_pk)) st_matrix("`PCDF'",ddid_pc[ddid_pk,]); else st_matrix("`PCDF'",J(1,4,.))
    local critical=r(qtt_critical)
    local available=r(qtt_available)
    local status=cond(`available',0,100)
    matrix `P'=r(qtt)
    matrix `L'=r(qtt_l)
    matrix `U'=r(qtt_u)
    matrix `LI'=r(qtt_linf)
    matrix `UI'=r(qtt_uinf)
    matrix `SE'=J(rowsof(`TT'),1,.)
    matrix `V'=J(rowsof(`TT'),1,`available')
    if "`band'"=="studentized" {
        if "`knownsupport'"!="" exit 198
        if "`qttmethod'"=="direct" & "`influence'"!="" {
            matrix `I'=`influence'[1...,(`b'-1)*`H'+1..`b'*`H'],`influence'[1...,(`a'-1)*`H'+1..`a'*`H']
            local opts `opts' influence(`I')
        }
        quietly _ddid_infer_core, curves(`C') grid(`grid') domains(`M') ///
            quantiles(`alltau') qtgrid(`alltau') level(`level') band(studentized) ///
            qttmethod(`qttmethod') densitybandwidth(`densitybandwidth') nobs(`nobs') `opts' continuous
        local critical=r(qtt_critical)
        local available=r(qtt_available)
        local status=r(qtt_status)
        matrix `P'=r(qtt)
        matrix `L'=r(qtt_l)
        matrix `U'=r(qtt_u)
        matrix `SE'=r(qtt_se)
        matrix `LI'=J(rowsof(`TT'),1,0)
        matrix `UI'=`LI'
        matrix `V'=J(rowsof(`TT'),1,`available')
        matrix `DENS'=r(qtt_density)
        matrix `BW'=r(qtt_density_bandwidth)
    }
    matrix `PALL'=`TT',`P',`SE',`L',`U',`LI',`UI',`V'
    mata: st_matrix("`ONE'",_ddid_pair_subset(st_matrix("`PALL'"),strtoreal(tokens("`quantiles'"))))
    matrix colnames `PALL'=tau point se lower upper lower_open upper_open available
    matrix colnames `ONE'=tau point se lower upper lower_open upper_open available
    matrix colnames `PCDF'=y point lower upper
    local agree=.
    local cagree=.
    if `tolerance'>0 {
        mata: st_local("agree",strofreal(_ddid_pair_agreement(st_matrix("`PALL'")[,4..5],`tolerance')))
    }
    if `cdftolerance'>0 {
        mata: st_local("cagree",strofreal(_ddid_pair_agreement(st_matrix("`PCDF'")[,3..4],`cdftolerance')))
    }
    return matrix pair_qtt=`ONE'
    return matrix pair_qtt_grid=`PALL'
    return matrix pair_cdf=`PCDF'
    if "`band'"=="studentized" {
        return matrix qtt_density=`DENS'
        return matrix qtt_density_bandwidth=`BW'
    }
    return scalar qtt_critical=`critical'
    return scalar qtt_available=`available'
    return scalar qtt_status=`status'
    return scalar cdf_critical=`ccritical'
    return scalar qtt_agreement=`agree'
    return scalar cdf_agreement=`cagree'
    return local qttmethod "`qttmethod'"
end
