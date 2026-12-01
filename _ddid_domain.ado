*! ddid 0.8.1 30nov2026 -- evaluation grid and frozen per-CDF domains
program define _ddid_domain, rclass
    version 17.0
    syntax varname(numeric) [if] [in], [GRID(numlist ascending) NGRID(integer 101) ///
        YRANGE(numlist min=2 max=2 ascending) ///
        YPERCENTiles(numlist min=2 max=2 ascending) DOMAINS(name)]
    marksample use
    if "`yrange'"!="" & "`ypercentiles'"!="" exit 198
    if "`yrange'"!="" & "`domains'"!="" exit 198
    if missing(`ngrid') | `ngrid'<2 exit 198
    quietly count if `use'
    local nref=r(N)
    if `nref'<2 exit 2001
    if "`ypercentiles'"=="" & "`yrange'"=="" local ypercentiles 2.5 97.5
    if "`ypercentiles'"!="" {
        local pl : word 1 of `ypercentiles'
        local pu : word 2 of `ypercentiles'
        if missing(`pl',`pu') | `pl'<=0 | `pu'>=100 | `pl'>=`pu' exit 198
    }
    local rule scout
    if "`yrange'"!="" {
        local rule fixed
        local ymin : word 1 of `yrange'
        local ymax : word 2 of `yrange'
    }
    else if "`domains'"!="" {
        local rule estimated_each
        if colsof(`domains')!=2 exit 503
        mata: assert(!hasmissing(st_matrix("`domains'")))
        mata: assert(min(st_matrix("`domains'")[,2]-st_matrix("`domains'")[,1])>0)
        mata: st_local("ymin",strofreal(min(st_matrix("`domains'")[,1]),"%21.17g")); st_local("ymax",strofreal(max(st_matrix("`domains'")[,2]),"%21.17g"))
    }
    else {
        // The scout only needs a legal grid to fit the nuisance functions.
        // These outcome extrema do not define inference cutoff percentiles.
        quietly summarize `varlist' if `use', meanonly
        local ymin : display %21.17g r(min)
        local ymax : display %21.17g r(max)
    }
    if missing(`ymin',`ymax') | `ymin'>=`ymax' {
        di as error "Outcome endpoints must be finite and distinct; choose wider ypercentiles() or yrange()"
        exit 459
    }
    local requested=0
    local outside=0
    local gridvalues
    if "`grid'"=="" {
        forvalues j=1/`ngrid' {
            local z : display %21.17g (`ymin'+(`j'-1)*(`ymax'-`ymin')/(`ngrid'-1))
            if `j'==1 local z `ymin'
            if `j'==`ngrid' local z `ymax'
            local gridvalues `gridvalues' `z'
        }
        // Include every fitted cutoff. The regular grid spans their union;
        // the extra endpoints prevent numerical exclusion or empty domains.
        if "`domains'"!="" {
            forvalues j=1/`=rowsof(`domains')' {
                forvalues c=1/2 {
                    local z : display %21.17g `domains'[`j',`c']
                    local gridvalues `gridvalues' `z'
                }
            }
        }
    }
    else {
        foreach z of local grid {
            local ++requested
            if `z'>=. exit 198
            if "`rule'"=="fixed" & (`z'<`ymin' | `z'>`ymax') local ++outside
            else local gridvalues `gridvalues' `z'
        }
        // A declared outcome boundary must not silently move to the nearest
        // interior user node. Append endpoints before sorting/deduplicating.
        if "`rule'"=="fixed" local gridvalues `gridvalues' `ymin' `ymax'
        if "`domains'"!="" {
            forvalues j=1/`=rowsof(`domains')' {
                forvalues c=1/2 {
                    local z : display %21.17g `domains'[`j',`c']
                    local gridvalues `gridvalues' `z'
                }
            }
        }
    }
    if "`gridvalues'"=="" exit 459
    tempname G
    mata: st_matrix("`G'",uniqrows(sort(strtoreal(tokens(st_local("gridvalues")))',1)))
    local retained=rowsof(`G')
    if `retained'<2 exit 459
    if "`domains'"!="" {
        forvalues j=1/`=rowsof(`domains')' {
            mata: st_local("nodes",strofreal(sum((st_matrix("`G'"):>=st_matrix("`domains'")[`j',1]):&(st_matrix("`G'"):<=st_matrix("`domains'")[`j',2]))))
            if `nodes'<2 {
                di as error "CDF `j' has fewer than two grid nodes in its estimated domain; supply a wider/denser grid() or omit grid()"
                exit 459
            }
        }
    }
    mata: st_local("gridlist",invtokens(strofreal(st_matrix("`G'")',"%21.17g"),","))
    return local gridlist "`gridlist'"
    return local rule "`rule'"
    return local percentiles "`ypercentiles'"
    return scalar lower=`ymin'
    return scalar upper=`ymax'
    return scalar grid_lower=`G'[1,1]
    return scalar grid_upper=`G'[`retained',1]
    return scalar N_reference=`nref'
    return scalar N_grid_requested=`requested'
    return scalar N_grid_outside=`outside'
    return scalar N_grid_retained=`retained'
    return matrix grid=`G'
end

