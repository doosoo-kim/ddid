*! ddid 0.8.1 30nov2026 -- nested continuous/categorical sieve construction
program define _ddid_sieve, rclass
    version 17.0
    syntax [varlist(numeric default=none)] [if] [in], BASIS(string) PREFIX(name) ///
        [CATEGorical(varlist numeric) DIMension(integer 0) DEFAULTDIMension(integer 0) ///
         STRUCTure(string) BOUNDS(numlist) DEGree(integer 0) SLEVEL(integer -1) SPLINEOrder(integer 4)]
    marksample use
    markout `use' `categorical'
    local basis=lower("`basis'")
    local structure=lower("`structure'")
    if "`structure'"=="" local structure tensor
    if !inlist("`basis'","spline","bspline","polynomial") | !inlist("`structure'","additive","tensor") exit 198
    local overlap : list varlist & categorical
    if "`overlap'"!="" {
        di as error "A variable cannot be both continuous and categorical"
        exit 198
    }
    local rawvars `varlist' `categorical'
    local rawvars : list retokenize rawvars
    local unique : list uniq rawvars
    if "`unique'"!="`rawvars'" {
        di as error "Repeated underlying variables are not allowed"
        exit 198
    }
    if "`rawvars'"=="" exit 198
    local p : word count `varlist'
    local q : word count `categorical'
    if missing(`dimension',`defaultdimension') | min(`dimension',`defaultdimension')<0 exit 198
    if missing(`degree',`slevel') | `degree'<0 | `slevel'<-1 exit 198
    if (`degree'>0 & "`basis'"!="polynomial") | (`slevel'>=0 & !inlist("`basis'","spline","bspline")) exit 198
    if (`degree'>0 | `slevel'>=0) & `dimension'>0 exit 198
    if "`basis'"=="bspline" & `slevel'<0 exit 198
    if missing(`splineorder') | `splineorder'<1 | `splineorder'>10 exit 198
    local order=cond("`basis'"=="bspline",`splineorder',2)
    if "`basis'"=="bspline" & `p'>0 & `order'==1 & `slevel'==0 {
        di as error "Order-one splines with continuous covariates require slevel() >= 1; level zero is constant only"
        exit 198
    }
    local nb : word count `bounds'
    if inlist("`basis'","spline","bspline") & `p'>0 & `nb'==0 {
        di as error "Spline bases require fixed bounds() for the continuous variables"
        exit 198
    }
    if `nb'!=0 & `nb'!=2*`p' {
        di as error "bounds() requires one lower-upper pair per continuous variable, in variable order"
        exit 198
    }
    if `nb' {
        forvalues j=1/`p' {
            local il=2*`j'-1
            local iu=2*`j'
            local lo : word `il' of `bounds'
            local hi : word `iu' of `bounds'
            if missing(`lo',`hi') | `lo'>=`hi' exit 198
        }
    }
    quietly count if `use'
    if r(N)==0 exit 2000
    capture mata: _ddid_sieve_loaded()
    if _rc {
        quietly findfile _ddid_sieve.mata
        quietly do "`r(fn)'"
    }
    tempname mapping levels spec outside
    mata: _ddid_sieve_plan("`varlist'","`categorical'","`use'","`structure'", ///
        `dimension',`defaultdimension',`degree',`slevel',`order',"`mapping'","`levels'","`spec'")
    local dimension=`spec'[1,3]
    local k=`dimension'-1
    local nm=`spec'[1,1]-1
    if strlen("`prefix'_`k'")>32 exit 198
    local outputs
    local mainvars
    local catmainvars
    if `k'>0 {
        forvalues j=1/`k' {
            local out `prefix'_`j'
            confirm new variable `out'
            local outputs `outputs' `out'
            if `j'<=`nm' local mainvars `mainvars' `out'
            if `j'>`p' & `j'<=`nm' local catmainvars `catmainvars' `out'
        }
    }
    // Level dictionary and map are determined before generating any columns.
    // Bootstrap workers copy these columns; they never relearn category codes.
    foreach out of local outputs {
        quietly generate double `out'=.
    }
    mata: _ddid_sieve_build("`varlist'","`categorical'","`use'","`outputs'", ///
        "`basis'","`bounds'","`mapping'","`levels'","`outside'","realizedbounds",`slevel',`order')
    matrix colnames `mapping' = `rawvars'
    if `k'>0 {
        local rownames
        forvalues j=1/`k' {
            local rownames `rownames' term`j'
            label variable `prefix'_`j' "ddid `basis' `structure' sieve term `j'"
        }
        matrix rownames `mapping' = `rownames'
    }
    else matrix rownames `mapping' = intercept_only
    matrix colnames `levels'=cat_index level_index value reference
    local transform affine_sample
    if `nb' local transform affine
    if `p'==0 local transform categorical
    local space prefix
    if `degree'>0 local space complete_degree
    if `slevel'>=0 local space complete_spline
    return local space "`space'"
    return scalar degree=`degree'
    return scalar splinelevel=`slevel'
    return scalar splineorder=`order'
    return local varlist "`outputs'"
    return local mainvars "`mainvars'"
    return local catmainvars "`catmainvars'"
    return local catvars "`catmainvars'"
    return local rawvars "`rawvars'"
    return local continuous "`varlist'"
    return local categorical "`categorical'"
    return local basis "`basis'"
    return local structure "`structure'"
    return local transform "`transform'"
    return local bounds "`realizedbounds'"
    return scalar dimension=`dimension'
    return scalar min_dimension=`spec'[1,1]
    return scalar max_dimension=`spec'[1,2]
    return scalar N_terms=`k'
    return scalar N_outside=scalar(`outside')
    return matrix mapping=`mapping'
    return matrix category_levels=`levels'
end
