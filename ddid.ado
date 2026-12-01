*! ddid 0.8.1 30nov2026 -- Distributional difference-in-differences
program define ddid, eclass sortpreserve
    version 17.0
    if replay() {
        if "`e(cmd)'"!="ddid" exit 301
        _ddid_display
        exit
    }
    local rngstate `"`c(rngstate)'"'
    preserve
    capture noisily _ddid_main `0'
    local rc = _rc
    restore
    quietly set rngstate `rngstate'
    if `rc' {
        ereturn clear
        exit `rc'
    }
    ereturn local cmdline `"ddid `0'"'
    _ddid_display
end

program define _ddid_main, eclass
    version 17.0
    syntax varlist(fv numeric min=1) [if] [in], ///
        [GROUP(varname numeric) TIME(varname numeric) ID(varname) COHORT(varname numeric) ///
        METHOD(string) VARMETHOD(string) BAND(string) OUTCOME(string) SUPPORT(numlist ascending) ///
        QTGRID(numlist ascending >0 <1) FINITERADIUS(real -1) ///
        QTTMethod(string) DENSitybandwidth(real 0) PAIR(string) PAIRBand(string) ///
        TOLerance(real -1) CDFTOLerance(real -1) ///
        MOMents(varlist fv numeric) PSCore(varlist fv numeric) ///
        GVARS(varlist fv numeric) SIEVE(varlist numeric) CATEGorical(varlist numeric) BASIS(string) STRUCTure(string) ///
        MDIMension(integer 0) PDIMension(integer 0) MDEGree(integer 0) PDEGree(integer 0) ///
         MLevel(integer -1) PLevel(integer -1) SPLINEOrder(integer 4) SIEVEBOUNDS(numlist) REDUCTION(string) ///
        GRID(numlist ascending) NGRID(integer 101) ///
        YRANGE(numlist min=2 max=2 ascending) YPERCENTiles(numlist min=2 max=2 ascending) ///
        QUANTiles(numlist ascending >0 <1) QRANGE(numlist min=2 max=2 ascending >0 <1) ///
        REPS(integer 999) WORKERS(integer 1) ///
        VCE(string) SEED(integer 20261108) FOLDS(string) NOCROSSFit SAMPLING(string) ///
        CONTROLS(string) AGGregate(string) BASELINE(numlist max=1) COMParisons(name) ///
        TRIMBIN(varname numeric) PILOT(real .2) TRIMCUT(real .05) ///
        VFLOOR(real .000001) PCLIP(real .000001) MEANBOUND(real 100000000) ///
        VARIANCEBOUND(real 1000000000000) BANDwidth(real 0) DELTA(real 0) Level(cilevel) ///
        STATAPATH(string) WORKDIR(string) TIMEOUT(integer 3600) PREPARE]
    // Empty folds() means the unchanged two-fold default. An explicit
    // one-fold request is the full-sample option, not a degenerate split.
    if "`folds'"=="" {
        local folds=2
        if "`nocrossfit'"!="" local folds=1
    }
    capture confirm integer number `folds'
    if _rc exit 198
    if missing(`folds') | `folds'<1 exit 198
    if "`nocrossfit'"!="" & `folds'>1 {
        di as error "nocrossfit cannot be combined with folds() greater than one"
        exit 198
    }
    local fullsample=(`folds'==1)
    marksample use, novarlist
    if "`yrange'"!="" & "`ypercentiles'"!="" {
        di as error "Specify yrange() or ypercentiles(), not both"
        exit 198
    }
    if "`ypercentiles'"!="" {
        local plo : word 1 of `ypercentiles'
        local phi : word 2 of `ypercentiles'
        if missing(`plo',`phi') | `plo'<=0 | `phi'>=100 | `plo'>=`phi' {
            di as error "ypercentiles() requires 0 < lower < upper < 100"
            exit 198
        }
    }
    if "`baseline'"=="" local baseline=.
    gettoken y rest : varlist
    confirm numeric variable `y'
    local staggered = ("`cohort'"!="")
    if `staggered' {
        if "`time'"=="" | "`group'"!="" {
            di as error "cohort() requires time() and cannot be combined with group()"
            exit 198
        }
        local x `rest'
    }
    else if "`group'"!="" | "`time'"!="" {
        if "`group'"=="" | "`time'"=="" {
            di as error "Specify both group() and time()"
            exit 198
        }
        local x `rest'
    }
    else {
        gettoken group rest : rest
        gettoken time x : rest
        if "`group'"=="" | "`time'"=="" {
            di as error "Syntax: ddid outcome group time [covariates], options"
            exit 198
        }
        confirm numeric variable `group' `time'
    }
    if "`method'"=="" local method gaussian
    local method = lower("`method'")
    if "`method'"=="both" local methods gaussian flexible
    else if "`method'"=="all" local methods gaussian sieve_gaussian flexible_link flexible
    else if "`method'"=="finite_all" local methods flexible_link flexible
    else if inlist("`method'","kw","gaussian","sieve_gaussian","flexible_link","flexible") local methods `method'
    else {
        local methods
        foreach candidate of local method {
            if !inlist("`candidate'","gaussian","sieve_gaussian","flexible_link","flexible","kw") {
                di as error "method() must name gaussian, sieve_gaussian, flexible_link, flexible, kw, or the all/both/finite_all aliases."
                exit 198
            }
            local already : list candidate in methods
            if `already' {
                di as error "method() may not repeat a method name."
                exit 198
            }
            local methods `methods' `candidate'
        }
    }
    local hasflex=0
    foreach mm of local methods {
        if inlist("`mm'","sieve_gaussian","flexible") local hasflex=1
    }
    if "`varmethod'"=="" {
        if `hasflex' local varmethod residual
        else local varmethod rawmoment
    }
    local varmethod=lower("`varmethod'")
    if !inlist("`varmethod'","rawmoment","residual") {
        di as error "varmethod() must be rawmoment or residual"
        exit 198
    }
    if "`varmethod'"=="residual" {
        if !`hasflex' {
            di as error "varmethod(residual) requires sieve_gaussian or flexible among the requested methods"
            exit 198
        }
    }
    if "`band'"=="" local band cdf
    if !inlist("`band'","cdf","studentized") {
        di as error "band() must be cdf or studentized. jointregion and the former finite alias were removed."
        di as error "For known finite support use outcome(discrete) support(...) band(cdf)."
        exit 198
    }
    if "`qttmethod'"=="" local qttmethod auto
    if "`pairband'"=="" local pairband `band'
    if !inlist("`pairband'","cdf","studentized") exit 198
    local qttmethod=lower("`qttmethod'")
    if !inlist("`qttmethod'","auto","direct","indirect") exit 198
    if missing(`densitybandwidth',`tolerance',`cdftolerance') | `densitybandwidth'<0 exit 198
    if (`tolerance'!=-1 & `tolerance'<=0) | (`cdftolerance'!=-1 & `cdftolerance'<=0) exit 198
    local paircols
    local pair=lower(strtrim("`pair'"))
    if "`pair'"!="" {
        local npair : word count `pair'
        if `npair'!=2 {
            di as error "pair() requires two distinct method names included in method()."
            exit 198
        }
        local first : word 1 of `pair'
        local second : word 2 of `pair'
        if "`first'"=="`second'" exit 198
        foreach requested of local pair {
            local position : list posof "`requested'" in methods
            if !`position' {
                di as error "pair(): `requested' is not among the requested methods."
                exit 198
            }
            local paircols `paircols' `=`position'+1'
        }
    }
    else if `tolerance'!=-1 | `cdftolerance'!=-1 {
        di as error "tolerance() and cdftolerance() require pair()."
        exit 198
    }
    if "`outcome'"=="" local outcome unspecified
    if !inlist("`outcome'","unspecified","continuous","discrete") exit 198
    if "`outcome'"=="discrete" & "`support'"=="" {
        foreach mm of local methods {
            if inlist("`mm'","flexible_link","flexible") {
                di as error "Discrete Flexible Link and Fully Flexible estimation require the complete known support()"
                di as error "The support-aware estimator selects evaluation points inside the known support gaps"
                exit 198
            }
        }
    }
    if "`band'"=="studentized" & "`outcome'"!="continuous" {
        di as error "band(studentized) requires outcome(continuous) and the continuous-QTT regularity conditions"
        exit 198
    }
    if "`support'"!="" {
        if "`outcome'"!="discrete" | "`id'"=="" | `staggered' {
            di as error "support() currently requires a canonical two-period panel and outcome(discrete)"
            exit 198
        }
        if "`grid'`yrange'`ypercentiles'"!="" {
            di as error "support() supplies the complete grid and domain; do not combine it with grid(), yrange(), or ypercentiles()"
            exit 198
        }
        local ns : word count `support'
        if `ns'<2 exit 198
        local grid `support'
        local slo : word 1 of `support'
        local shi : word `ns' of `support'
        local yrange `slo' `shi'
        if "`method'"=="flexible_link" {
            if "`sieve'`categorical'`pscore'"!="" {
                di as error "Finite-support L uses its G/L moment basis; use positional covariates or gvars(), not sieve()/pscore()."
                exit 198
            }
            if "`gvars'"=="" & "`moments'"!="" local gvars `moments'
        }
        else if "`sieve'`categorical'`moments'`pscore'`gvars'"!="" {
            di as error "Finite-support F uses saturated cells from the positional baseline covariates."
            di as error "For L with continuous covariates request method(flexible_link) separately."
            exit 198
        }
        local reduction none
        foreach mm of local methods {
            if !inlist("`mm'","flexible_link","flexible") {
                di as error "support() selects the finite-cell L/F estimator; use flexible_link, flexible, or finite_all"
                di as error "For G/SG proxy CDFs or KW, use grid()/yrange() without claiming known support for a Gaussian proxy"
                exit 198
            }
        }
    }
    if `finiteradius'!= -1 & `finiteradius'<=0 exit 198
    if "`band'"!="cdf" & `delta'>0 {
        di as error "delta() is an approximation allowance for band(cdf) only"
        exit 198
    }
    if "`vce'"=="" local vce multiplier
    if !inlist("`vce'","bootstrap","multiplier") exit 198
    if "`vce'"=="bootstrap" & "`qttmethod'"=="direct" {
        di as error "qttmethod(direct) uses the multiplier CDF process; choose vce(multiplier)."
        exit 198
    }
    if "`pair'"!="" & "`pairband'"=="studentized" & "`support'"!="" {
        di as error "Known finite-support paired quantiles require pairband(cdf)."
        exit 198
    }
    if "`sampling'"=="" local sampling pooled
    if !inlist("`sampling'","pooled","fixedwave") exit 198
    local design = cond("`id'"=="","rcs","panel")
    if "`design'"=="panel" & "`sampling'"=="fixedwave" {
        di as error "sampling(fixedwave) is for repeated cross sections only"
        exit 198
    }
    if "`controls'"=="" local controls notyet
    if !inlist("`controls'","notyet","never") exit 198
    if "`aggregate'"=="" local aggregate = cond(`staggered',"overall","none")
    if !inlist("`aggregate'","none","overall","event","cohort","calendar") exit 198
    if !`staggered' & ("`aggregate'"!="none" | "`comparisons'"!="" | `baseline'<.) {
        di as error "Aggregation and comparison options require cohort()"
        exit 198
    }
    if missing(`reps',`workers',`folds',`ngrid',`seed',`timeout',`vfloor',`pclip',`meanbound',`variancebound',`bandwidth',`delta',`pilot',`trimcut') exit 198
    if `reps'<0 | `reps'==1 | `workers'<1 | `folds'<1 | `ngrid'<2 | `seed'<1 | `seed'>2147483645 | `timeout'<1 exit 198
    if `vfloor'<=0 | `variancebound'<=`vfloor' | `meanbound'<=0 | `pclip'<=0 | `pclip'>=.25 | `delta'<0 | `delta'>1 | `bandwidth'<0 exit 198
    if "`trimbin'"!="" & (`pilot'<=0 | `pilot'>=1 | `trimcut'<=0 | `trimcut'>=.25) exit 198
    if "`trimbin'"!="" & "`design'"=="rcs" & `trimcut'>=.125 {
        di as error "RCS trimming requires 0 < trimcut() < 1/8"
        exit 198
    }
    if "`prepare'"!="" & (`reps'==0 | "`workdir'"=="") {
        di as error "prepare requires reps()>1 and a new workdir()"
        exit 198
    }
    // The QTT probability interval is separate from the CDF outcome domain.
    // Explicit report probabilities determine the interval if qrange() is omitted.
    if "`qrange'"=="" {
        if "`quantiles'"=="" local qrange .05 .95
        else {
            local nqshow : word count `quantiles'
            local qlo : word 1 of `quantiles'
            local qhi : word `nqshow' of `quantiles'
            local qrange `qlo' `qhi'
        }
    }
    local qlo : word 1 of `qrange'
    local qhi : word 2 of `qrange'
    if "`quantiles'"=="" {
        local quantiles `qlo'
        local nmiddle=0
        foreach qq in .25 .5 .75 {
            if `qq'>`qlo' & `qq'<`qhi' {
                local quantiles `quantiles' `qq'
                local ++nmiddle
            }
        }
        if !`nmiddle' & `qlo'<`qhi' {
            local qmid=(`qlo'+`qhi')/2
            local quantiles `quantiles' `qmid'
        }
        if `qlo'<`qhi' local quantiles `quantiles' `qhi'
    }
    foreach qq of local quantiles {
        if `qq'<`qlo' | `qq'>`qhi' {
            di as error "quantiles() must lie inside qrange(), whose endpoints are probabilities in (0,1)."
            exit 198
        }
    }
    if "`qtgrid'"=="" {
        if `qlo'==`qhi' local qtgrid `qlo'
        else {
            local qtgrid
            forvalues qi=0/200 {
                local qq=`qlo'+(`qhi'-`qlo')*`qi'/200
                local qtgrid `qtgrid' `qq'
            }
        }
    }
    local nqcal : word count `qtgrid'
    local qcal_lo : word 1 of `qtgrid'
    local qcal_hi : word `nqcal' of `qtgrid'
    if `qcal_lo'>`qlo'+1e-12 | `qcal_hi'<`qhi'-1e-12 {
        di as error "qtgrid() must span the entire declared QTT probability interval."
        di as error "Supply both endpoints and a sufficiently fine calibration mesh."
        exit 198
    }
    if `qcal_lo'<`qlo'-1e-12 | `qcal_hi'>`qhi'+1e-12 {
        di as error "qtgrid() must stay inside qrange(); change qrange() to calibrate over a wider interval."
        exit 198
    }
    if missing(`mdimension',`pdimension',`mdegree',`pdegree',`mlevel',`plevel') | ///
        min(`mdimension',`pdimension',`mdegree',`pdegree')<0 | min(`mlevel',`plevel')<-1 exit 198
    local completepoly=(`mdegree'>0 | `pdegree'>0)
    local completespline=(`mlevel'>=0 | `plevel'>=0)
    if (`completepoly' & min(`mdegree',`pdegree')==0) | ///
       (`completespline' & min(`mlevel',`plevel')<0) {
        di as error "Specify both mdegree()/pdegree(), or both mlevel()/plevel(), to declare complete spaces"
        exit 198
    }
    if (`completepoly' | `completespline') & (`mdimension'>0 | `pdimension'>0) {
        di as error "Complete degree/level options derive dimensions; do not combine them with dimension options"
        exit 198
    }
    if `completepoly' & `completespline' exit 198
    local automatic=("`sieve'`categorical'"!="")
    local shared : list sieve & categorical
    if "`shared'"!="" {
        di as error "Continuous sieve() variables and categorical() variables must be disjoint"
        exit 198
    }
    if !`automatic' & ("`basis'`structure'`sievebounds'"!="" | `mdimension'>0 | `pdimension'>0 | `completepoly' | `completespline') {
        di as error "Basis options and dimensions require sieve() or categorical()"
        exit 198
    }
    if `automatic' & "`moments'`pscore'"!="" {
        di as error "Use automatic sieve()/categorical() or explicit moments()/pscore() bases"
        exit 198
    }
    if "`reduction'"=="" local reduction=cond(`automatic' & !`completepoly' & !`completespline',"separation","none")
    if !inlist("`reduction'","none","rank","separation") exit 198
    local sieve_continuous `sieve'
    local sieve_categorical `categorical'
    local sieve_vars `sieve' `categorical'
    local auto_gcat=("`categorical'"!="" & "`gvars'"=="")
    if `automatic' {
        if "`basis'"=="" local basis polynomial
        if "`structure'"=="" local structure tensor
        if !inlist("`basis'","spline","bspline","polynomial") | !inlist("`structure'","tensor","additive") exit 198
        if (`completepoly' & "`basis'"!="polynomial") | (`completespline' & !inlist("`basis'","spline","bspline")) {
            di as error "Degree options require basis(polynomial); level options require basis(spline) or basis(bspline)"
            exit 198
        }
        if "`basis'"=="bspline" & !`completespline' {
            di as error "basis(bspline) requires mlevel() and plevel(); dimensions are derived from the complete spaces"
            exit 198
        }
        if missing(`splineorder') | `splineorder'<1 | `splineorder'>10 exit 198
        markout `use' `sieve' `categorical'
        if "`categorical'"=="" & "`gvars'`x'"=="" local gvars `sieve'
    }
    if `auto_gcat' {
        // Preserve positional Gaussian regressors, but categorical main
        // effects use the declared frozen reference coding, never numeric codes.
        // Expand ## before filtering so its main effects are not added twice.
        markout `use' `y' `time' `group' `cohort' `trimbin'
        if "`id'"!="" markout `use' `id', strok
        local positional
        if "`x'"!="" {
            quietly fvexpand `x' if `use'
            local firstpass `r(varlist)'
            foreach term of local firstpass {
                quietly _ms_parse_parts `term'
                if "`r(type)'"=="interaction" {
                    local pn=r(k_names)
                    local pxraw
                    forvalues pj=1/`pn' {
                        local pxraw `pxraw' `r(name`pj')'
                    }
                }
                else local pxraw `r(name)'
                markout `use' `pxraw'
            }
            quietly fvexpand `x' if `use'
            local positional `r(varlist)'
        }
        local seen_cont
        local seen_raw
        local gbase
        foreach term of local positional {
            quietly _ms_parse_parts `term'
            local main=("`r(type)'"!="interaction")
            local rawmain=("`r(type)'"=="variable")
            local underlying `r(name)'
            local iscat : list underlying in categorical
            local duplicate : list underlying in seen_raw
            if !(`main' & `iscat') & !(`rawmain' & `duplicate') local gbase `gbase' `term'
            if `rawmain' local seen_raw `seen_raw' `underlying'
            if `main' local seen_cont `seen_cont' `underlying'
        }
        local add_cont : list sieve - seen_cont
        local gvars `gbase' `add_cont'
    }
    // The new mixed interface obtains all automatic nuisance regressors from
    // declared variables. Continuous-only legacy calls retain their behavior.
    if "`categorical'"=="" {
        if "`moments'"=="" local moments `x'
        if "`pscore'"=="" local pscore `x'
    }
    if "`gvars'"=="" & !`auto_gcat' local gvars `x'
    // Resolve complete cases before choosing factor levels. In particular,
    // categories present only outside if/in or on rows with missing inputs
    // must not create all-zero basis columns in the analysis sample.
    markout `use' `y' `time' `group' `cohort' `trimbin'
    if "`id'"!="" markout `use' `id', strok
    foreach kind in moments pscore gvars {
        local list ``kind''
        if "`list'"!="" {
            quietly fvexpand `list' if `use'
            local expanded `r(varlist)'
            foreach term of local expanded {
                quietly _ms_parse_parts `term'
                if "`r(type)'"=="interaction" {
                    local nv=r(k_names)
                    local underlying
                    forvalues vi=1/`nv' {
                        local underlying `underlying' `r(name`vi')'
                    }
                }
                else local underlying `r(name)'
                markout `use' `underlying'
            }
        }
    }
    // Expand once, dropping Stata's declared omitted/base numeric columns.
    // Convert the full expansion first so fvrevar does not reinterpret the
    // first surviving factor level as a new base. The optional prefix rule is
    // applied later within every comparison and nonparametric resample.
    foreach kind in moments pscore gvars {
        local list ``kind''
        if "`list'"!="" {
            quietly fvexpand `list' if `use'
            local expanded `r(varlist)'
            quietly fvrevar `expanded'
            local numeric_columns `r(varlist)'
            local included
            local position=0
            foreach term of local expanded {
                local ++position
                quietly _ms_parse_parts `term'
                if !r(omit) {
                    local column : word `position' of `numeric_columns'
                    local included `included' `column'
                }
            }
            local `kind' `included'
        }
    }
    markout `use' `y' `time' `group' `cohort' `moments' `pscore' `gvars' `trimbin'
    if "`id'"!="" markout `use' `id', strok
    quietly count if `use'
    if r(N)<8 {
        di as error "Too few complete observations"
        exit 2001
    }
    local inputn = r(N)
    tempvar yy dd tt ii gg bb
    quietly gen double `yy'=`y' if `use'
    quietly gen double `tt'=`time' if `use'
    if `staggered' {
        quietly gen double `gg'=`cohort' if `use'
        quietly gen byte `dd'=0 if `use'
        quietly count if `use' & (`gg'<0 | `gg'>=.)
        if r(N) {
            di as error "cohort() uses 0 for never treated and positive first-treatment dates"
            exit 459
        }
    }
    else {
        quietly gen double `dd'=`group' if `use'
        quietly gen byte `gg'=0 if `use'
        quietly count if `use' & !inlist(`dd',0,1)
        if r(N) {
            di as error "Treatment group must be coded 0 or 1"
            exit 459
        }
    }
    if "`id'"!="" quietly egen long `ii'=group(`id') if `use'
    else quietly gen long `ii'=_n if `use'
    if "`trimbin'"!="" quietly gen double `bb'=`trimbin' if `use'
    else quietly gen byte `bb'=1 if `use'
    // Construct fixed functions of underlying covariates, with independent
    // input units determining the default dimension before trimming/balancing.
    // Polynomial normalization changes coordinates, not the raw polynomial
    // space. Spline bounds/knots are fixed by the user. No outcome or RNG use.
    local sieve_N_input=.
    local sieve_N_outside=0
    local sieve_mapping
    local sieve_transform
    local sieve_category_levels
    local sieve_mmapping
    local sieve_pmapping
    local sieve_design
    local sieve_min_dimension=.
    local sieve_max_dimension=.
    local sieve_N_terms=0
    local sieve_space explicit
    local sieve_dimension_rule explicit
    local sieve_mdegree=`mdegree'
    local sieve_pdegree=`pdegree'
    local sieve_mlevel=`mlevel'
    local sieve_plevel=`plevel'
    local sieve_splineorder=cond("`basis'"=="bspline",`splineorder',cond("`basis'"=="spline",2,.))
    if `automatic' {
        tempvar unittag
        quietly egen byte `unittag'=tag(`ii') if `use'
        quietly count if `unittag'==1 & `use'
        local sieve_N_input=r(N)
        local nv : word count `sieve'
        local sieve_min_dimension=1+`nv'
        local catmax=1
        foreach cat of local categorical {
            tempvar cattag
            quietly egen byte `cattag'=tag(`cat') if `use'
            quietly count if `use' & `cattag'==1
            local nlevels=r(N)
            local sieve_min_dimension=`sieve_min_dimension'+`nlevels'-1
            local catmax=`catmax'*`nlevels'
        }
        if `nv'==0 {
            local sieve_max_dimension=`catmax'
            if "`structure'"=="additive" local sieve_max_dimension=`sieve_min_dimension'
        }
        local defaultdim=min(`sieve_max_dimension',max(`sieve_min_dimension',2+floor(`sieve_N_input'^.28)))
        local sieve_space prefix
        local sieve_dimension_rule user_dimensions
        if `mdimension'==0 | `pdimension'==0 local sieve_dimension_rule sample_size_heuristic
        if `mdimension'==0 local mdimension=`defaultdim'
        if `pdimension'==0 local pdimension=`defaultdim'
        local maxdim=max(`mdimension',`pdimension')
        if min(`mdimension',`pdimension')<`sieve_min_dimension' | `maxdim'>`sieve_max_dimension' {
            di as error "Dimensions must include all main effects and not exceed the finite categorical basis"
            di as error "Minimum total dimension: `sieve_min_dimension'; maximum: `sieve_max_dimension' (. means unbounded)"
            exit 198
        }
        tempname basisprefix MAP CATMAP
        local boundopt
        if "`categorical'"!="" local boundopt categorical(`categorical')
        if "`sievebounds'"!="" local boundopt `boundopt' bounds(`sievebounds')
        if "`basis'"=="bspline" local boundopt `boundopt' splineorder(`splineorder')
        local sizeopt dimension(`maxdim')
        if `completepoly' {
            local sizeopt degree(`=max(`mdegree',`pdegree')')
            local sieve_space complete_degree
            local sieve_dimension_rule user_degrees
        }
        if `completespline' {
            local sizeopt slevel(`=max(`mlevel',`plevel')')
            local sieve_space complete_spline
            local sieve_dimension_rule user_levels
        }
        quietly _ddid_sieve `sieve' if `use', basis(`basis') structure(`structure') ///
            `sizeopt' prefix(`basisprefix') `boundopt'
        local allbasis `r(varlist)'
        local sieve_transform `r(transform)'
        local sievebounds `r(bounds)'
        local sieve_N_outside=r(N_outside)
        local sieve_N_terms=r(N_terms)
        if `auto_gcat' local gvars `gvars' `r(catvars)'
        matrix `MAP'=r(mapping)
        if "`basis'"=="bspline" {
            local mdimension=r(dimension)
            local pdimension=r(dimension)
            local maxdim=`mdimension'
        }
        else if `completepoly' | `completespline' {
            mata: st_local("mdimension",strofreal(_ddid_sieve_cutoff(st_matrix("`MAP'"),`nv',`mdegree',`mlevel')))
            mata: st_local("pdimension",strofreal(_ddid_sieve_cutoff(st_matrix("`MAP'"),`nv',`pdegree',`plevel')))
            local maxdim=max(`mdimension',`pdimension')
        }
        if "`categorical'"!="" {
            matrix `CATMAP'=r(category_levels)
            forvalues rr=1/`=rowsof(`CATMAP')' {
                local catrow
                forvalues cc=1/4 {
                    local entry : display %24.17g `CATMAP'[`rr',`cc']
                    if `cc'>1 local catrow `catrow',
                    local catrow `catrow' `entry'
                }
                if `rr'>1 local sieve_category_levels `sieve_category_levels' \
                local sieve_category_levels `sieve_category_levels' (`catrow')
            }
        }
        forvalues rr=1/`=rowsof(`MAP')' {
            local maprow
            forvalues cc=1/`=colsof(`MAP')' {
                if `cc'>1 local maprow `maprow',
                local maprow `maprow'`=`MAP'[`rr',`cc']'
            }
            if `rr'>1 local sieve_mapping `sieve_mapping' \
            local sieve_mapping `sieve_mapping' (`maprow')
        }
        local sieve_mmapping `sieve_mapping'
        local sieve_pmapping `sieve_mapping'
        local moments
        local pscore
        if `maxdim'>1 {
            forvalues jj=1/`=`maxdim'-1' {
                local col : word `jj' of `allbasis'
                if `jj'<`mdimension' local moments `moments' `col'
                if `jj'<`pdimension' local pscore `pscore' `col'
            }
        }
        // Different B-spline meshes span nested spaces, but their coordinate
        // columns are not prefixes. Generate the coarse nuisance separately.
        if "`basis'"=="bspline" & `mlevel'!=`plevel' {
            tempname coarseprefix COARSEMAP
            quietly _ddid_sieve `sieve' if `use', basis(bspline) structure(`structure') ///
                slevel(`=min(`mlevel',`plevel')') prefix(`coarseprefix') `boundopt'
            local coarsebasis `r(varlist)'
            local coarsedim=r(dimension)
            local sieve_N_terms=`sieve_N_terms'+r(N_terms)
            matrix `COARSEMAP'=r(mapping)
            local coarsemap
            forvalues rr=1/`=rowsof(`COARSEMAP')' {
                local maprow
                forvalues cc=1/`=colsof(`COARSEMAP')' {
                    if `cc'>1 local maprow `maprow',
                    local maprow `maprow'`=`COARSEMAP'[`rr',`cc']'
                }
                if `rr'>1 local coarsemap `coarsemap' \
                local coarsemap `coarsemap' (`maprow')
            }
            if `mlevel'<`plevel' {
                local moments `coarsebasis'
                local mdimension=`coarsedim'
                local sieve_mmapping `coarsemap'
            }
            else {
                local pscore `coarsebasis'
                local pdimension=`coarsedim'
                local sieve_pmapping `coarsemap'
            }
        }
        tempname SDESIGN
        mata: _ddid_sieve_diagnostics("`use'","`moments'","`pscore'","`SDESIGN'")
        forvalues rr=1/2 {
            local diagrow
            forvalues cc=1/4 {
                if `cc'>1 local diagrow `diagrow',
                local entry : display %24.17g `SDESIGN'[`rr',`cc']
                local diagrow `diagrow' `entry'
            }
            if `rr'>1 local sieve_design `sieve_design' \
            local sieve_design `sieve_design' (`diagrow')
        }
    }
    local keep `yy' `dd' `tt' `ii' `gg' `bb'
    foreach kind in moments pscore gvars {
        local copies
        foreach v of local `kind' {
            tempvar xx
            quietly gen double `xx'=`v' if `use'
            local copies `copies' `xx'
        }
        local copies_`kind' `copies'
        local keep `keep' `copies'
    }
    quietly keep if `use'
    quietly keep `keep'
    rename (`yy' `dd' `tt' `ii' `gg' `bb') (_ddid_y _ddid_d _ddid_t _ddid_id _ddid_g _ddid_bin)
    foreach kind in moments pscore gvars {
        local j=0
        local new
        foreach v of local copies_`kind' {
            local ++j
            local short=substr("`kind'",1,1)
            rename `v' _ddid_`short'`j'
            local new `new' _ddid_`short'`j'
        }
        local `kind' `new'
    }
    quietly sort _ddid_id _ddid_t
    if "`design'"=="panel" {
        isid _ddid_id _ddid_t
        foreach v in _ddid_d _ddid_g _ddid_bin `moments' `pscore' `gvars' {
            capture by _ddid_id: assert `v'==`v'[1]
            if _rc {
                di as error "Panel group, cohort, trimming bins, and covariate bases must be time invariant"
                exit 459
            }
        }
    }
    tempname cells
    quietly levelsof _ddid_t, local(times)
    if !`staggered' {
        local ntimes : word count `times'
        if `ntimes'!=2 {
            di as error "Two-period syntax requires exactly two time values; use cohort() for staggered adoption"
            exit 459
        }
        local b : word 1 of `times'
        local t : word 2 of `times'
        matrix `cells'=(1,`t',`b')
    }
    else if "`comparisons'"!="" {
        confirm matrix `comparisons'
        if colsof(`comparisons')!=3 exit 503
        matrix `cells'=`comparisons'
    }
    else {
        quietly levelsof _ddid_g if _ddid_g>0, local(cohorts)
        local any=0
        foreach g of local cohorts {
            local b=.
            foreach s of local times {
                if `s'<`g' local b=`s'
            }
            if `baseline'<. local b=`baseline'
            if `b'>=. continue
            foreach t of local times {
                if `t'>=`g' {
                    if !`any' matrix `cells'=(`g',`t',`b')
                    else matrix `cells'=`cells'\(`g',`t',`b')
                    local any=1
                }
            }
        }
        if !`any' {
            di as error "No eligible post-treatment cohort-time comparisons"
            exit 2000
        }
    }
    local k=rowsof(`cells')
    local celllist
    forvalues j=1/`k' {
        local g=`cells'[`j',1]
        local t=`cells'[`j',2]
        local b=`cells'[`j',3]
        if `staggered' {
            if `g'<=0 {
                di as error "Each comparison must name a positive treatment cohort; zero denotes never treated"
                exit 459
            }
            quietly count if _ddid_g==`g'
            if !r(N) {
                di as error "Comparison `j' names a cohort absent from the analysis sample"
                exit 459
            }
        }
        if (`staggered' & (`b'>=`g' | `t'<`g')) | `b'>=`t' | missing(`g',`t',`b') {
            di as error "Comparisons require baseline < cohort <= target time"
            exit 459
        }
        quietly count if _ddid_t==`b'
        if !r(N) exit 459
        quietly count if _ddid_t==`t'
        if !r(N) exit 459
        if "`design'"=="panel" {
            tempvar pairmember rows
            quietly gen byte `pairmember'=inlist(_ddid_t,`b',`t')
            if `staggered' {
                if "`controls'"=="never" quietly replace `pairmember'=`pairmember' & (_ddid_g==`g' | _ddid_g==0)
                else quietly replace `pairmember'=`pairmember' & (_ddid_g==`g' | _ddid_g==0 | _ddid_g>`t')
            }
            quietly bysort _ddid_id: egen long `rows'=total(`pairmember')
            quietly count if `pairmember' & `rows'!=2
            if r(N) {
                di as error "Comparison `j' contains incomplete panels before pilot selection"
                exit 459
            }
        }
        forvalues l=1/`=`j'-1' {
            if `cells'[`l',1]==`g' & `cells'[`l',2]==`t' {
                di as error "Each cohort-time pair must enter once"
                exit 459
            }
        }
        if `j'>1 local celllist `celllist' \ 
        local celllist `celllist' `g',`t',`b'
    }
    quietly set seed `seed'
    // Random independent pilot; only group/covariate bin counts enter its rule.
    tempfile base assignment
    quietly save "`base'"
    quietly bysort _ddid_id (_ddid_t): keep if _n==1
    quietly gen double _ddid_random=runiform()
    quietly gen double _ddid_pilotstratum=1
    if "`sampling'"=="fixedwave" quietly replace _ddid_pilotstratum=_ddid_t
    quietly sort _ddid_pilotstratum _ddid_random _ddid_id
    local npilot=0
    quietly gen byte _ddid_pilot=0
    if "`trimbin'"!="" {
        quietly by _ddid_pilotstratum: replace _ddid_pilot=(_n<=floor(`pilot'*_N))
        quietly count if _ddid_pilot
        local npilot=r(N)
    }
    quietly keep _ddid_id _ddid_pilot
    quietly save "`assignment'"
    quietly use "`base'", clear
    quietly merge m:1 _ddid_id using "`assignment'", assert(match) nogen
    quietly gen byte _ddid_any=0
    forvalues j=1/`k' {
        local g=`cells'[`j',1]
        local t=`cells'[`j',2]
        local b=`cells'[`j',3]
        tempvar eligible d cell total pp
        quietly gen byte `eligible'=inlist(_ddid_t,`b',`t')
        quietly gen byte `d'=_ddid_d
        if `staggered' {
            quietly replace `d'=(_ddid_g==`g')
            if "`controls'"=="never" quietly replace `eligible'=`eligible' & (_ddid_g==`g' | _ddid_g==0)
            else quietly replace `eligible'=`eligible' & (_ddid_g==`g' | _ddid_g==0 | _ddid_g>max(`g',`t'))
        }
        quietly gen byte _ddid_r`j'=`eligible'
        if "`trimbin'"!="" {
            if "`design'"=="panel" {
                quietly bysort _ddid_bin: egen double `total'=total(_ddid_pilot & `eligible' & _ddid_t==`b')
                quietly bysort _ddid_bin: egen double `pp'=total(_ddid_pilot & `eligible' & _ddid_t==`b' & `d'==1)
                quietly replace _ddid_r`j'=`eligible' & `total'>0 & (`pp'/`total'>=`trimcut') & (`pp'/`total'<=1-`trimcut')
            }
            else {
                quietly bysort _ddid_bin: egen double `total'=total(_ddid_pilot & `eligible')
                quietly replace _ddid_r`j'=`eligible' & `total'>0
                forvalues c=0/3 {
                    tempvar pc
                    quietly bysort _ddid_bin: egen double `pc'=total(_ddid_pilot & `eligible' & 2*`d'+(_ddid_t==`t')==`c')
                    quietly replace _ddid_r`j'=_ddid_r`j' & (`pc'/`total'>=`trimcut') & `total'>0
                }
            }
        }
        quietly replace _ddid_any=max(_ddid_any,_ddid_r`j')
    }
    if `staggered' quietly keep if !_ddid_pilot
    else quietly keep if !_ddid_pilot & _ddid_any
    quietly count
    if !r(N) {
        di as error "No main-sample observations remain under the fixed pilot rule"
        exit 2000
    }
    // Balance original folds independently of outcomes and retain copies in
    // the same fold in every nonparametric bootstrap draw.
    quietly sort _ddid_id _ddid_t
    quietly save "`base'", replace
    quietly bysort _ddid_id (_ddid_t): keep if _n==1
    quietly gen double _ddid_stratum=1
    if "`sampling'"=="fixedwave" quietly replace _ddid_stratum=_ddid_t
    quietly sort _ddid_stratum _ddid_id
    quietly by _ddid_stratum: gen long _ddid_order=_n
    quietly by _ddid_stratum: gen long _ddid_size=_N
    local before=_N
    if "`support'"=="" & (strpos(" `methods' "," flexible ") | strpos(" `methods' "," sieve_gaussian ")) quietly drop if _ddid_order>floor(_ddid_size/`folds')*`folds'
    local dropped=`before'-_N
    if _N<2*`folds' exit 2001
    if `fullsample' {
        // Zero is reserved for intentional full-sample estimation. A
        // comparison containing only one positive fold remains an error.
        quietly gen int _ddid_fold=0
    }
    else {
        quietly gen double _ddid_random=runiform()
        quietly sort _ddid_stratum _ddid_random _ddid_id
        quietly by _ddid_stratum: gen int _ddid_fold=mod(_n-1,`folds')+1
    }
    if "`support'"!="" quietly replace _ddid_fold=0
    quietly keep _ddid_id _ddid_fold
    quietly save "`assignment'", replace
    quietly use "`base'", clear
    quietly merge m:1 _ddid_id using "`assignment'", keep(match) nogen
    quietly sort _ddid_id _ddid_t
    // A new Stata process restarts its temporary-name counter. Never serialize
    // caller temporary variables into the immutable worker input dataset.
    quietly keep _ddid_*
    // An initial two-node grid fits the point-estimator distributions. Each
    // reported marginal CDF then supplies its own percentile endpoints.
    // Domain estimation never deletes observations or refits in each draw.
    local domainopts
    if "`grid'"!="" local domainopts `domainopts' grid(`grid')
    if "`yrange'"!="" local domainopts `domainopts' yrange(`yrange')
    if "`ypercentiles'"!="" local domainopts `domainopts' ypercentiles(`ypercentiles')
    local scoutopts
    if "`yrange'"!="" local scoutopts yrange(`yrange')
    else {
        if "`ypercentiles'"=="" local ypercentiles 2.5 97.5
        local scoutopts ypercentiles(`ypercentiles')
    }
    quietly _ddid_domain _ddid_y if _ddid_any, ngrid(2) `scoutopts'
    local gridlist `"`r(gridlist)'"'
    local yrule "`r(rule)'"
    local ypercentiles "`r(percentiles)'"
    foreach name in lower upper grid_lower grid_upper N_reference N_grid_requested N_grid_outside N_grid_retained {
        local y_`name' : display %21.17g r(`name')
        char _dta[ddid_y_`name'] "`y_`name''"
    }
    char _dta[ddid_y_rule] "`yrule'"
    char _dta[ddid_y_percentiles] "`ypercentiles'"
    char _dta[ddid_y_reference] "own_fitted_marginal_CDF"
    local crossfit=(!`fullsample' & "`support'"=="" & ///
        (strpos(" `methods' "," flexible ") | strpos(" `methods' "," sieve_gaussian ")))
    local nuisance_sample full_sample
    if `crossfit' local nuisance_sample crossfit
    char _dta[ddid_folds] "`folds'"
    char _dta[ddid_crossfit] "`crossfit'"
    char _dta[ddid_nuisance_sample] "`nuisance_sample'"
    foreach name in design methods varmethod moments pscore gvars aggregate controls vfloor pclip meanbound variancebound bandwidth staggered sampling vce reduction band outcome support qtgrid qrange finiteradius qttmethod densitybandwidth pair paircols pairband tolerance cdftolerance {
        char _dta[ddid_`name'] "``name''"
    }
    foreach name in sieve_vars sieve_continuous sieve_categorical sieve_transform sieve_mapping sieve_mmapping sieve_pmapping sieve_design sieve_category_levels sieve_N_input sieve_N_outside sieve_N_terms sieve_min_dimension sieve_max_dimension sieve_space sieve_dimension_rule sieve_mdegree sieve_pdegree sieve_mlevel sieve_plevel sieve_splineorder {
        char _dta[ddid_`name'] "``name''"
    }
    char _dta[ddid_sieve_basis] "`basis'"
    char _dta[ddid_sieve_structure] "`structure'"
    char _dta[ddid_sieve_bounds] "`sievebounds'"
    char _dta[ddid_sieve_mdimension] "`mdimension'"
    char _dta[ddid_sieve_pdimension] "`pdimension'"
    char _dta[ddid_grid] "`gridlist'"
    char _dta[ddid_cells] "`celllist'"
    char _dta[ddid_quantiles] "`quantiles'"
    char _dta[ddid_level] "`level'"
    char _dta[ddid_delta] "`delta'"
    char _dta[ddid_build] "0.8.1-20261130"
    char _dta[ddid_seed] "`seed'"
    char _dta[ddid_N_pilot] "`npilot'"
    char _dta[ddid_N_dropped] "`dropped'"
    char _dta[ddid_inputn] "`inputn'"
    _ddid_load
    tempname endpointmat numerical endpoint_numerical
    local endpoint_n=0
    if "`yrange'"=="" {
        quietly _ddid_estimate, endpoints(`ypercentiles')
        matrix `endpointmat'=r(domains)
        local endpoint_n=r(N_numerical)
        if `endpoint_n'>0 matrix `endpoint_numerical'=r(numerical)
        local finaldomainopts domains(`endpointmat') ypercentiles(`ypercentiles')
    }
    else local finaldomainopts yrange(`yrange')
    if "`grid'"!="" local finaldomainopts `finaldomainopts' grid(`grid')
    quietly _ddid_domain _ddid_y if _ddid_any, ngrid(`ngrid') `finaldomainopts'
    local gridlist `"`r(gridlist)'"'
    local yrule "`r(rule)'"
    foreach name in lower upper grid_lower grid_upper N_reference N_grid_requested N_grid_outside N_grid_retained {
        local y_`name' : display %21.17g r(`name')
        char _dta[ddid_y_`name'] "`y_`name''"
    }
    char _dta[ddid_y_rule] "`yrule'"
    char _dta[ddid_y_percentiles] "`ypercentiles'"
    if "`yrange'"!="" char _dta[ddid_y_reference] "user_fixed_common_interval"
    char _dta[ddid_grid] "`gridlist'"
    local ifopt
    if "`vce'"=="multiplier" & `reps'>0 local ifopt influence
    quietly _ddid_estimate, `ifopt'
    tempname C reports diagnostics selection gridmat IF ids groups draws scale
    matrix `C'=r(curves)
    matrix `reports'=r(reports)
    matrix `diagnostics'=r(diagnostics)
    matrix `selection'=r(sieve_selection)
    local n_numerical=r(N_numerical)
    if `n_numerical'>0 matrix `numerical'=r(numerical)
    if "`support'"!="" {
        tempname fcp
        capture matrix `fcp'=r(finite_cutpoints)
        if !_rc {
            local fclist
            forvalues kk=1/`=rowsof(`fcp')' {
                if `kk'>1 local fclist `fclist' \
                local fcv : display %24.17g `fcp'[`kk',1]
                local fclist `fclist' `fcv'
            }
            char _dta[ddid_finite_cutpoints] "`fclist'"
        }
        local fbad=r(finite_selectionfailed)
        char _dta[ddid_finite_selectionfailed] "`fbad'"
    }
    matrix `gridmat'=r(grid)
    local n=r(N)
    local a=r(A)
    if "`ifopt'"!="" {
        matrix `IF'=r(influence)
        matrix `ids'=r(unitid)
    }
    local numericalopts
    if `endpoint_n'>0 matrix `numerical'=nullmat(`numerical') \ `endpoint_numerical'
    if `n_numerical'+`endpoint_n'>0 local numericalopts numerical(`numerical')
    if "`yrange'"!="" {
        local yl : word 1 of `yrange' 
        local yu : word 2 of `yrange'
        mata: st_matrix("`endpointmat'",J(cols(st_matrix("`C'")),1,1)*(`yl',`yu'))
    }
    else {
        // Final domains use each globally corrected reported marginal CDF,
        // including any aggregated CDF. The scout representation only builds
        // the numerical grid; it does not define the final inference mask.
        mata: _ddid_distribution_grid_domains("`C'","`gridmat'","`endpointmat'",strtoreal(tokens("`ypercentiles'")):/100)
        mata: st_local("y_lower",strofreal(min(st_matrix("`endpointmat'")[,1]),"%21.17g")); st_local("y_upper",strofreal(max(st_matrix("`endpointmat'")[,2]),"%21.17g"))
        char _dta[ddid_y_lower] "`y_lower'"
        char _dta[ddid_y_upper] "`y_upper'"
        char _dta[ddid_y_reference] "own_corrected_marginal_CDF"
    }
    if rowsof(`endpointmat')!=colsof(`C') exit 503
    local domainlist
    forvalues j=1/`=rowsof(`endpointmat')' {
        local yl : display %21.17g `endpointmat'[`j',1]
        local yu : display %21.17g `endpointmat'[`j',2]
        if `j'>1 local domainlist `domainlist' \
        local domainlist `domainlist' `yl',`yu'
    }
    char _dta[ddid_domains] "`domainlist'"
    char _dta[ddid_nrow] "`=rowsof(`C')'"
    char _dta[ddid_ncol] "`=colsof(`C')'"
    tempfile canonical
    quietly save "`canonical'"
    local bootopts
    if "`statapath'"!="" local bootopts `bootopts' statapath(`"`statapath'"')
    if "`workdir'"!="" local bootopts `bootopts' workdir(`"`workdir'"')
    if "`ifopt'"!="" {
        local bootopts `bootopts' influence(`IF') curves(`C')
        if "`sampling'"=="fixedwave" {
            quietly sort _ddid_id
            mata: st_matrix("`groups'",st_data(.,"_ddid_t"))
            local bootopts `bootopts' groups(`groups')
        }
        quietly _ddid_jobmath
        local scalegroups
        if "`sampling'"=="fixedwave" local scalegroups `groups'
        mata: ddid_jobs_scale_if("`IF'","`scalegroups'",rows(st_matrix("`C'")),"`scale'")
    }
    local drawopts
    local jobdir
    if `reps'>0 {
        noisily _ddid_bootstrap, datafile(`"`canonical'"') reps(`reps') seed(`seed') workers(`workers') timeout(`timeout') `bootopts' `prepare'
        local jobdir `"`r(directory)'"'
        if "`prepare'"=="" {
            matrix `draws'=r(draws)
            local drawopts draws(`draws')
        }
    }
    quietly use "`canonical'", clear
    local scaleopts
    if "`ifopt'"!="" {
        matrix drop `IF'
        local scaleopts scale(`scale') ifcache(`"`jobdir'/influence.bin"')
    }
    _ddid_results, curves(`C') reports(`reports') diagnostics(`diagnostics') selection(`selection') grid(`gridmat') n(`n') a(`a') reps(`reps') workers(`workers') `drawopts' `numericalopts' `scaleopts'
    ereturn local jobdir `"`jobdir'"'
    ereturn scalar N_pilot=`npilot'
    ereturn scalar N_balance_dropped=`dropped'
    ereturn scalar N_input=`inputn'
    ereturn scalar prepared=("`prepare'"!="")
end


