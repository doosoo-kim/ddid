*! ddid 0.8.1 30nov2026
program define _ddid_bootstrap, rclass
    version 17.0
    syntax, DATAfile(string) REPS(integer) SEED(integer) ///
        [WORKers(integer 1) STATApath(string) WORKdir(string) TIMEout(integer 3600) ///
         PREPARE INFLUENCE(name) CURVES(name) GROUPS(name)]
    if `reps'<2 | `workers'<1 | `workers'>`reps' | `timeout'<1 error 198
    if `seed'<0 | `seed'>2147483646 error 198
    if "`influence'"=="" & ("`curves'"!="" | "`groups'"!="") error 198
    if "`influence'"!="" & "`curves'"=="" error 198
    confirm file `"`datafile'"'
    preserve
    quietly use `"`datafile'"', clear
    local h : char _dta[ddid_nrow]
    local m : char _dta[ddid_ncol]
    local design : char _dta[ddid_design]
    local sampling : char _dta[ddid_sampling]
    local band : char _dta[ddid_band]
    local support : char _dta[ddid_support]
    local declared_folds : char _dta[ddid_folds]
    local crossfit : char _dta[ddid_crossfit]
    local nuisance_sample : char _dta[ddid_nuisance_sample]
    if "`band'"=="" local band cdf
    restore
    if missing(real("`h'")) | missing(real("`m'")) {
        display as error "Prepared data need ddid_nrow and ddid_ncol characteristics."
        exit 198
    }
    if `h'<1 | `m'<1 | `h'!=floor(`h') | `m'!=floor(`m') error 198
    local vce bootstrap
    if "`influence'"!="" {
        local vce multiplier
        if rowsof(`curves')!=`h' | colsof(`curves')!=`m' error 503
    }
    if `"`workdir'"'=="" {
        tempfile jobtag
        local stem `"`jobtag'_ddid"'
        local suffix=0
        local made=0
        while !`made' & `suffix'<10000 {
            local ++suffix
            local directory `"`stem'_`suffix'"'
            capture mkdir `"`directory'"'
            if !_rc local made=1
        }
        if !`made' {
            di as error "Unable to create a unique temporary ddid job directory"
            exit 693
        }
    }
    else local directory `"`workdir'"'
    local directory : subinstr local directory "\" "/", all
    if substr(`"`directory'"',2,1)!=":" & substr(`"`directory'"',1,1)!="/" {
        local directory `"`c(pwd)'/`directory'"'
    }
    if `"`workdir'"'!="" {
        capture mkdir `"`directory'"'
        if _rc {
            display as error "workdir() must name a NEW directory whose parent exists."
            display as error "Use ddid_worker and ddid_collect to resume a prepared directory."
            exit 693
        }
    }
    mkdir `"`directory'/code"'
    copy `"`datafile'"' `"`directory'/input.dta"'
    // net install places public commands and underscore helpers in different
    // PLUS subdirectories. Resolve every runtime file through the ado path.
    local codefiles ddid.ado ddid_worker.ado ddid_collect.ado _ddid_launcher.ado ///
        _ddid_shape.mata _ddid_direct.mata _ddid_pair.ado _ddid_finite.mata _ddid_finite_fit.ado ///
        _ddid_finite_if.ado _ddid_finite_if.mata _ddid_finite_link.ado _ddid_finite_link.mata ///
        _ddid_bands.mata _ddid_bootstrap.ado _ddid_collect_post.ado ///
        _ddid_display.ado _ddid_domain.ado _ddid_distribution.mata _ddid_estimate.ado _ddid_fit.ado ///
        _ddid_if.ado _ddid_if.mata _ddid_infer.ado _ddid_infer_core.ado _ddid_jobguard.ado ///
        _ddid_jobmath.ado _ddid_jobmath.mata _ddid_jobread.ado ///
        _ddid_jobunlock.ado _ddid_load.ado _ddid_qmle_lf.ado ///
        _ddid_qmle.ado _ddid_qmle_d2.ado _ddid_stationarity.mata _ddid_varfit.ado _ddid_varfit_d2.ado _ddid_results.ado _ddid_stack.mata ///
        _ddid_sieve.ado _ddid_sieve.mata _ddid_select.ado ///
        _ddid_separation.ado _ddid_separation.mata
    foreach f of local codefiles {
        quietly findfile `f'
        copy `"`r(fn)'"' `"`directory'/code/`f'"'
    }
    quietly _ddid_launcher using `"`directory'/code/ddid_launch.ps1"'
    if "`influence'"!="" {
        quietly _ddid_jobmath
        mata: ddid_jobs_save_if(st_local("directory")+"/influence.bin",st_local("influence"),st_local("curves"),st_local("groups"))
    }
    preserve
    quietly clear
    quietly set obs 1
    generate str24 build="0.8.1-20261130"
    generate long reps=`reps'
    generate double seed=`seed'
    generate int workers=`workers'
    generate long nrow=`h'
    generate long ncol=`m'
    generate str12 vce="`vce'"
    generate str12 design="`design'"
    generate int folds=real("`declared_folds'")
    generate byte crossfit=real("`crossfit'")
    generate str12 nuisance_sample="`nuisance_sample'"
    generate str12 sampling="`sampling'"
    generate str12 band="`band'"
    // The old equality-grouping band allowed undefined refits to enter an
    // infinite-maximum calibration. That legacy band is no longer invoked.
    // A failed optional full-refit draw must be reported, never dropped.
    generate byte finite_fallback=0
    quietly save `"`directory'/settings.dta"'
    restore
    forvalues w=1/`workers' {
        tempname fh
        file open `fh' using `"`directory'/worker_`w'.do"', write text
        file write `fh' "version 17.0" _n "set more off" _n "capture set processors 1" _n
        file write `fh' `"adopath ++ "`directory'/code""' _n
        file write `fh' `"capture noisily ddid_worker using "`directory'", worker(`w')"' _n
        file write `fh' "local worker_rc = _rc" _n
        file write `fh' "exit " _char(96) "worker_rc" _char(39) ", clear STATA" _n
        file close `fh'
    }
    quietly _ddid_jobguard, directory(`"`directory'"') action(finalize)
    if "`prepare'"!="" {
        return local directory `"`directory'"'
        return scalar reps=`reps'
        return scalar workers=`workers'
        return local vce "`vce'"
        display as text `"Prepared `reps' `vce' draws in `directory'."'
        exit
    }
    if `workers'==1 {
        noisily ddid_worker using `"`directory'"', worker(1)
    }
    else {
        if "`c(os)'"!="Windows" {
            display as error "Automatic worker launch is available on Windows; this job has been prepared for manual sessions."
            display as error `"Run the worker_#.do files in `directory', then ddid_collect using that directory."'
            exit 198
        }
        if `"`statapath'"'=="" {
            local bindir `"`c(sysdir_stata)'"'
            foreach exe in StataMP-64.exe StataSE-64.exe StataBE-64.exe Stata-64.exe {
                if `"`statapath'"'=="" {
                    capture confirm file `"`bindir'`exe'"'
                    if !_rc local statapath `"`bindir'`exe'"'
                }
            }
        }
        capture confirm file `"`statapath'"'
        if _rc {
            display as error "Stata executable not found; specify statapath() or run the prepared workers manually."
            exit 601
        }
        shell powershell.exe -NoLogo -NoProfile -NonInteractive -ExecutionPolicy Bypass -File "`directory'/code/ddid_launch.ps1" -StataPath "`statapath'" -JobDir "`directory'" -Workers `workers' -TimeoutSeconds `timeout'
        capture confirm file `"`directory'/launch.done"'
        if _rc {
            display as error "Parallel launch failed or timed out; completed draws remain available."
            display as error `"Inspect launch.error.txt and worker logs in `directory'."'
            exit 498
        }
    }
    ddid_collect using `"`directory'"', raw
    return add
end
