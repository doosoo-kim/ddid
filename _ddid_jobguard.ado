*! ddid 0.8.1 30nov2026
program define _ddid_jobguard, rclass
    version 17.0
    syntax, DIRectory(string) ACTion(string) [NOCODE]
    if !inlist("`action'","finalize","verify","unlocked") error 198
    if "`action'"=="unlocked" {
        local locks : dir `"`directory'"' dirs "worker_*.lock"
        if `"`locks'"'!="" {
            display as error "A ddid worker is active or its lock remains after interruption."
            display as error "Only remove a stale lock after confirming that its Stata process has stopped."
            exit 603
        }
        exit
    }
    if "`action'"=="finalize" {
        confirm file `"`directory'/input.dta"'
        confirm file `"`directory'/settings.dta"'
        local codefiles : dir `"`directory'/code"' files "*"
        local files input.dta settings.dta
        capture confirm file `"`directory'/influence.bin"'
        if !_rc local files `files' influence.bin
        foreach f of local codefiles {
            local files `files' code/`f'
        }
        tempname ph
        postfile `ph' str244 relative_path double(checksum file_bytes) using `"`directory'/manifest.dta"'
        foreach f of local files {
            quietly checksum `"`directory'/`f'"'
            post `ph' ("`f'") (r(checksum)) (r(filelen))
        }
        postclose `ph'
        quietly checksum `"`directory'/manifest.dta"'
        local crc=r(checksum)
        local bytes=r(filelen)
        preserve
        quietly clear
        quietly set obs 1
        generate str24 build="0.8.1-20261130"
        generate double manifest_crc=`crc'
        generate double manifest_bytes=`bytes'
        quietly save `"`directory'/READY.dta"'
        restore
        exit
    }
    confirm file `"`directory'/READY.dta"'
    confirm file `"`directory'/manifest.dta"'
    preserve
    capture noisily {
        quietly use `"`directory'/READY.dta"', clear
        assert _N==1 & build=="0.8.1-20261130"
        local crc=manifest_crc[1]
        local bytes=manifest_bytes[1]
        quietly checksum `"`directory'/manifest.dta"'
        assert r(checksum)==`crc' & r(filelen)==`bytes'
        quietly use `"`directory'/manifest.dta"', clear
        isid relative_path
        assert _N>=3
        quietly count if relative_path=="input.dta"
        assert r(N)==1
        quietly count if relative_path=="settings.dta"
        assert r(N)==1
        forvalues i=1/`=_N' {
            local f=relative_path[`i']
            local crc=checksum[`i']
            local bytes=file_bytes[`i']
            quietly checksum `"`directory'/`f'"'
            assert r(checksum)==`crc' & r(filelen)==`bytes'
            // The PowerShell launcher is generated from the versioned ado
            // template; net install does not install .ps1 files. Its frozen
            // bytes are still verified against this job's manifest above.
            if substr("`f'",1,5)=="code/" & "`f'"!="code/ddid_launch.ps1" & "`nocode'"=="" {
                local short=substr("`f'",6,.)
                quietly findfile `short'
                quietly checksum `"`r(fn)'"'
                assert r(checksum)==`crc' & r(filelen)==`bytes'
            }
        }
    }
    local rc=_rc
    restore
    if `rc' {
        display as error "Prepared ddid inputs or installed code differ from this frozen job."
        display as error "Use the job's code folder in a fresh Stata session; do not edit prepared inputs."
        exit `rc'
    }
end

