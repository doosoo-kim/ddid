*! ddid 0.8.1 30nov2026
program define _ddid_jobread, rclass
    version 17.0
    syntax, DIRectory(string) REP(integer) K(integer) SEED(integer) [FINITEFAIL]
    preserve
    capture noisily {
        quietly use `"`directory'/draw_`rep'.done.dta"', clear
        assert _N==1 & build=="0.8.1-20261130" & replicate==`rep' & draw_seed==`seed'
        local crc=result_crc[1]
        local bytes=result_bytes[1]
        local failure_code=0
        capture confirm variable failure_code
        if !_rc local failure_code=failure_code[1]
        assert `failure_code'==0
        quietly checksum `"`directory'/draw_`rep'.dta"'
        assert r(checksum)==`crc' & r(filelen)==`bytes'
        quietly use `"`directory'/draw_`rep'.dta"', clear
        assert _N==`k'
        if `failure_code'>0 assert missing(value)
        else assert !missing(value)
        tempname values
        quietly mkmat value, matrix(`values')
    }
    local rc=_rc
    restore
    if `rc' {
        display as error "Draw `rep' is incomplete, corrupt, or incompatible with this job."
        exit `rc'
    }
    return matrix values=`values'
    return scalar failure_code=`failure_code'
end

