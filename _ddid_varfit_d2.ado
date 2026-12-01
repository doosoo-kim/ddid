*! ddid 0.8.1 30nov2026 -- analytic residual-variance quasi likelihood
program define _ddid_varfit_d2
    version 17.0
    args todo b lnf g negH
    tempvar lnvar ratio score
    mleval `lnvar' = `b'
    quietly generate double `ratio'=$ML_y1*exp(-`lnvar') if $ML_samp
    mlsum `lnf'=-.5*(`lnvar'+`ratio')
    if (`todo'==0 | `lnf'>=.) exit
    quietly generate double `score'=.5*(`ratio'-1) if $ML_samp
    $ML_ec mlvecsum `lnf' `g'=`score'
    if (`todo'==1 | `lnf'>=.) exit
    mlmatsum `lnf' `negH'=.5*`ratio'
end
