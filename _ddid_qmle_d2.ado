*! Bailey 1.1 numerical patch -- analytic Gaussian quasi likelihood
program define _ddid_qmle_d2
    version 17.0
    args todo b lnf g negH
    tempvar mu lnsigma resid precision scorem scores
    tempname gm gs hmm hms hss
    mleval `mu' = `b', eq(1)
    mleval `lnsigma' = `b', eq(2)
    quietly generate double `resid'=$ML_y1-`mu' if $ML_samp
    quietly generate double `precision'=exp(-2*`lnsigma') if $ML_samp
    mlsum `lnf'=-.5*ln(2*_pi)-`lnsigma'-.5*`resid'^2*`precision'
    if (`todo'==0 | `lnf'>=.) exit
    quietly generate double `scorem'=`resid'*`precision' if $ML_samp
    quietly generate double `scores'=`resid'^2*`precision'-1 if $ML_samp
    $ML_ec mlvecsum `lnf' `gm'=`scorem', eq(1)
    $ML_ec mlvecsum `lnf' `gs'=`scores', eq(2)
    $ML_ec matrix `g'=(`gm',`gs')
    if (`todo'==1 | `lnf'>=.) exit
    mlmatsum `lnf' `hmm'=`precision', eq(1)
    mlmatsum `lnf' `hms'=2*`scorem', eq(1,2)
    mlmatsum `lnf' `hss'=2*`resid'^2*`precision', eq(2)
    matrix `negH'=(`hmm',`hms' \ `hms'',`hss')
end
