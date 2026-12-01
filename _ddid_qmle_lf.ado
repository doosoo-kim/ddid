*! ddid 0.8.1 30nov2026 -- Gaussian quasi likelihood evaluator
program define _ddid_qmle_lf
    version 17.0
    args lnf mu lnsigma
    quietly replace `lnf' = -0.5*ln(2*_pi) - `lnsigma' ///
        - 0.5*(($ML_y1-`mu')*exp(-`lnsigma'))^2
end
