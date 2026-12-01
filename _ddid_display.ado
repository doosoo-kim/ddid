*! ddid 0.8.1 30nov2026
program define _ddid_display
    version 17.0
    di as text _newline "Distributional difference-in-differences (ddid 0.8.1)"
    di as text "Design: " as result "`e(design)'" as text "     Methods: " as result "`e(methods)'"
    if strpos("`e(methods)'","sieve_gaussian") | strpos(" `e(methods)' "," flexible ") {
        if "`e(varmethod)'"=="rawmoment" di as text "SG/F conditional variance: " as result "rawmoment (legacy)"
        else di as text "SG/F conditional variance: " as result "residual (default)"
        if "`e(varmethod)'"=="residual" & "`e(support)'"!="" di as text "Known finite support: saturated within-cell residual and raw-moment variances coincide."
    }
    di as text "Analysis units: " as result %9.0g e(N) as text "     Reports: " as result %5.0g e(N_reports)
    di as text "Inference: " as result "`e(vce)'" as text "     Draws: " as result %6.0g e(reps) as text "     Workers: " as result %3.0f e(workers)
    di as text "QTT band: " as result "`e(bandmethod)'" as text "; reported CDFs are clipped to [0,1] and rearranged."
    di as text "QTT probability interval: [" as result e(q_lower) as text ", " as result e(q_upper) as text "]"
    if e(y_lower)<. & e(y_upper)<. {
        di as text "Envelope of CDF domains: [" as result %10.5g e(y_lower) as text ", " as result %10.5g e(y_upper) as text "] (" as result "`e(y_rule)'" as text ")"
        di as text "Evaluation-grid range: [" as result %10.5g e(y_grid_lower) as text ", " as result %10.5g e(y_grid_upper) as text "]"
        if "`e(y_percentiles)'"!="" di as text "Each CDF's fitted percentiles: " as result "`e(y_percentiles)'" as text "; fixed across resampling draws."
        di as text "CDF bands use the full computational grid; e(domains) governs quantile inversion."
        if e(y_N_grid_outside)>0 di as text "Requested grid nodes outside the cutoff interval omitted: " as result e(y_N_grid_outside)
    }
    if e(reps)>0 {
        di as text "Display CDF-family critical: " as result %9.5f e(critical) as text "  (" as result e(level) as text "% bands)"
        di as text "QTT critical values are separate by estimator/report: e(qtt_critical)."
    }
    if strpos("`e(methods)'","gaussian") di as text "Gaussian results concern the proxy unless the shape restriction holds."
    if "`e(sieve_vars)'"!="" {
        di as text "Automatic sieve: " as result "`e(sieve_basis)' / `e(sieve_structure)'" ///
            as text "; requested dimensions (including intercept): " as result e(sieve_mdimension) " / " e(sieve_pdimension)
        di as text "Transformation: " as result "`e(sieve_transform)'" as text "; variables: " as result "`e(sieve_vars)'"
        di as text "Requested space: " as result "`e(sieve_space)'" as text "; dimension rule: " as result "`e(sieve_dimension_rule)'"
        if "`e(sieve_dimension_rule)'"=="sample_size_heuristic" di as text "The sample-size rule is not cross-validation or an inference guarantee; inspect specification sensitivity."
        if inlist("`e(sieve_basis)'","spline","bspline") di as text "Spline order: " as result e(sieve_splineorder) as text "; complete levels (moments / propensity): " as result e(sieve_mlevel) " / " e(sieve_plevel)
        di as text "Input-basis diagnostics: e(sieve_design); fitted dimensions/reductions: e(sieve_selection)."
    }
    if "`e(sieve_categorical)'"!="" di as text "Categorical coding: " as result "`e(sieve_categorical)'" as text "; inspect e(sieve_category_levels)."
    tempname sels
    capture matrix `sels'=e(sieve_selection)
    if !_rc {
        mata: st_local("reduced",strofreal(sum(st_matrix("`sels'")[,7..9])))
        if `reduced'>0 di as text "Basis terms removed by rank/separation rules: " as result `reduced' as text "; inspect e(sieve_selection)."
        mata: st_local("lpfail",strofreal(sum(st_matrix("`sels'")[,14])))
        if `lpfail'>0 di as text "Some numerical separation checks failed; inspect lp_failures in e(sieve_selection)."
    }
    if e(sieve_N_outside)>0 & e(sieve_N_outside)<. di as text "Some input rows lie outside sievebounds(); basis extrapolation was used."
    if "`e(bandmethod)'"=="cdf" di as text "CDF inversion uses declared domains; ordinary-quantile limits remain open when unbracketed."
    if "`e(bandmethod)'"=="studentized" {
        di as text "Studentized QTT calibration: `e(qttmethod)'; maximum over the declared percentile grid."
        di as text "Zero scales or irregular crossings make studentized bands unavailable; inspect e(qtt_critical)."
    }
    if e(N_pilot)>0 & e(N_pilot)<. di as text "Independent pilot units: " as result e(N_pilot) as text "; target restricted to retained covariate bins."
    if "`e(nuisance_sample)'"=="crossfit" di as text "SG/F nuisance fitting: " as result e(folds) as text " balanced folds. G/L/KW use their full-sample fits."
    if "`e(nuisance_sample)'"=="full_sample" di as text "Nuisance fitting: full sample (no cross-fitting)."
    if e(N_balance_dropped)>0 & e(N_balance_dropped)<. di as text "Units removed to balance folds: " as result e(N_balance_dropped)
    if e(prepared)==1 di as text "Prepared job: " as result `"`e(jobdir)'"'
    if "`e(pair)'"!="" {
        di as text "Paired contrast: " as result "`e(pair)'" as text "; first QTT minus second, with common multipliers."
        di as text "Paired results: e(pair_qtt), e(pair_qtt_grid), e(pair_cdf), e(pair_status)."
    }
    tempname q
    matrix `q'=e(qtt)
    local rows=rowsof(`q')
    if `rows'<=25 matlist `q', format(%10.4f) names(columns)
    else di as text "Results stored in e(qtt), e(qtt_l), e(qtt_u); report definitions in e(reports)."
    di as text "CDFs: e(cdf); bands: e(cdf_l), e(cdf_u); quantile validity: e(qvalid)."
    tempname tr dg
    matrix `tr'=e(qtruncated)
    matrix `dg'=e(diagnostics)
    mata: st_local("truncated",strofreal(sum(abs(st_matrix("`tr'")[,3..cols(st_matrix("`tr'"))]))))
    mata: st_local("clipped",strofreal(sum(st_matrix("`dg'"))))
    if `truncated'>0 & "`e(support)'"=="" di as text "Some point quantiles reach inference-domain boundaries; inspect e(qtruncated), yrange(), and ypercentiles()."
    if `clipped'>0 di as text "Some fitted quantities reached numerical bounds; inspect e(diagnostics)."
    if e(reps)>0 & e(reps)<199 di as text "Few resampling draws: increase reps() for final inference."
    if e(emptybands)>0 & e(emptybands)<. di as error "Some CDF shape intersections are empty; associated bands are missing."
    if e(reps)>0 {
        tempname status li ui
        matrix `status'=e(cdf_scale_status)
        mata: st_local("fallback",strofreal(sum(st_matrix("`status'")[,3..cols(st_matrix("`status'"))]:==1)))
        mata: st_local("degenerate",strofreal(sum(st_matrix("`status'")[,3..cols(st_matrix("`status'"))]:==2)))
        if `degenerate'>0 di as text "Coordinates with no resampling variation use [0,1] before clipping and rearrangement: " as result `degenerate'
        matrix `li'=e(qtt_linf)
        matrix `ui'=e(qtt_uinf)
        mata: st_local("boundary",strofreal(sum((st_matrix("`li'")[,3..cols(st_matrix("`li'"))]:==1):|(st_matrix("`ui'")[,3..cols(st_matrix("`ui'"))]:==1))))
        if `boundary'>0 di as text "Some QTT limits are open at domain boundaries; inspect e(qtt_linf)/e(qtt_uinf)."
        if "`e(bandmethod)'"=="cdf" di as text "Open limits are stored as missing values with explicit infinity flags; do not replace them with endpoints."
        if "`e(bandmethod)'"=="studentized" di as text "Check outcome-grid and percentile-grid refinement before substantive inference."
    }
end
