{smcl}
{* *! version 0.8.1-20261130 30nov2026}{...}
{vieweralsosee "ddid_worker" "help ddid_worker"}{...}
{vieweralsosee "ddid_collect" "help ddid_collect"}{...}
{title:Title}

{p 4 4 2}
{bf:ddid} {hline 2} Distributional difference-in-differences, Gaussian imputation,
and standardized DDID. Version 0.8.1. Requires Stata 17 or later.

{title:Syntax}

{p 8 12 2}
{cmd:ddid} {it:outcome group time} [{it:covariates}] {ifin}, [{it:options}]

{p 8 12 2}
{cmd:ddid} {it:outcome} [{it:covariates}] {ifin},
{cmd:group(}{it:group}{cmd:)} {cmd:time(}{it:time}{cmd:)} [{it:options}]

{p 8 12 2}
{cmd:ddid} {it:outcome} [{it:covariates}] {ifin},
{cmd:cohort(}{it:first_treated}{cmd:)} {cmd:time(}{it:time}{cmd:)} [{it:options}]

{p 8 12 2}{cmd:ddid}

{p 4 4 2}
Two-period group must be coded 0/1. Time may contain any two numeric dates;
the earlier date is the baseline. Without {cmd:id()}, observations are repeated
cross sections. With {cmd:id()}, data are long panels; group, cohort, bins,
and covariates must be time invariant. A replay without arguments displays results.
Factor-variable expressions are expanded before estimation. No weights are supported.

{synoptset 28 tabbed}{...}
{synopthdr:option}
{synoptline}
{syntab:Estimation}
{synopt:{cmd:method(}{it:name}{cmd:)}}{cmd:gaussian} (default), {cmd:kw}, {cmd:sieve_gaussian}, {cmd:flexible_link}, {cmd:flexible}, {cmd:both}, {cmd:all}, or {cmd:finite_all}; also a space-separated subset of distinct names{p_end}
{synopt:{cmd:id(}{it:varname}{cmd:)}}panel identifier; omitted for repeated cross sections{p_end}
{synopt:{cmd:moments(}{it:varlist}{cmd:)}}SG/F basis for means and log variances (raw second moments for legacy rawmoment); default positional covariates{p_end}
{synopt:{cmd:varmethod(}{it:name}{cmd:)}}{cmd:residual} (SG/F default) or legacy {cmd:rawmoment}; variance fit for SG/F{p_end}
{synopt:{cmd:pscore(}{it:varlist}{cmd:)}}logit/multinomial-logit basis; default positional covariates{p_end}
{synopt:{cmd:gvars(}{it:varlist}{cmd:)}}Gaussian moment basis; default positional covariates{p_end}
{synopt:{cmd:folds(}{it:#}{cmd:)}}regular SG/F folds; default 2; 1 means full-sample fitting{p_end}
{synopt:{cmd:nocrossfit}}full-sample SG/F fitting, equivalent to {cmd:folds(1)}{p_end}
{syntab:Automatic sieves and fitting reductions}
{synopt:{cmd:sieve(}{it:varlist}{cmd:)}}continuous numeric covariates for automatic bases{p_end}
{synopt:{cmd:categorical(}{it:varlist}{cmd:)}}categorical numeric covariates; automatic indicators and tensor interactions{p_end}
{synopt:{cmd:basis(}{it:name}{cmd:)}}{cmd:polynomial} (default), linear {cmd:spline}, or fixed-order {cmd:bspline}; requires {cmd:sieve()} or {cmd:categorical()}{p_end}
{synopt:{cmd:structure(}{it:name}{cmd:)}}{cmd:tensor} (default, includes products) or {cmd:additive}{p_end}
{synopt:{cmd:mdimension(}{it:#}{cmd:)}}total requested moment dimension, including intercept{p_end}
{synopt:{cmd:pdimension(}{it:#}{cmd:)}}total requested propensity dimension, including intercept{p_end}
{synopt:{cmd:mdegree(}{it:#}{cmd:)} {cmd:pdegree(}{it:#}{cmd:)}}complete polynomial degrees; specify both, possibly different; derives total dimensions{p_end}
{synopt:{cmd:mlevel(}{it:#}{cmd:)} {cmd:plevel(}{it:#}{cmd:)}}complete spline meshes with 2^level intervals per covariate; specify both, possibly different{p_end}
{synopt:{cmd:splineorder(}{it:#}{cmd:)}}B-spline order (degree+1), default 4 (cubic); applies to {cmd:basis(bspline)}{p_end}
{synopt:{cmd:sievebounds(}{it:numlist}{cmd:)}}fixed pair per continuous variable; required for continuous splines{p_end}
{synopt:{cmd:reduction(}{it:name}{cmd:)}}{cmd:none}, {cmd:rank}, or {cmd:separation}; defaults described below{p_end}
{syntab:Bands and paired comparisons}
{synopt:{cmd:band(}{it:name}{cmd:)}}{cmd:cdf} (default) or continuous {cmd:studentized}; known support also uses {cmd:cdf}{p_end}
{synopt:{cmd:qttmethod(}{it:name}{cmd:)}}{cmd:auto} (default), {cmd:direct}, or {cmd:indirect}; continuous studentized calibration{p_end}
{synopt:{cmd:pair(}{it:method_a method_b}{cmd:)}}paired first-minus-second contrast of two requested estimators, separately per report{p_end}
{synopt:{cmd:pairband(}{it:name}{cmd:)}}{cmd:cdf} or {cmd:studentized}; defaults to {cmd:band()} for the paired QTT{p_end}
{synopt:{cmd:tolerance(}{it:#}{cmd:)}}positive QTT agreement margin in outcome units; requires {cmd:pair()}{p_end}
{synopt:{cmd:cdftolerance(}{it:#}{cmd:)}}positive CDF agreement margin in probability units; requires {cmd:pair()}{p_end}
{synopt:{cmd:outcome(}{it:name}{cmd:)}}{cmd:continuous}, {cmd:discrete}, or {cmd:unspecified} (default){p_end}
{synopt:{cmd:support(}{it:numlist}{cmd:)}}complete known common finite outcome grid; zero masses allowed{p_end}
{synopt:{cmd:qtgrid(}{it:numlist}{cmd:)}}direct-QTT calibration mesh; default 201 nodes spanning the QTT probability interval{p_end}
{synopt:{cmd:finiteradius(}{it:#}{cmd:)}}F cutpoint separation in outcome units; default .05*minimum_support_gap*N^(-1/3){p_end}
{syntab:Grid and inference}
{synopt:{cmd:grid(}{it:numlist}{cmd:)}}point-CDF thresholds; declared domain endpoints are included automatically{p_end}
{synopt:{cmd:ngrid(}{it:#}{cmd:)}}101 regular nodes over the domain envelope, plus fitted endpoints{p_end}
{synopt:{cmd:ypercentiles(}{it:lo hi}{cmd:)}}each fitted CDF's own percentiles; default {cmd:2.5 97.5}, with 0<lo<hi<100{p_end}
{synopt:{cmd:yrange(}{it:lo hi}{cmd:)}}fixed finite inference endpoints; mutually exclusive with {cmd:ypercentiles()}{p_end}
{synopt:{cmd:qrange(}{it:lo hi}{cmd:)}}QTT probability interval; default {cmd:.05 .95}{p_end}
{synopt:{cmd:quantiles(}{it:numlist}{cmd:)}}reported probabilities; default {cmd:.05 .25 .5 .75 .95}{p_end}
{synopt:{cmd:vce(}{it:name}{cmd:)}}{cmd:multiplier} (default, complete influence function) or {cmd:bootstrap} (full refit){p_end}
{synopt:{cmd:bandwidth(}{it:#}{cmd:)}}flexible multiplier kernel half-width in outcome units; 0 selects .9*min(SD,IQR/1.349)*N^(-1/5), with positive-SD fallback{p_end}
{synopt:{cmd:densitybandwidth(}{it:#}{cmd:)}}0 selects the automatic marginal-density bandwidth (default); positive override for direct QTT, distinct from {cmd:bandwidth()}{p_end}
{synopt:{cmd:reps(}{it:#}{cmd:)}}999 by default; 0 gives point estimation; 1 is invalid{p_end}
{synopt:{cmd:level(}{it:#}{cmd:)}}nominal simultaneous confidence level{p_end}
{synopt:{cmd:seed(}{it:#}{cmd:)}}default 20261108; calling session RNG state restored{p_end}
{synopt:{cmd:sampling(}{it:name}{cmd:)}}{cmd:pooled} (default) or RCS-only {cmd:fixedwave}{p_end}
{synopt:{cmd:delta(}{it:#}{cmd:)}}supplied Gaussian approximation-error bound; default 0{p_end}
{syntab:Parallel sessions}
{synopt:{cmd:workers(}{it:#}{cmd:)}}resampling worker partitions; default 1{p_end}
{synopt:{cmd:statapath(}{it:path}{cmd:)}}Windows Stata executable; otherwise auto-detected{p_end}
{synopt:{cmd:workdir(}{it:path}{cmd:)}}new job directory; default unique temporary directory{p_end}
{synopt:{cmd:timeout(}{it:#}{cmd:)}}automatic worker launch limit in seconds; default 3600{p_end}
{synopt:{cmd:prepare}}prepare manual worker job; requires new {cmd:workdir()} and {cmd:reps()>1}{p_end}
{syntab:Staggered adoption}
{synopt:{cmd:cohort(}{it:varname}{cmd:)}}first-treated numeric date, 0 for never treated{p_end}
{synopt:{cmd:time(}{it:varname}{cmd:)}}calendar date on same scale as cohort{p_end}
{synopt:{cmd:controls(}{it:name}{cmd:)}}{cmd:notyet} (default) or {cmd:never}{p_end}
{synopt:{cmd:aggregate(}{it:name}{cmd:)}}{cmd:overall}, {cmd:event}, {cmd:cohort}, {cmd:calendar}, or {cmd:none}{p_end}
{synopt:{cmd:baseline(}{it:#}{cmd:)}}common baseline override; default latest observed date before adoption{p_end}
{synopt:{cmd:comparisons(}{it:matrix}{cmd:)}}explicit rows (cohort, target date, baseline date){p_end}
{syntab:Trimming and numerical bounds}
{synopt:{cmd:trimbin(}{it:varname}{cmd:)}}prespecified covariate bins; activates independent-pilot trimming{p_end}
{synopt:{cmd:pilot(}{it:#}{cmd:)}}pilot fraction; default .2{p_end}
{synopt:{cmd:trimcut(}{it:#}{cmd:)}}pilot probability cutoff; default .05{p_end}
{synopt:{cmd:vfloor(}{it:#}{cmd:)}}positive variance floor; default .000001{p_end}
{synopt:{cmd:pclip(}{it:#}{cmd:)}}probability clipping bound; default .000001{p_end}
{synopt:{cmd:meanbound(}{it:#}{cmd:)}}absolute mean bound; default 100000000{p_end}
{synopt:{cmd:variancebound(}{it:#}{cmd:)}}upper variance bound; default 1000000000000{p_end}
{synoptline}

{title:Complete sieve spaces and legacy dimensions}

{p 4 4 2}
{cmd:mdegree() pdegree()} with {cmd:basis(polynomial)} constructs complete
graded polynomial spaces. {cmd:structure(tensor)} includes all products up to
the declared total degree, counting each active categorical block as degree
one. Categories use fixed nonreference indicators, never powers of codes.
Three continuous variables and a four-level category give 7 terms at degree
one and 22 at degree two. {cmd:structure(additive)} contains univariate
polynomials and categorical main effects only.

{p 4 4 2}
{cmd:basis(bspline)} requires {cmd:mlevel() plevel()} and fixed
{cmd:sievebounds()}. Level L has 2^L equal intervals; order r has degree r-1
and 2^L+r-1 full univariate B-spline functions. One is omitted because fits
include an intercept. For p continuous variables and category level counts
c_j, the complete tensor dimension is (2^L+r-1)^p times the product of c_j;
the additive dimension is 1+p(2^L+r-2)+sum_j(c_j-1). Different moment and
propensity levels generate separate columns. B-spline observations outside
the fixed bounds cause an error. Orders 1-10 are supported; with continuous
covariates, order 1/level 0 is rejected as a constant-only space.

{p 4 4 2}
{cmd:basis(spline)} retains the nested linear term and dyadic hinges.
Level options build complete spaces equivalent to order-two B-splines.
Without degree/level options, {cmd:mdimension() pdimension()} retain the
existing ordered prefixes. Default dimension remains
max(main-effect dimension,2+floor(N_input_units^.28)), with a finite-category
cap where relevant. This is a sample-size rule, not cross-validation or an
inference guarantee. An arbitrary prefix need not be a complete degree/mesh.

{p 4 4 2}
Complete degree/level options cannot be mixed with dimension limits. Their
default is {cmd:reduction(none)}. Legacy automatic prefixes retain
{cmd:reduction(separation)}; explicit bases retain {cmd:reduction(none)}.
Explicitly allowing reduction may leave an incomplete space; requested and
used dimensions and reduction reasons are reported in {cmd:e(sieve_selection)}.
Complete requested spaces over 10,000 terms are rejected before allocation.

{p 4 4 2}
Polynomial coordinates need not be orthonormal. Unpenalized fits and their
full influence functions depend on the span, not its nonsingular coordinate
representation. Fixed-order spline approximation is limited by that order;
additive spaces require corresponding nuisance structure. No sample-size
heuristic verifies the approximation bias, normalized population envelope,
Gram or influence-loading assumptions in the companion draft. Choose the
space in advance or on an independent pilot/design sample and freeze it.
Same-sample tuning requires additional selection justification.

{p 4 4 2}
Inspect {cmd:e(sieve_space)}, {cmd:e(sieve_dimension_rule)},
{cmd:e(sieve_mmapping)}, {cmd:e(sieve_pmapping)}, degrees/levels/order and
{cmd:e(sieve_bounds)}. {cmd:e(sieve_design)} reports input row count, requested
dimension, empirical Gram rank and maximum empirical normalized row norm
for each nuisance. This norm is descriptive, not a population supremum bound;
full-input rank does not ensure source/fold rank. Prepared workers use frozen
basis columns and category coding. See {cmd:docs/sieve_specification.txt}.

{title:Estimators and shape restrictions}

{p 4 4 2}
All reported CDF point estimates and CDF-band endpoints are clipped to [0,1]
and increasingly rearranged, following Chernozhukov, Fernandez-Val, Melly,
and Wuthrich (2020), Algorithm 1 and Appendix A. This is sorting, not a
cumulative-maximum correction. Raw estimates and paired resampling draws
remain available as {cmd:e(curves)} and {cmd:e(draws)}; {cmd:e(b)} also stores
the shaped coordinates. Studentized CDF calibration uses these raw draws.
The old raw comparison table {cmd:e(comparison)} is deprecated;
use {cmd:pair()} for the current shaped paired comparisons.

{p 4 4 2}
{cmd:gaussian} (G) fits parametric untreated means and log standard deviations
by Gaussian QMLE, then averages imputed Gaussian CDFs over treated covariates.
{cmd:sieve_gaussian} (SG) uses series moments, cross-fitted by default, retaining
Gaussian shape and using no propensity fit. Its variance fit is selected by
{cmd:varmethod()}.
Both target Gaussian proxies unless the additional causal-target assumptions hold.

{p 4 4 2}
{cmd:flexible_link} (L) uses G's moment specification and the empirical
standardized residual CDF of untreated post-period observations. The common
post-period standardized-law restriction is substantive. {cmd:flexible} (F)
combines the three standardized empirical source distributions with DDID signs
and estimated propensity weights, using series moments (cross-fitted by default). It maintains
standardized distributional trends. {cmd:kw} is the original raw-outcome
Kim-Wooldridge DDID estimator and remains available as a comparison.
{cmd:all} requests G, SG, L, F; {cmd:both} requests G and F;
{cmd:finite_all} requests L and F. It does not designate another band method.

{title:Conditional-variance estimation for SG and F}

{p 4 4 2}
{cmd:varmethod(residual)} is the default whenever SG or F is requested, including
{cmd:method(all)}, {cmd:method(both)} and {cmd:method(finite_all)}.
It first fits the mean by least squares. On those SAME
training observations it computes squared residuals R=(Y-mhat(X))^2 and fits
v(X)=exp(B(X)'gamma) by minimizing sum[log(v)+R/v]. The {cmd:moments()} basis
is used for both the mean and log variance. A finite numerically accepted fit gives
positive variance predictions. This quasi-likelihood requires an appropriate
variance model, not normally distributed outcomes. It does not regress log(R),
does not add a constant to residuals, and does not introduce inner sample splits.
By default outer whole-panel folds separate nuisance fitting from DDID evaluation.
With {cmd:nocrossfit}, all eligible source observations enter both fitting
stages and the corresponding evaluation averages.

{title:Optional full-sample fitting}

{pstd}
{cmd:nocrossfit} and {cmd:folds(1)} are equivalent. They disable splitting for
regular SG/F, preserve all observations otherwise eligible under the declared
sample rules, and eliminate fold-balancing deletions. The unchanged default
is {cmd:folds(2)}. Combining {cmd:nocrossfit} with more than one fold is an error.
The command never changes to full-sample estimation automatically after a
cross-fitting failure. Small cells, rank deficiency, and separation can still
prevent a full-sample fit.

{pstd}
The full influence function includes nuisance estimation and same-observation
covariance with evaluation; multiplier draws do not refit the nuisance models.
Gaussian, Flexible Link, KW and the separate finite-support L/F path already
use full-sample fits. In joint reports their estimates can change if removing
fold balancing restores observations to the shared estimation sample.

{pstd}
The companion paper covers fixed full-sample working specifications, including
misspecified score roots, about their shaped population working targets.
The general growing-sieve result uses its stated cross-fitting conditions.
Growing unsplit sieves require additional same-sample remainder and feasible-
influence arguments. Selecting {cmd:nocrossfit} does not verify them.
See {cmd:docs/fullsample_estimation.txt}.

{p 4 4 2}
An explicit {cmd:varmethod(residual)} requires SG or F among the requested
methods. Omitting the option on a G/L/KW-only call retains its existing fit.
The variance option leaves G and L fitting unchanged. The saturated finite-support F estimator is unchanged
because its within-cell residual and raw-moment variance formulas coincide.
Undefined residual variation, nonfinite predictions and failed numerical
verification are reported as failures. A zero optimizer flag is evaluated
using the independent numerical checks below.
Existing {cmd:vfloor()} and {cmd:variancebound()} diagnostics remain relevant.
The optimizer uses analytic derivatives and checks the normalized numerical
score; {cmd:docs/variance_option.txt} gives the tolerance and fitting details.

{p 4 4 2}
The default {cmd:vce(multiplier)} includes both the mean and variance estimating
equations, their cross derivative, F's propensity, and the empirical distribution
contributions. It fits the nuisances once. It does not apply raw-second-moment
formulas to the residual estimator. {cmd:varmethod(rawmoment)} remains an explicit
legacy option for replication and may predict negative variances. A failed
residual fit is never silently replaced by rawmoment. Prepared jobs freeze
their original code; use a new directory for this release.

{p 4 4 2}
For a point-only check on prepared data:
{cmd:ddid y x1 x2, group(d) time(t) id(id) method(all) reduction(none) reps(0)}.
See {cmd:docs/variance_option.txt} for references.

{title:Numerical convergence checks}

{p 4 4 2}
Gaussian and Flexible Link share the Gaussian quasi-likelihood routine.
SG and Fully Flexible with {cmd:varmethod(residual)} use the positive
residual-variance quasi-likelihood. Both retain their original optimization
sequence and normalized mean-score tolerance, {cmd:1e-4/ntrain^0.6}.

{p 4 4 2}
A nonzero optimizer return code is rejected. If the optimizer returns
normally but {cmd:e(converged)} is zero, the returned fit must independently
pass sample, rank and finite-value checks and the existing score tolerance.
The observed negative Hessian of the mean log likelihood is then recomputed
from the fitted data. It must satisfy {cmd:lambda_min > 1e-10*lambda_max},
with positive eigenvalues, and the norm of the Newton step must not exceed
the score tolerance. These computations use the same normalized coordinates
as the score check. A failed check remains a fitting failure.

{p 4 4 2}
The optimizer flag is never changed from zero to one. Numerical acceptance
and verification are reported separately. This check supports a numerically
stationary local solution; it does not establish a global Gaussian maximum
or the population regularity needed for inference. Propensity-score logit
and multinomial-logit convergence and separation checks are unchanged.
See {help maximize} for Stata's optimizer stopping criteria.

{p 4 4 2}
{cmd:e(numerical_diagnostics)} contains one row per likelihood fit when such
fits occur. Its columns are comparison, method, phase, fold, cell, likelihood,
N, optimizer_flag, iterations, accepted, verified, score_norm, score_tol,
min_curvature, max_curvature, and newton_step. Method codes are 1=Gaussian,
2=Fully Flexible, 3=KW, 4=Sieve Gaussian, and 5=Flexible Link. Phase codes are
1=curve estimation, 2=influence-function estimation, and 3=endpoint estimation.
Likelihood codes are 1=Gaussian and 2=residual variance. Fold zero and cell
minus one denote a pooled Gaussian fit. Cells 0, 1, and 2 denote observed
source cells 00, 01, and 10. Curvature and Newton-step entries are missing
when the optimizer flag is one because these extra checks are not needed.

{p 4 4 2}
{cmd:e(N_numerical)} counts the recorded likelihood fits.
{cmd:e(N_numerical_verified)} counts individual fits accepted after a zero
optimizer flag. It includes separate endpoint and influence refits when
performed and is not a count of unique models or bootstrap draws. No new
estimator or fourth inference method is introduced. These are diagnostics for
the original-data fits performed by the current command, not totals across
bootstrap draws. Collection refits curves on the frozen domains and does not
repeat endpoint selection; its diagnostics reflect those refits.

{p 4 4 2}
Install this release for new analyses. Prepared jobs contain frozen source
copies and are not updated by installation. Preserve ongoing jobs and use
their original worker code; do not replace files inside their code directory.

{title:Bands, targets and paired comparisons}

{p 4 4 2}
The main procedure is {cmd:vce(multiplier)}: one standard-normal multiplier
per independent panel acts on its complete centered influence, including all
estimated first stages, both dates, thresholds and methods. Nuisances are
fitted once. Shared multipliers retain covariance; separate bands do not
jointly cover every estimator or report at the stated level.

{p 4 4 2}
With correct moments G/SG generally target Gaussian mixtures. With fixed
misspecified working regressions, inference concerns their shaped population
score-root predictions. Causal coverage requires the corresponding identifying
and approximation conditions. {cmd:delta()} is a supplied Gaussian CDF bias
allowance, not a data-driven test of Gaussianity.

{p 4 4 2}
{cmd:band(cdf)} calibrates the factual/counterfactual CDF pair jointly on the
full computational outcome grid. It clips and rearranges point estimates
and band endpoints on that grid, then left-inverts
and differences opposite limits. Endpoint shaping is distinct from imposing
that a signed working target is itself a CDF. The method accommodates jumps
under valid CDF inference. It can be conservative for QTTs. Unknown zero-scale
coordinates are not declared known. Analytic influence scales avoid Monte
Carlo noise in CDF standard errors; no scale floor establishes regularity.

{p 4 4 2}
{cmd:band(studentized)} requires {cmd:outcome(continuous)}.
{cmd:qttmethod(direct)} linearizes the two quantiles using their estimated
marginal slopes and the complete centered influences. {cmd:qttmethod(indirect)}
clips, rearranges and linearly inverts CDF draws, centers QTT draws at the point
estimate and studentizes by their standard deviations. Both require regular
interior quantile crossings, positive continuous marginal slopes, feasible
influences, nondegenerate QTT scales and the relevant shaped-target conditions.
Positive computed standard errors are not a test of these assumptions.

{p 4 4 2}
{cmd:qttmethod(auto)} uses direct calibration for F and indirect calibration
for G, SG, L and KW, following the draft's simulation-based recommendation.
The paired auto calibration is direct under multiplier inference. Explicit
legacy {cmd:vce(bootstrap)} uses indirect under auto; direct requires multipliers.
This choice is not reselected from the current dataset.
{cmd:densitybandwidth()} controls marginal slope smoothing, separately from
{cmd:bandwidth()} for source-CDF influence loadings. See {cmd:docs/inference.txt}.

{p 4 4 2}
{cmd:pair(method_a method_b)} requires two distinct methods included in
{cmd:method()}. The ordered QTT contrast is first minus second, equal to
the second counterfactual quantile minus the first because the common factual
quantile cancels. It has its own standard error and simultaneous calibration.
Individual bands may overlap even when this paired band excludes zero.
The CDF contrast is first counterfactual CDF minus second.

{p 4 4 2}
{cmd:pairband()} defaults to {cmd:band()} but can be chosen separately.
{cmd:band(cdf) pairband(studentized)} permits regular counterfactual-quantile
comparisons even if the factual distribution has atoms: the paired band
does not need the canceled factual quantile's density. Known support requires
{cmd:pairband(cdf)}. Paired CDF bands jointly calibrate the two counterfactual
CDFs, shape endpoints and subtract opposite limits, including at shape ties.

{p 4 4 2}
{cmd:tolerance(#)} supplies a positive QTT margin in outcome units;
{cmd:cdftolerance(#)} supplies a positive CDF margin in probability units
(.01 means one percentage point). Agreement requires the whole corresponding
band, over its full QTT calibration grid or common CDF reporting grid,
to lie strictly inside the
prespecified margin. Open or unavailable bounds cannot establish agreement.
The procedure does not select an estimator. Each paired contrast/report is
a separate family; larger joint-family claims need their own maximum.

{title:Known finite support}

{p 4 4 2}
Use {cmd:outcome(discrete) support(...)} with L/F and {cmd:band(cdf)}.
Supply the complete common known support, including zero-mass values.
F uses saturated finite baseline-covariate cells, positive group/cell
probabilities, positive source variances and separated adaptive cutpoints.
L uses correctly specified parametric moments and a common standardized law;
continuous covariates are allowed under uniform donor-recipient midpoint
classification stability. Both recipient and donor projections enter its
influence. Numerical success cannot verify these population conditions.

{p 4 4 2}
Joint CDF bands are inverted on support points and differenced. No grouping
of close cumulative probabilities is needed; shared levels and zero masses
are allowed. This is conservative projection inference, not ordinary direct
bootstrap of discrete QTTs. G/SG retain continuous proxy targets even for
recorded counts. The experimental {cmd:band(jointregion)}, its
{cmd:band(finite)} alias, {cmd:jointgrid()}, {cmd:jointridge()} and the unused
old grouping option {cmd:finiteeta()} are removed.

{title:Domains, grids and covariates}

{p 4 4 2}
Use pretreatment covariate values repeated over panel dates. This does not
require the economic variables to be intrinsically time invariant. The
default cohort baseline is the latest observed date before adoption: g-1
when annual dates are complete. {cmd:comparisons()} can declare explicit
(cohort,target,baseline) rows. Check retained dates and comparison samples.

{p 4 4 2}
{cmd:ypercentiles(2.5 97.5)} estimates endpoints separately from each reported
factual/counterfactual marginal, including cohorts and aggregates. It does
not use source-cell sample quantiles as a substitute. Choose other percentile
levels or common fixed {cmd:yrange(lo hi)} in advance. Grids and domains are
frozen across draws. These restrictions do not trim or renormalize observations.
Aggregate QTTs invert aggregate CDFs, not averages of cohort QTTs.

{p 4 4 2}
The QTT interval defaults to {cmd:qrange(.05 .95)}. {cmd:quantiles()} selects
printed points. Without {cmd:qrange()}, custom printed quantiles imply their
minimum/maximum interval. {cmd:qtgrid()} controls continuous-band calibration:
201 nodes by default, plus printed points. A custom mesh must span and stay
inside the interval. The paper's empirical mesh can be specified by
{cmd:qrange(.1 .9) qtgrid(.1(.001).9)}. A fixed calibration grid protects
those nodes; whole-interval claims need the draft's extra mesh/process conditions.

{p 4 4 2}
{cmd:grid()} and {cmd:ngrid()} control the separate outcome grid. The default
is 101 regular nodes plus domain endpoints; it is not an accuracy theorem.
Use dense-grid refinements for continuous applications. Restricted inversion
defines a point estimate within the numerical domain. An ordinary-quantile
bound beyond an unknown tail remains open; endpoint clamping is not a finite
bound on the ordinary quantile. Outward grid-spacing corrections address
nodal CDF-band inversion. Point interpolation alone does not do so.
Direct QTT uses the ordinary-quantile approximation with negligible numerical
inversion error; the separate exact derivative for an arbitrary fixed-grid
interpolated target in the draft is not implemented by that option.

{p 4 4 2}
Continuous point quantiles use the same linear interpolation under
{cmd:band(cdf)} and {cmd:band(studentized)}. Choosing the band does not change
their fitted point values on the same grid and domain. Known-support point
quantiles use the step inverse. With G/SG and {cmd:outcome(discrete)} without
{cmd:support()}, the factual point inverse is the first crossing grid node,
while the Gaussian-proxy counterfactual is interpolated. Include every observed
factual atom in {cmd:grid()} for exact bracketed empirical factual quantiles;
otherwise the factual point inverse is still a grid approximation.

{p 4 4 2}
Returned marginal lower bounds {cmd:e(q_l)} already include the outward
mesh correction. QTT bounds are differences of the opposite corrected marginal
endpoints: factual lower minus counterfactual upper, and factual upper minus
counterfactual lower. Do not add a second mesh correction to those differences.

{p 4 4 2}
Known {cmd:support()} retains the complete finite outcome grid and cannot be
combined with {cmd:grid()}, {cmd:yrange()} or {cmd:ypercentiles()}.
Changing the QTT range never deletes known support values. Whole-interval
finite-support evaluation must include the relevant steps and breakpoints,
not only a few printed quantiles.

{title:Compatibility and theory scope}

{p 4 4 2}
{cmd:method()} accepts explicit subsets such as
{cmd:method(gaussian sieve_gaussian)}. Both names in {cmd:pair()} must be
requested. With factual atoms, this subset and {cmd:outcome(discrete)} can
use {cmd:band(cdf) pairband(studentized)} for regular Gaussian-proxy
counterfactual quantiles. It does not claim direct regular inference for the
individual discrete QTTs or validate the proxy's causal interpretation.

{p 4 4 2}
Omitted {cmd:method()} now means Gaussian, a change from v0.7.11. Request
{cmd:method(kw)} explicitly for the original comparator. {cmd:method(all)}
requests the four manuscript estimators. Repeated cross sections, legacy
{cmd:varmethod(rawmoment)}, full-refit {cmd:vce(bootstrap)} and independent-
pilot {cmd:trimbin()} remain software options with their own assumptions.
The main theorem in the companion paper is for two-date panels, with a fixed collection of
cohort comparisons in the supplement. Software availability does not extend
that theorem to arbitrary designs, growing cohort collections or active
data-dependent selection.

{p 4 4 2}
Numerical {cmd:vfloor()}, {cmd:variancebound()}, {cmd:meanbound()} and
{cmd:pclip()} guards are distinct from pilot sample trimming and from outcome
domains. Active bounds can change the target or invalidate a smooth influence
expansion. Inspect diagnostics; numerical fit checks do not verify causal
identification or the population scale and overlap conditions.

{title:Stored results and guides}

{p 4 4 2}
{cmd:e(qtt)}, {cmd:e(qtt_l)} and {cmd:e(qtt_u)} contain report, percentile and
estimator columns. {cmd:e(qtt_critical)} records report, method, critical value
and availability. {cmd:e(qtt_se)} reports continuous studentized standard errors;
{cmd:e(qtt_calibration_grid)} identifies its mesh. Check availability and open-
bound diagnostics before interpreting an interval.

{p 4 4 2}
{cmd:e(qtt_linf)} and {cmd:e(qtt_uinf)} flag open QTT endpoints;
{cmd:e(q_linf)} and {cmd:e(q_uinf)} do the same for marginal quantiles.
Read these together with availability and empty-band flags; a missing
numerical endpoint alone does not distinguish an open tail from failure.

{p 4 4 2}
CDF point and band matrices report the full computational grid, including
nodes outside the marginal inversion domains. The paired CDF contrast table
uses the intersection of its two marginal reporting domains; its calibration
still uses the full grid. Do not infer inversion-domain membership from whether
a CDF bound is numerically present.

{p 4 4 2}
{cmd:e(cdf_pair_l)} and {cmd:e(cdf_pair_u)} are the actual pair-calibrated factual/
counterfactual CDF limits used for QTT inversion. {cmd:e(cdf_l)} and
{cmd:e(cdf_u)} use a single factual display column calibrated over the report's
CDF family. {cmd:e(cdf_se)} gives analytic influence scales under multiplier
inference. Raw curves and draws remain in {cmd:e(curves)} and {cmd:e(draws)}.

{p 4 4 2}
{cmd:e(pair_qtt)} columns are report, tau, point, se, lower, upper,
lower_open, upper_open, available. {cmd:e(pair_qtt_grid)} has the same columns
over the full union of calibration and printed percentiles.
{cmd:e(pair_cdf)} contains report, y, point, lower, upper.
{cmd:e(pair_status)} contains report, qtt_critical, qtt_available,
qtt_status, cdf_critical, qtt_agreement, cdf_agreement. Agreement is 0/1
only for requested, available assessments; missing does not mean agreement.
For direct paired calibration, {cmd:e(pair_density)} contains report, tau,
density_second, density_first, matching the order q_second-q_first.

{p 4 4 2}
Continuous calibration also stores {cmd:e(qtt_method_status)},
{cmd:e(qtt_full_grid)}, {cmd:e(qtt_density)} and
{cmd:e(qtt_density_bandwidth)} when applicable. These distinguish actual
direct/indirect choices, numerical availability, full-grid results and the
marginal slopes/bandwidths used. Direct standard errors are the square root of the sum of squared
centered unit influences divided by the number of independent units.
For a paired contrast the command differences influences before computing
this standard error. Multiplier draws determine the simultaneous critical value. Point estimates hitting an
inversion endpoint make the regular continuous band unavailable; indirect
draw endpoint hits are recorded as diagnostics.

{p 4 4 2}
Inspect {cmd:e(domains)}, {cmd:e(qtruncated)}, {cmd:e(qtt_mesh_padding)},
{cmd:e(diagnostics)}, {cmd:e(numerical_diagnostics)}, and fitting/basis metadata.
The repository and release ZIP include {cmd:docs/ddid_quick_user_guide.pdf}
and {cmd:docs/ddid_user_guide.pdf}, with editable LaTeX sources.
Use {cmd:net get ddid} with the same {cmd:from()} location as installation
to retrieve the guides in Stata. Plain-text documentation is also available
in {cmd:docs/quick_guide.txt}, {cmd:docs/reference_guide.txt} and
{cmd:docs/inference.txt}. See worker/collector help for manual sessions and
frozen jobs. Installation does not change existing prepared jobs.

{title:Examples}
{phang2}{cmd:. ddid y x1 x2, group(d) time(t) id(id) method(all) outcome(continuous) band(cdf) reps(999)}{p_end}
{phang2}{cmd:. ddid y x1 x2, group(d) time(t) id(id) method(all) outcome(continuous) band(studentized) qttmethod(auto) pair(gaussian flexible) reps(999)}{p_end}
{phang2}{cmd:. ddid y i.cell, group(d) time(t) id(id) method(finite_all) outcome(discrete) support(0 1 2 3 4) band(cdf) reps(999)}{p_end}

{title:References}

{p 4 4 2}
Chernozhukov, V., I. Fernandez-Val, B. Melly, and K. Wuthrich (2020).
Generic Inference on Quantile and Quantile Effect Functions for Discrete
Outcomes. Journal of the American Statistical Association 115(529), 123--137.
Algorithm 1 and Appendix A. DOI: 10.1080/01621459.2019.1611581.{p_end}

{p 4 4 2}
Kim, D., and J. M. Wooldridge (2025). Difference-in-Differences Estimator
of Quantile Treatment Effect on the Treated. Journal of Business & Economic
Statistics 43(2), 401--412. DOI: 10.1080/07350015.2024.2388643.{p_end}

{p 4 4 2}
Kim, D., and J. M. Wooldridge (2026). Gaussian Imputation for Distributional
Difference-in-Differences with Aggregated Outcomes. Working paper.{p_end}

{p 4 4 2}
Fan, J., and Q. Yao (1998). Efficient Estimation of Conditional Variance Functions
in Stochastic Regression. Biometrika 85(3), 645--660. DOI: 10.1093/biomet/85.3.645.{p_end}

{p 4 4 2}
Ruppert, D., M. P. Wand, U. Holst, and O. Hossjer (1997). Local Polynomial
Variance-Function Estimation. Technometrics 39(3), 262--273.
DOI: 10.1080/00401706.1997.10485117.{p_end}

{p 4 4 2}
Ziegelmann, F. A. (2002). Nonparametric Estimation of Volatility Functions:
The Local Exponential Estimator. Econometric Theory 18(4), 985--991.
DOI: 10.1017/S026646660218409X. The package uses a global series variance
quasi-likelihood, not the local kernel estimator in that paper.{p_end}

{title:License}

{p 4 4 2}
Copyright (c) 2026 Doosoo Kim and ddid contributors{p_end}

{p 4 4 2}
Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:{p_end}

{p 4 4 2}
The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.{p_end}

{p 4 4 2}
THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.{p_end}

