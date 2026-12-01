{smcl}
{* *! version 0.8.1-20261130 30nov2026}{...}
{vieweralsosee "ddid" "help ddid"}{...}
{vieweralsosee "ddid_worker" "help ddid_worker"}{...}
{title:ddid_collect -- Validate and collect completed DDID resampling draws}

{p 8 12 2}{cmd:ddid_collect using} {it:directory} [{cmd:, raw nodisplay}]

{p 4 4 2}
Collects all draws from a job prepared by {help ddid} after the workers finish.
The collector verifies the input/code manifest, absence of active worker locks,
every replication's completion record, metadata, seed, and result dimension.
It rejects missing or corrupt replication files rather than dropping them.
Failed draws must be resolved explicitly; they are never dropped or silently
replaced. The old finite-band infinite-maximum fallback is not used.
By default it reconstructs the original estimates from the frozen input,
constructs confidence bands, and posts the same distribution and quantile tables
as {cmd:ddid}. The calling dataset and RNG state are preserved.
The original outcome-domain endpoints and grid in the frozen input are retained;
they are not recomputed from bootstrap samples or the current calling dataset.

{p 4 4 2}
In v0.8.1, {cmd:e(numerical_diagnostics)} describes the original-data curve
refits performed during collection on the frozen domains. Endpoint selection
is not repeated. Multiplier draws use the frozen influence array and perform
no nuisance refits. For explicitly requested full-refit bootstrap, draw
diagnostics remain in {cmd:draw_#.numerical.dta}; see {help ddid_worker}.

{phang2}{cmd:. ddid_collect using "C:/research/ddid_job"}{p_end}
{phang2}{cmd:. matrix draws = r(draws)}{p_end}
{phang2}{cmd:. matrix list e(qtt)}{p_end}

{p 4 4 2}
{cmd:raw} returns only the validated draws and leaves existing estimation
results unchanged. {cmd:nodisplay} suppresses the default results display.

{title:Stored results}

{p 4 4 2}
Returns {cmd:r(draws)}, one complete CDF vector per row, with original curve
columns stacked columnwise. Scalars are {cmd:r(reps)}, {cmd:r(seed)},
{cmd:r(workers)}, {cmd:r(nrow)}, {cmd:r(ncol)}, and
{cmd:r(nuisance_failures)}. Macros are {cmd:r(vce)}
and {cmd:r(directory)}. Unless {cmd:raw} is specified, the command also posts
the e-class results documented in {help ddid}, sets {cmd:e(prepared)} to zero,
and records the prepared directory in {cmd:e(jobdir)}.

{p 4 4 2}
New v0.8.1 jobs freeze residual variance by default when SG or F is requested.
Legacy rawmoment jobs require that explicit choice when prepared. Workers and
collectors use the saved choice; installing this release does not migrate old jobs.
