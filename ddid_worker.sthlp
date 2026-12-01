{smcl}
{* *! version 0.8.1-20261130 30nov2026}{...}
{vieweralsosee "ddid" "help ddid"}{...}
{vieweralsosee "ddid_collect" "help ddid_collect"}{...}
{title:ddid_worker -- Run a prepared DDID worker partition}

{p 8 12 2}{cmd:ddid_worker using} {it:directory}, {cmd:worker(}{it:#}{cmd:)} [{cmd:workers(}{it:#}{cmd:)}]

{p 4 4 2}
Prepare the directory with {help ddid}'s {cmd:prepare}, {cmd:workdir()}, and
{cmd:workers()} options. Run a distinct worker number in each independent Stata
session. Direct {cmd:ddid_worker} calls leave the session open. Generated
worker_#.do files are batch wrappers and close their Stata process when done.
Worker numbers range from 1
through the count recorded in the prepared job. Optional {cmd:workers()} must
match that recorded count; it does not repartition an existing job.

{p 4 4 2}
Each worker handles its assigned replication numbers using deterministic seeds.
Validated completed draws are reused on a rerun. Failed draws retain explicit
failure records and are not silently replaced. A worker directory lock prevents
duplicate execution of the same partition. Never remove a lock while its original
Stata process is active. Prepared inputs and code are checked for modification.

{p 4 4 2}
Multiplier workers load the complete centered influence array once and do
not refit the nuisance models. A failed optional full-refit draw stops the
worker and retains its failure record. No infinite-maximum fallback is used.
Progress is printed at
the first draw, every 25 draws, and the final draw.

{phang2}{cmd:. ddid_worker using "C:/research/ddid_job", worker(1)}{p_end}
{phang2}{cmd:. ddid_worker using "C:/research/ddid_job", worker(2)}{p_end}

{p 4 4 2}
Explicit full-refit jobs apply the same Gaussian and residual-variance numerical
verification rules as original-data estimation. The actual optimizer flag
is retained. Successful draws involving these likelihoods save a separate
{cmd:draw_#.numerical.dta} file with the diagnostic columns described in
{help ddid}, plus {cmd:replicate} and {cmd:draw_seed}. The completion record
also stores {cmd:numerical_rows} and {cmd:numerical_verified}. These diagnostic
files are not inputs to confidence-band calibration.
The returned scalar {cmd:r(numerical_verified)} counts verified likelihood
fits in draws newly computed by this worker call; reused draws are excluded.

{p 4 4 2}
Error messages identify the relevant comparison, method, and cell/fold when
available, followed by the worker number, replication, original seed and
return code. Failed draws retain the existing failure record. Do not drop or
replace them with a different seed. Installing v0.8.1 does not alter the
frozen code or diagnostics of an existing job from an earlier release.

{p 4 4 2}
After all partitions finish, use {help ddid_collect}. Concurrent workers must be
permitted by the Stata license. The worker preserves the calling dataset,
estimation state, and RNG state.

{p 4 4 2}
New v0.8.1 jobs freeze residual variance by default when SG or F is requested.
Legacy rawmoment jobs require that explicit choice when prepared. Workers and
collectors use the saved choice; installing this release does not migrate old jobs.
