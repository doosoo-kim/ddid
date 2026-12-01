ddid v0.8.1 software checks

These are fixed-data/numerical regression checks, not Monte Carlo studies.
The public and extra tests use a small number of multiplier draws to check
execution, algebra, options and saved-job collection. They do not estimate
coverage or support new empirical conclusions.

Run from Stata, passing the extracted package directory and a writable folder:
  do tests/test_v080_public.do "C:/path/to/package" "C:/path/to/checks"
  do tests/test_v080_extra.do "C:/path/to/package" "C:/path/to/checks"
  do tests/test_v080_inference.do "C:/path/to/package" "C:/path/to/checks"
  do tests/test_v080_staggered.do "C:/path/to/package" "C:/path/to/checks"

From the package directory:
  do tests/test_v080_finite.do

Retained analytical checks:
- test_v0711_derivatives.do: mean/residual-variance/propensity full-score
  derivatives on fixed data; same package/outdir arguments as above.
- test_v0710_sieves.do: complete polynomial and spline spaces; inspect its
  initial arguments before running.

The direct-QTT regression checks compare both the unit-influence norm and the
multiplier maximum with hand calculations. The public test also compares
direct and paired SEs with different numbers of draws.

No application data or completed simulation output is bundled. Eight-worker
equivalence is checked by explicitly invoking worker 1 through worker 8 on
one small prepared job, then comparing collection with serial execution.
Prepared v0.7.11 jobs retain their original frozen code; do not upgrade them
in place. Start a new v0.8.1 job to use the revised inference.
