version 17.0
* Template for a known common finite outcome support and finite covariate cells.
* Replace y, d, t, id and cell; list EVERY known support value, including zeros.
* This file is never run during installation.
ddid y i.cell, group(d) time(t) id(id) method(finite_all) ///
    outcome(discrete) support(0 1 2 3 4) band(cdf) reps(999)
* The finite-support route is CDF calibration followed by support inversion.
* i.cell explicitly saturates L's moments; numeric cell alone need not do so.
* With several categories, use full interactions (e.g. i.x##i.z) if saturation
* of L's joint cells is intended. F groups joint values automatically.
* Zero masses are allowed. Positive source variances, overlap, adequate cell
* counts and transformed-cutpoint separation are still required.
