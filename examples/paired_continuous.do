version 17.0
* Template on an already prepared two-date panel; replace variable names.
* This file is never run during installation.
* Choose the interval and specification before inspecting the estimates.
ddid y x1 x2, group(d) time(t) id(id) method(all) ///
    moments(x1 x2) pscore(x1 x2) gvars(x1 x2) nocrossfit ///
    outcome(continuous) band(studentized) qttmethod(auto) ///
    pair(gaussian flexible) qrange(.10 .90) reps(999)
* Pair order is first estimator minus second; factual quantiles cancel.
* The paired band is separate from each individual estimator's band.
