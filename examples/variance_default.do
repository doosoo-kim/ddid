* v0.8.1 example. Run manually; demonstration code is not run on installation.
version 17.0
* Templates for an already prepared two-period panel. Replace variable names.
* Run the commands manually; installing the package runs neither command.
* All four estimators: SG/F use residual variance by default; G/L are unchanged.
ddid y x1 x2, group(d) time(t) id(id) method(all) reduction(none) reps(0)
display "SG/F variance: `e(varmethod)'"

* Explicitly reproduce the legacy raw-second-moment variance calculation.
ddid y x1 x2, group(d) time(t) id(id) method(all) ///
    varmethod(rawmoment) reduction(none) reps(0)

* For inference, the default VCE is influence-function multiplier bootstrap. Prepare a NEW job
* explicitly and start it yourself if using manual workers; see help ddid.
